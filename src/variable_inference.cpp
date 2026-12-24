#include "coolsolve/variable_inference.h"
#include "coolsolve/ast.h"
#include "coolsolve/units.h"
#include "coolsolve/fluids.h"
#include "coolsolve/ideal_gas.h"
#include "CoolProp.h"
#include "HumidAirProp.h"
#include <iostream>
#include <algorithm>
#include <chrono>
#include <map>
#include <functional>
#include <cmath>
#include <sstream>

// Profiling for variable inference
static size_t g_inference_propsSI_calls = 0;
static double g_inference_propsSI_time_ms = 0.0;
static double g_inference_fluid_lookup_time_ms = 0.0;

namespace coolsolve {

namespace {

    // Helper to extract string from AST node (StringLiteral or Variable)
    std::string extractString(const ExprPtr& expr, const IR& ir) {
        if (!expr) return "";
        if (expr->is<StringLiteral>()) {
            return expr->as<StringLiteral>().value;
        }
        if (expr->is<Variable>()) {
            // Try to find if this variable has a known string value (e.g. F$ = 'Water')
            const auto& var = expr->as<Variable>();
            const auto* info = ir.getVariable(var.flattenedName());
            if (info && info->solutionStringValue) {
                return *info->solutionStringValue;
            }
            // Fallback: assume the variable name itself is the string (e.g. R744)
            // This handles unquoted fluid names common in EES
            return var.flattenedName();
        }
        return "";
    }

    struct PropMapping {
        std::string code;      // "T", "P", "H", etc.
        UnitType unitType;
    };

    /// Code of the specific volume in VariableInfo::inferredProperty: CoolProp has none ("V" is the viscosity),
    /// the value is 1/D (humid air: V of HAPropsSI).
    constexpr const char* kVolumeCode = "VOL";

    struct FluidGuessState {
        double T_target;
        double P_target;
    };

    std::map<std::string, FluidGuessState> fluidGuessCache;

    std::optional<PropMapping> getPropMapping(const std::string& name) {
        std::string n = name;
        std::transform(n.begin(), n.end(), n.begin(), ::tolower);
        
        if (n == "temperature" || n == "t") return PropMapping{"T", UnitType::Temperature};
        if (n == "pressure" || n == "p") return PropMapping{"P", UnitType::Pressure};
        if (n == "enthalpy" || n == "h") return PropMapping{"H", UnitType::SpecificEnergy};
        if (n == "entropy" || n == "s") return PropMapping{"S", UnitType::SpecificEntropy};
        if (n == "internalenergy" || n == "u") return PropMapping{"U", UnitType::SpecificEnergy};
        if (n == "volume" || n == "v") return PropMapping{kVolumeCode, UnitType::SpecificVolume};
        if (n == "density" || n == "rho") return PropMapping{"D", UnitType::Density};
        if (n == "quality" || n == "x" || n == "q") return PropMapping{"Q", UnitType::Dimensionless};
        if (n == "viscosity" || n == "mu") return PropMapping{"V", UnitType::Viscosity};
        if (n == "conductivity" || n == "k") return PropMapping{"L", UnitType::Conductivity};
        if (n == "specheat" || n == "cp") return PropMapping{"C", UnitType::SpecificHeat};
        
        return std::nullopt;
    }

    /// The mapping of a code stored in VariableInfo::inferredProperty (getPropMapping reads names: it knows a code
    /// only where it is also a name, "T", "P", "H", "S", "U", "Q"; the name "v" is the volume, the code "V" the viscosity).
    std::optional<PropMapping> getCodeMapping(const std::string& code) {
        if (code == kVolumeCode) return PropMapping{kVolumeCode, UnitType::SpecificVolume};
        if (code == "V") return PropMapping{"V", UnitType::Viscosity};
        return getPropMapping(code);
    }

    /// The property of HAPropsSI for a code: its specific volume V, per kg of dry air, stands for D and VOL.
    std::string humidAirCode(const std::string& code) {
        return (code == "D" || code == kVolumeCode) ? "V" : code;
    }

    std::string getUnitString(UnitType type, const UnitSystem& units) {
        switch (type) {
            case UnitType::Temperature: return units.temperature;
            case UnitType::Pressure: return units.pressure;
            case UnitType::SpecificEnergy: return units.specific_energy;
            case UnitType::SpecificEntropy: return units.specific_entropy;
            case UnitType::Density: return units.density;
            case UnitType::SpecificVolume: return units.specific_volume;
            case UnitType::Viscosity: return units.viscosity;
            case UnitType::Conductivity: return units.conductivity;
            case UnitType::SpecificHeat: return units.specific_heat;
            default: return "";
        }
    }

    // recursive visitor to find function calls
    void findFunctionCalls(const ExprPtr& expr, 
                          std::function<void(const FunctionCall&)> callback) {
        if (!expr) return;

        std::visit([&](const auto& node) {
            using T = std::decay_t<decltype(node)>;
            if constexpr (std::is_same_v<T, FunctionCall>) {
                callback(node);
                // process args
                for (const auto& arg : node.args) findFunctionCalls(arg, callback);
                for (const auto& [name, arg] : node.namedArgs) findFunctionCalls(arg, callback);
            } else if constexpr (std::is_same_v<T, UnaryOp>) {
                findFunctionCalls(node.operand, callback);
            } else if constexpr (std::is_same_v<T, BinaryOp>) {
                findFunctionCalls(node.left, callback);
                findFunctionCalls(node.right, callback);
            } else if constexpr (std::is_same_v<T, Variable>) {
                for (const auto& idx : node.indices) findFunctionCalls(idx, callback);
            }
        }, expr->node);
    }
}

void inferVariables(IR& ir) {
    UnitSystem defaultUnits; // Use default unit system
    // Note: Ideally we should read $UnitSystem directive if parsed, 
    // but for now we use the defaults in units.h (SI/EES standard)

    // 2. Scan for inputs in all function calls
    auto processCall = [&](const FunctionCall& func) {
        auto funcMapping = getPropMapping(func.name);
        if (funcMapping) {
            // Extract fluid
            std::string fluidName = extractString((!func.args.empty()) ? func.args[0] : nullptr, ir);
            if (fluidName.empty()) return;

            // Normalize to canonical CoolProp name (e.g., "water" -> "Water")
            auto canonicalFluid = FluidRegistry::getFluid(fluidName);
            if (canonicalFluid) {
                fluidName = canonicalFluid->getName();
            }

            // Check named arguments
            for (const auto& [name, expr] : func.namedArgs) {
                if (expr->is<Variable>()) {
                    const auto& var = expr->as<Variable>();
                    auto argMapping = getPropMapping(name);
                    if (argMapping) {
                        VariableInfo* info = const_cast<VariableInfo*>(ir.getVariable(var.flattenedName()));
                        if (info) {
                            info->inferredProperty = argMapping->code;
                            info->inferredFluid = fluidName;
                            if (info->units.empty()) {
                                info->units = getUnitString(argMapping->unitType, defaultUnits);
                            }
                        }
                    }
                }
            }
        }
    };

    for (const auto& eq : ir.getEquations()) {
        
        // Skip if LHS or RHS is null (e.g. procedure calls)
        if (!eq.lhs || !eq.rhs) {
            // If it is a procedure call, we should still scan input arguments for function calls
            if (eq.procedureCall) {
                for (const auto& arg : eq.procedureCall->inputArgs) {
                    findFunctionCalls(arg, processCall);
                }
            }
            continue;
        }
        
        // 1. Check for Output Assignment: Var = ThermoFunc(...)
        if (eq.lhs->is<Variable>() && eq.rhs->is<FunctionCall>()) {
            const auto& lhsVar = eq.lhs->as<Variable>();
            const auto& func = eq.rhs->as<FunctionCall>();
            
            // v(...) is evaluated as the viscosity (CS-BUG-V-ALIAS), not a volume: its label and guess say what it is
            const bool isVAlias = func.name.size() == 1 && std::tolower(static_cast<unsigned char>(func.name[0])) == 'v';
            auto mapping = getPropMapping(isVAlias ? "viscosity" : func.name);
            if (mapping) {
                // It is a thermo function
                std::string fluidName = extractString((!func.args.empty()) ? func.args[0] : nullptr, ir);
                
                // Normalize to canonical CoolProp name (e.g., "water" -> "Water")
                if (!fluidName.empty()) {
                    auto canonicalFluid = FluidRegistry::getFluid(fluidName);
                    if (canonicalFluid) {
                        fluidName = canonicalFluid->getName();
                    }
                }
                
                // If fluid found, set property for LHS
                if (!fluidName.empty()) {
                     VariableInfo* info = const_cast<VariableInfo*>(ir.getVariable(lhsVar.flattenedName()));
                     if (info) {
                         info->inferredProperty = mapping->code;
                         info->inferredFluid = fluidName;
                         if (info->units.empty()) {
                             info->units = getUnitString(mapping->unitType, defaultUnits);
                         }
                     }
                }
            }
        }

        findFunctionCalls(eq.rhs, processCall);
        findFunctionCalls(eq.lhs, processCall);
    }
}

// Helper to try computing a property value at given conditions
// Returns true if successful, false otherwise
static bool tryComputeProperty(const std::string& cpFluid, const std::string& prop,
                               double T_K, double P_Pa, double& outValue, bool idealGas = false) {
    try {
        auto t1 = std::chrono::high_resolution_clock::now();
        // an ideal gas has the value of its ideal-gas model at (T, P), the same as its property calls (CoolProp basis)
        const bool volume = prop == kVolumeCode;   // 1/D
        const std::string cpProp = volume ? "D" : prop;
        // A species of the NASA-Glenn data is no CoolProp fluid: every property is asked from the ideal-gas model (its cp
        // too), and one it has none of (viscosity, conductivity, quality) has no guess. The other ideal gases keep
        // the real fluid of CoolProp for cp, viscosity and conductivity.
        const bool nasaSpecies = idealGas && isNasaGlennGas(cpFluid);
        const CoolProp::parameters idealParam =
            cpProp == "H" ? CoolProp::iHmass : cpProp == "S" ? CoolProp::iSmass : cpProp == "U" ? CoolProp::iUmass :
            cpProp == "D" ? CoolProp::iDmass : cpProp == "T" ? CoolProp::iT : cpProp == "P" ? CoolProp::iP :
            (nasaSpecies && cpProp == "C") ? CoolProp::iCpmass : CoolProp::INVALID_PARAMETER;
        if (nasaSpecies && idealParam == CoolProp::INVALID_PARAMETER) return false;
        double valSI = (idealGas && idealParam != CoolProp::INVALID_PARAMETER)
            ? idealGasProperty(cpFluid, idealParam, CoolProp::iT, T_K, CoolProp::iP, P_Pa, false).value
            : CoolProp::PropsSI(cpProp, "T", T_K, "P", P_Pa, cpFluid);
        auto t2 = std::chrono::high_resolution_clock::now();
        double call_time = std::chrono::duration<double, std::milli>(t2 - t1).count();
        g_inference_propsSI_calls++;
        g_inference_propsSI_time_ms += call_time;
        
        if (call_time > 100) {
            std::cerr << "[VarInfer] SLOW PropsSI " << prop << "(T=" << T_K << ",P=" << P_Pa << "," << cpFluid << "): " << call_time << " ms\n";
        }
        
        if (std::isfinite(valSI)) {
            outValue = volume ? 1.0 / valSI : valSI;
            return true;
        }
    } catch (...) {
        // CoolProp threw an exception
    }
    return false;
}

std::optional<double> computeThermoGuessAt(const std::string& inferredFluid,
                                           const std::string& propCode,
                                           double T_K, double P_Pa,
                                           const std::string& units) {
    if (inferredFluid.empty() || propCode.empty()) return std::nullopt;

    auto propMap = getCodeMapping(propCode);
    if (!propMap) return std::nullopt;

    auto fluid = FluidRegistry::getFluid(inferredFluid);
    if (!fluid) return std::nullopt;

    UnitSystem defaultUnits;

    // Humid air uses HAPropsSI with a default humidity ratio R = 0.5.
    if (fluid->getType() == FluidType::HumidAir) {
        const std::string outProp = humidAirCode(propMap->code);
        try {
            double valSI = HumidAir::HAPropsSI(outProp, "T", T_K, "P", P_Pa, "R", 0.5);
            if (!std::isfinite(valSI)) return std::nullopt;
            if (propMap->code == "D") { // convert specific volume -> density
                if (valSI == 0.0) return std::nullopt;
                valSI = 1.0 / valSI;
            }
            return UnitConverter::fromSI(valSI, propMap->unitType, units.empty()
                ? getUnitString(propMap->unitType, defaultUnits) : units);
        } catch (...) {
            return std::nullopt;
        }
    }

    // Real / ideal / incompressible fluid via PropsSI.
    std::string cpFluid = fluid->getCoolPropName();
    double valSI = 0.0;
    if (!tryComputeProperty(cpFluid, propMap->code, T_K, P_Pa, valSI, fluid->getType() == FluidType::IdealGas)) {
        return std::nullopt;
    }

    // Match the reference-state offset applied by initializeVariables() so the
    // candidate is on the same enthalpy/entropy basis as the default guess.
    auto ref = fluid->getReferenceState();
    if (propMap->unitType == UnitType::SpecificEnergy)  valSI += ref.h_offset;
    if (propMap->unitType == UnitType::SpecificEntropy) valSI += ref.s_offset;

    return UnitConverter::fromSI(valSI, propMap->unitType, units.empty()
        ? getUnitString(propMap->unitType, defaultUnits) : units);
}

void initializeVariables(IR& ir) {
    UnitSystem units; // Defaults
    // Reset profiling counters
    g_inference_propsSI_calls = 0;
    g_inference_propsSI_time_ms = 0.0;
    g_inference_fluid_lookup_time_ms = 0.0;
    
    // Collect errors for variables that couldn't be initialized
    std::vector<std::string> initErrors;

    for (auto& [name, info] : const_cast<std::map<std::string, VariableInfo, CaseInsensitiveLess>&>(ir.getVariables())) {
        // Skip if already has value
        if (info.guessValue || info.solutionValue) continue;
        if (info.type != VariableType::Real) continue; // Skip strings

        double value = 1.0; // Default fallback

        if (!info.inferredFluid.empty() && !info.inferredProperty.empty()) {
            auto t1 = std::chrono::high_resolution_clock::now();
            std::string fluidError;
            auto fluid = FluidRegistry::getFluid(info.inferredFluid, &fluidError);
            auto t2 = std::chrono::high_resolution_clock::now();
            g_inference_fluid_lookup_time_ms += std::chrono::duration<double, std::milli>(t2 - t1).count();
            
            if (!fluid) {
                initErrors.push_back("Variable '" + name + "': " +
                    (fluidError.empty() ? "unknown fluid '" + info.inferredFluid + "'" : fluidError));
                info.guessValue = value;
                continue;
            }
            
            std::string cpFluid = fluid->getCoolPropName();
            bool valueFound = false;
            
            if (fluid->getType() == FluidType::HumidAir) {
                // Humid Air: T=25°C (298.15K), P=1 atm, R=0.5
                double T = 298.15;
                double P = 101325.0;
                double R = 0.5;
                
                const std::string outProp = humidAirCode(info.inferredProperty);
                
                try {
                    double valSI = HumidAir::HAPropsSI(outProp, "T", T, "P", P, "R", R);
                    
                    if (std::isfinite(valSI)) {
                        auto propMap = getCodeMapping(info.inferredProperty);
                        if (propMap) {
                            if (propMap->code == "D" && outProp == "V") {
                                if (valSI != 0) valSI = 1.0 / valSI;
                            }
                            value = UnitConverter::fromSI(valSI, propMap->unitType, info.units);
                        } else {
                            value = valSI;
                        }
                        valueFound = true;
                    }
                } catch (...) {
                    // HAPropsSI failed
                }
                
                if (!valueFound) {
                    initErrors.push_back("Variable '" + name + "': could not compute " + info.inferredProperty + 
                                       " for humid air at reference conditions");
                }
            } else {
                // Real/Ideal Fluid - Simple approach:
                // 1. First try standard conditions: T=20°C (293.15K), P=101325 Pa
                // 2. If that fails, try lower pressure: T=20°C, P=10000 Pa
                // 3. If that fails, try higher temperature: T=100°C (373.15K), P=101325 Pa
                
                double valSI = 0.0;
                
                // Attempt 1: Standard conditions (T=20°C, P=1 atm)
                if (tryComputeProperty(cpFluid, info.inferredProperty, 293.15, 101325.0, valSI, fluid->getType() == FluidType::IdealGas)) {
                    valueFound = true;
                }
                // Attempt 2: Lower pressure (useful for gases that might not exist at 1 atm)
                else if (tryComputeProperty(cpFluid, info.inferredProperty, 293.15, 10000.0, valSI, fluid->getType() == FluidType::IdealGas)) {
                    valueFound = true;
                }
                // Attempt 3: Higher temperature (useful for fluids that are solid at 20°C)
                else if (tryComputeProperty(cpFluid, info.inferredProperty, 373.15, 101325.0, valSI, fluid->getType() == FluidType::IdealGas)) {
                    valueFound = true;
                }
                // Attempt 4: Very low pressure (useful for cryogenic fluids like N2, O2)
                else if (tryComputeProperty(cpFluid, info.inferredProperty, 293.15, 1000.0, valSI, fluid->getType() == FluidType::IdealGas)) {
                    valueFound = true;
                }
                
                if (valueFound) {
                    auto propMap = getCodeMapping(info.inferredProperty);
                    if (propMap) {
                        if (propMap->unitType == UnitType::SpecificEnergy) {
                            valSI += fluid->getReferenceState().h_offset;
                        }
                        if (propMap->unitType == UnitType::SpecificEntropy) {
                            valSI += fluid->getReferenceState().s_offset;
                        }
                        value = UnitConverter::fromSI(valSI, propMap->unitType, info.units);
                    } else {
                        value = valSI;
                    }
                } else {
                    initErrors.push_back("Variable '" + name + "': could not compute " + info.inferredProperty + 
                                       " for " + fluid->getName() + " at any reference condition");
                }
            }
            
            // Final check: ensure the computed value is finite
            if (!std::isfinite(value)) {
                initErrors.push_back("Variable '" + name + "': computed value is not finite (inf or NaN) for " + 
                                   info.inferredProperty + " of " + fluid->getName());
                value = 1.0; // Reset to default
            }
        }
        
        info.guessValue = value;
    }
    
    // If there were initialization errors, throw an exception to stop the process
    if (!initErrors.empty()) {
        std::ostringstream oss;
        oss << "Variable initialization failed for " << initErrors.size() << " variable(s):\n";
        for (const auto& err : initErrors) {
            oss << "  - " << err << "\n";
        }
        throw std::runtime_error(oss.str());
    }
}

namespace {

/// The quantity keys of diagram::propertyCalls: CoolProp's code (of PropsSI, or of HAPropsSI for humid air) and the unit.
std::optional<PropMapping> keyMapping(const std::string& key, bool humidAir) {
    static const std::map<std::string, PropMapping> pure = {
        {"T", {"T", UnitType::Temperature}},       {"p", {"P", UnitType::Pressure}},
        {"h", {"H", UnitType::SpecificEnergy}},    {"s", {"S", UnitType::SpecificEntropy}},
        {"u", {"U", UnitType::SpecificEnergy}},    {"v", {kVolumeCode, UnitType::SpecificVolume}},
        {"rho", {"D", UnitType::Density}},         {"Q", {"Q", UnitType::Dimensionless}}};
    static const std::map<std::string, PropMapping> air = {
        {"T", {"T", UnitType::Temperature}},       {"p", {"P", UnitType::Pressure}},
        {"W", {"W", UnitType::Dimensionless}},     {"RH", {"R", UnitType::Dimensionless}},
        {"Twb", {"Twb", UnitType::Temperature}},   {"Tdp", {"Tdp", UnitType::Temperature}},
        {"h", {"H", UnitType::SpecificEnergy}},    {"v", {"V", UnitType::SpecificVolume}}};
    const auto& table = humidAir ? air : pure;
    const auto found = table.find(key);
    return found == table.end() ? std::nullopt : std::optional<PropMapping>(found->second);
}

std::string unitOr(const std::string& units, UnitType type) { return units.empty() ? getUnitString(type, UnitSystem{}) : units; }

}  // namespace

std::optional<double> computeStateValue(const std::string& fluidName, const std::string& key, double T_K, double P_Pa,
                                        double third, const std::string& units) {
    const auto fluid = FluidRegistry::getFluid(fluidName);
    if (!fluid) return std::nullopt;
    const bool humidAir = fluid->getType() == FluidType::HumidAir;
    const auto mapping = keyMapping(key, humidAir);
    if (!mapping) return std::nullopt;
    double si = std::numeric_limits<double>::quiet_NaN();
    if (mapping->code == "P") {
        si = P_Pa;
    } else if (humidAir) {
        try {
            si = mapping->code == "T" ? T_K : HumidAir::HAPropsSI(mapping->code, "T", T_K, "P", P_Pa, "R", std::isnan(third) ? 0.5 : third);
        } catch (...) {
        }
    } else if (!std::isnan(third) && fluid->getType() == FluidType::Real) {
        if (mapping->code == "Q") return third;
        const bool volume = mapping->code == kVolumeCode;
        try {
            si = CoolProp::PropsSI(volume ? "D" : mapping->code, "P", P_Pa, "Q", third, fluid->getCoolPropName());
            if (volume) si = 1.0 / si;
        } catch (...) {
        }
        if (mapping->unitType == UnitType::SpecificEnergy) si += fluid->getReferenceState().h_offset;
        if (mapping->unitType == UnitType::SpecificEntropy) si += fluid->getReferenceState().s_offset;
    } else if (mapping->code == "T") {
        si = T_K;
    } else {
        return computeThermoGuessAt(fluidName, mapping->code, T_K, P_Pa, units);
    }
    if (!std::isfinite(si)) return std::nullopt;
    return UnitConverter::fromSI(si, mapping->unitType, unitOr(units, mapping->unitType));
}

std::optional<double> temperatureAt(const std::string& fluidName, double P_Pa, const std::string& key, double value,
                                    const std::string& units) {
    const auto fluid = FluidRegistry::getFluid(fluidName);
    const auto mapping = keyMapping(key, false);
    if (!fluid || fluid->getType() != FluidType::Real || !mapping) return std::nullopt;
    double si = UnitConverter::toSI(value, mapping->unitType, unitOr(units, mapping->unitType));
    if (mapping->unitType == UnitType::SpecificEnergy) si -= fluid->getReferenceState().h_offset;
    if (mapping->unitType == UnitType::SpecificEntropy) si -= fluid->getReferenceState().s_offset;
    try {
        const double T = CoolProp::PropsSI("T", "P", P_Pa, mapping->code, si, fluid->getCoolPropName());
        if (std::isfinite(T)) return T;
    } catch (...) {
    }
    return std::nullopt;
}

std::optional<SaturationRange> saturationRange(const std::string& fluidName) {
    const auto fluid = FluidRegistry::getFluid(fluidName);
    if (!fluid || fluid->getType() != FluidType::Real) return std::nullopt;
    try {
        const std::string name = fluid->getCoolPropName();
        const SaturationRange range{std::max(CoolProp::Props1SI(name, "Tmin"), CoolProp::Props1SI(name, "Ttriple")),
                                    CoolProp::Props1SI(name, "Tcrit"), CoolProp::Props1SI(name, "pcrit")};
        if (std::isfinite(range.Tmin_K) && std::isfinite(range.Tcrit_K) && std::isfinite(range.Pcrit_Pa)) return range;
    } catch (...) {
    }
    return std::nullopt;
}

std::optional<double> saturationPressure(const std::string& fluidName, double T_K) {
    const auto fluid = FluidRegistry::getFluid(fluidName);
    if (!fluid || fluid->getType() != FluidType::Real) return std::nullopt;
    try {
        const double p = CoolProp::PropsSI("P", "T", T_K, "Q", 0.0, fluid->getCoolPropName());
        if (std::isfinite(p) && p > 0.0) return p;
    } catch (...) {
    }
    return std::nullopt;
}

} // namespace coolsolve
