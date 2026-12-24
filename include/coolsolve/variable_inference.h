#pragma once
#include "coolsolve/ir.h"
#include <optional>
#include <string>

namespace coolsolve {

// Infers variable properties (fluid, type) from usage in thermodynamic function calls
void inferVariables(IR& ir);

// Calculates and sets initial values for variables without guesses
// Uses inferred properties to calculate values at T=25C, x=0
// Defaults to 1.0 for others
void initializeVariables(IR& ir);

// Compute a thermodynamic property value at a given reference state, in the
// same units that initializeVariables() would store for a variable with the
// given `units` annotation.  This is the building block used by the solver's
// multi-start fallback (roadmap §4.2) to build internally-consistent starting
// vectors: every thermo variable of a block is re-evaluated at the same
// (T_K, P_Pa), so e.g. h and T stay compatible with h = enthalpy(fluid, T, P).
//
// @param inferredFluid  Fluid name as stored in VariableInfo::inferredFluid
//                       (e.g. "Water", "R744", "Air_ha").
// @param propCode       CoolProp-style property code from
//                       VariableInfo::inferredProperty ("T","P","H","S","D",...).
// @param T_K            Temperature in Kelvin.
// @param P_Pa           Pressure in Pascal.
// @param units          The variable's unit annotation (e.g. "J/kg").
// @return The property value in `units`, or nullopt if CoolProp cannot
//         evaluate it at the requested state.
std::optional<double> computeThermoGuessAt(const std::string& inferredFluid,
                                           const std::string& propCode,
                                           double T_K, double P_Pa,
                                           const std::string& units);

/**
 * @brief Value of a quantity of a fluid at a state, in the unit of a variable: like computeThermoGuessAt, by the quantity
 *        keys of diagram::propertyCalls (T p h s u v rho Q; humid air T p W RH Twb Tdp h v), and at a third property.
 *
 * @param key     quantity key
 * @param third   the vapour quality (0 to 1) of a two-phase state of a pure fluid at \p P_Pa (\p T_K is not used then),
 *                or the relative humidity of humid air (0.5 when there is none); NaN: a single-phase state at (T, p)
 * @param units   unit of the variable; empty: the default unit
 * @return nothing when the state cannot be computed
 */
std::optional<double> computeStateValue(const std::string& fluid, const std::string& key, double T_K, double P_Pa,
                                        double third, const std::string& units);

/// The temperature (K) of a pure fluid at \p P_Pa and the enthalpy or entropy \p value (\p key "h" or "s", in \p units).
std::optional<double> temperatureAt(const std::string& fluid, double P_Pa, const std::string& key, double value,
                                    const std::string& units);

/// The range of saturation of a pure real fluid: its triple (or lowest) and critical temperatures and the critical pressure;
/// nothing for any other fluid.
struct SaturationRange { double Tmin_K, Tcrit_K, Pcrit_Pa; };
std::optional<SaturationRange> saturationRange(const std::string& fluid);
/// Its saturation pressure at \p T_K.
std::optional<double> saturationPressure(const std::string& fluid, double T_K);

} // namespace coolsolve
