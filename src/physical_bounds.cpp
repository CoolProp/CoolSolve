#include "coolsolve/physical_bounds.h"
#include "coolsolve/diagram/states.h"
#include "coolsolve/units.h"
#include <algorithm>
#include <cmath>
#include <limits>
#include <optional>
#include <set>
#include <sstream>

namespace coolsolve {

namespace {

constexpr double kInfinity = std::numeric_limits<double>::infinity();
constexpr double kMargin = 1e-6;   ///< a value within this of a bound of a fraction or a humidity is rounding, not a wrong root

/// The variables of a sum of plain variables `a + b + c`; nothing for any other expression.
bool plainSum(const ExprPtr& expr, std::vector<std::string>& names) {
    if (!expr) return false;
    if (expr->is<Variable>()) {
        names.push_back(expr->as<Variable>().flattenedName());
        return true;
    }
    if (!expr->is<BinaryOp>()) return false;
    const BinaryOp& op = expr->as<BinaryOp>();
    return op.op == "+" && plainSum(op.left, names) && plainSum(op.right, names);
}

bool isNumber(const ExprPtr& expr, double value) { return expr && expr->is<NumberLiteral>() && expr->as<NumberLiteral>().value == value; }

}  // namespace

PhysicalBounds::PhysicalBounds(const IR& ir) {
    auto unitOf = [&](const std::string& name, const std::string& otherwise) {
        const VariableInfo* info = ir.getVariable(name);
        return info && !info->units.empty() ? info->units : otherwise;
    };
    const UnitSystem defaults;
    for (const diagram::PropertyCall& call : diagram::propertyCalls(ir)) {
        for (const auto& [name, key] : call.vars) {
            if (key == "T" || key == "Twb" || key == "Tdp")
                bounds_.emplace(name, Bound{UnitConverter::fromSI(0.0, UnitType::Temperature, unitOf(name, defaults.temperature)), kInfinity,
                                            true, "a temperature is above absolute zero"});
            else if (key == "p") bounds_.emplace(name, Bound{0.0, kInfinity, true, "an absolute pressure is positive"});
            else if (key == "rho" || key == "v") bounds_.emplace(name, Bound{0.0, kInfinity, true, "a density or a specific volume is positive"});
            else if (key == "W") bounds_.emplace(name, Bound{-kMargin, kInfinity, false, "a humidity ratio is not negative"});
            // one that a property function gives may exceed 1: models compute it to find whether water condenses
            else if (key == "RH" && !(call.hasOutput && name == call.vars.back().first))
                bounds_.emplace(name, Bound{-kMargin, 1.0 + kMargin, false, "a relative humidity is between 0 and 1"});
        }
    }

    // The compositions: a sum of fractions equal to 1, or the shares of every term of a sum
    std::map<std::string, std::set<std::string, CaseInsensitiveLess>, CaseInsensitiveLess> termsOf;   // total -> its terms
    struct Share { std::string name, part, total; };
    std::vector<Share> shares;
    auto fraction = [&](const std::string& name) {
        bounds_.emplace(name, Bound{-kMargin, 1.0 + kMargin, false, "a fraction of a composition is between 0 and 1"});
    };
    for (const EquationInfo& eq : ir.getEquations()) {
        for (const auto& [side, other] : {std::pair{eq.lhs, eq.rhs}, std::pair{eq.rhs, eq.lhs}}) {
            if (!side || !other) continue;
            std::vector<std::string> names;
            if (plainSum(side, names) && names.size() >= 2) {
                if (isNumber(other, 1.0)) for (const std::string& name : names) fraction(name);
                else if (other->is<Variable>()) termsOf[other->as<Variable>().flattenedName()].insert(names.begin(), names.end());
            }
            if (side->is<BinaryOp>() && other->is<Variable>()) {
                const BinaryOp& op = side->as<BinaryOp>();
                if (op.op == "/" && op.left && op.right && op.left->is<Variable>() && op.right->is<Variable>())
                    shares.push_back({other->as<Variable>().flattenedName(), op.left->as<Variable>().flattenedName(),
                                      op.right->as<Variable>().flattenedName()});
            }
        }
    }
    for (const auto& [total, terms] : termsOf) {
        std::set<std::string, CaseInsensitiveLess> shared;
        std::vector<std::string> fractions;
        for (const Share& share : shares) {
            const auto of = termsOf.find(share.total);
            if (of == termsOf.end() || &of->second != &terms || !terms.count(share.part)) continue;
            shared.insert(share.part);
            fractions.push_back(share.name);
        }
        if (shared.size() == terms.size()) for (const std::string& name : fractions) fraction(name);
    }
}

std::string PhysicalBounds::violation(const std::string& name, double value) const {
    const auto found = bounds_.find(name);
    if (found == bounds_.end()) return "";
    const Bound& bound = found->second;
    if (value > bound.low - (bound.openLow ? 0.0 : 1e-300) && value <= bound.high) return "";
    std::ostringstream ss;
    ss << name << " = " << value << ": " << bound.what;
    return ss.str();
}

double PhysicalBounds::reflected(const std::string& name, double value) const {
    const auto found = bounds_.find(name);
    if (found == bounds_.end()) return value;
    const Bound& bound = found->second;
    if (value < bound.low) value = std::min(2.0 * bound.low - value, bound.high);
    if (value > bound.high) value = std::max(2.0 * bound.high - value, bound.low);
    return value;
}

}  // namespace coolsolve
