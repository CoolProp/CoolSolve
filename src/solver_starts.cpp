/**
 * @file solver_starts.cpp
 * @brief Starting points spread over the thermodynamic states of a model (solver_starts.h, docs/solver_roadmap.md §9.3).
 *
 * The unknown temperatures and pressures of a block are put in groups of equal level (one variable, or two that an
 * equation of the block ties to each other), each group gets a level of the range of the known values, and the other
 * properties of each state follow from the property functions at its own (T, p), with its vapour quality or relative
 * humidity when its calls give one.
 */
#include "coolsolve/solver_starts.h"
#include "coolsolve/diagram/states.h"
#include "coolsolve/fluids.h"
#include "coolsolve/units.h"
#include "coolsolve/variable_inference.h"
#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <numeric>
#include <optional>
#include <set>

namespace coolsolve {

namespace {

constexpr double kNaN = std::numeric_limits<double>::quiet_NaN();
constexpr double kAtmosphere = 101325.0;

/// How the levels of a start are spread: the range of the known temperatures and its extension (K), and the order of the
/// levels among the groups. A `hot` spread is for flames and furnaces: ideal gases only.
struct Spread {
    enum class Order { Rising, Falling, Mixed };
    const char* label;
    double below, above;
    Order order;
    double shift;       ///< of the mixed order
    double humidity;    ///< relative humidity of humid air
    bool hot = false;
    double top = 1.0;   ///< the part of the range that is used, from its low end
};

const std::vector<Spread>& spreads() {
    using O = Spread::Order;
    static const std::vector<Spread> all = {
        {"states spread over the known temperatures", 0, 0, O::Rising, 0, 0.7},
        {"states spread over the known temperatures, falling", 0, 0, O::Falling, 0, 0.7},
        {"states mixed over a wider range", 10, 40, O::Mixed, 0.3, 0.8},
        {"states at flame temperatures", 0, 0, O::Falling, 0, 0.5, true},
        {"states spread over a wider range", 10, 40, O::Rising, 0, 0.5},
        {"states spread over a wider range, falling", 10, 40, O::Falling, 0, 0.5},
        {"states mixed over the known temperatures", 0, 0, O::Mixed, 0.8, 0.9},
        {"states mixed over a wide range", 20, 100, O::Mixed, 0.1, 0.5},
        {"states at flame temperatures, rising", 0, 0, O::Rising, 0, 0.5, true},
        {"states spread over a wide range, falling", 20, 100, O::Falling, 0, 0.5},
        {"states in the lower half of the known temperatures, falling", 0, 0, O::Falling, 0, 0.9, false, 0.6},
        {"states mixed otherwise over a wide range", 20, 100, O::Mixed, 0.55, 0.5},
    };
    return all;
}

/// The level in (0, 1) of group \p k of \p n.
double levelOf(const Spread& spread, size_t k, size_t n) {
    constexpr double golden = 0.6180339887498949;
    const double rank = (static_cast<double>(k) + 0.5) / static_cast<double>(n);
    switch (spread.order) {
        case Spread::Order::Rising: return rank;
        case Spread::Order::Falling: return 1.0 - rank;
        case Spread::Order::Mixed: break;
    }
    const double u = spread.shift + golden * static_cast<double>(k);
    return u - std::floor(u);
}

struct Interval {
    double low = std::numeric_limits<double>::infinity(), high = -std::numeric_limits<double>::infinity();
    bool empty() const { return low > high; }
    void add(double v) { low = std::min(low, v); high = std::max(high, v); }
};

using Names = std::map<std::string, size_t, CaseInsensitiveLess>;

/// The groups of variables of one level: each variable of \p kind is a group, joined with the other one of an equation whose
/// only unknowns are the two.
class LevelGroups {
public:
    void add(const std::string& name) {
        if (index_.emplace(name, parent_.size()).second) parent_.push_back(parent_.size());
    }
    bool has(const std::string& name) const { return index_.count(name) > 0; }
    void join(const std::string& a, const std::string& b) {
        const size_t i = find(index_.at(a)), j = find(index_.at(b));
        parent_[std::max(i, j)] = std::min(i, j);
    }
    /// The group of a variable, numbered in the order of their first variable.
    size_t groupOf(const std::string& name) const {
        const size_t root = find(index_.at(name));
        size_t number = 0;
        for (size_t i = 0; i < root; ++i) number += find(i) == i;
        return number;
    }
    size_t count() const {
        size_t n = 0;
        for (size_t i = 0; i < parent_.size(); ++i) n += find(i) == i;
        return n;
    }

private:
    size_t find(size_t i) const {
        while (parent_[i] != i) i = parent_[i];
        return i;
    }
    Names index_;
    std::vector<size_t> parent_;
};

}  // namespace

std::vector<BlockStart> spreadStarts(const IR& ir, const std::vector<int>& equations, const std::vector<std::string>& block,
                                     const VariableValues& state, const std::function<bool(const std::string&)>& isKnown, int count) {
    std::vector<BlockStart> starts;
    Names position;
    for (size_t i = 0; i < block.size(); ++i) position.emplace(block[i], i);
    auto unknown = [&](const std::string& name) { return position.count(name) > 0; };
    auto unitsOf = [&](const std::string& name) {
        const VariableInfo* info = ir.getVariable(name);
        return info ? info->units : std::string();
    };
    auto known = [&](const std::string& name, UnitType type, const char* defaultUnit) -> double {   // in SI; NaN for an unknown
        const auto found = state.find(name);
        if (found == state.end() || !isKnown(name)) return kNaN;
        const std::string units = unitsOf(name);
        return UnitConverter::toSI(found->second, type, units.empty() ? defaultUnit : units);
    };
    const UnitSystem defaults;
    auto knownT = [&](const std::string& name) { return known(name, UnitType::Temperature, defaults.temperature.c_str()); };
    auto knownP = [&](const std::string& name) { return known(name, UnitType::Pressure, defaults.pressure.c_str()); };

    // The states with a variable to find, and the range of the temperatures and pressures the model already knows
    const std::vector<diagram::CallGroup> all = diagram::groupCalls(diagram::propertyCalls(ir));
    std::vector<const diagram::CallGroup*> states;
    Interval temperatures;
    std::map<std::string, Interval> pressures;   // by fluid
    LevelGroups groupsT, groupsP;   // of the unknowns of the block
    bool onlyIdealGases = true;
    for (const diagram::CallGroup& group : all) {
        bool hasUnknown = false;
        for (const auto& [key, name] : group.vars) {
            hasUnknown = hasUnknown || unknown(name);
            if (key == "T" || key == "Twb" || key == "Tdp") {
                const double T = knownT(name);
                if (std::isfinite(T) && T > 0.0) temperatures.add(T);
            } else if (key == "p") {
                const double p = knownP(name);
                if (std::isfinite(p) && p > 0.0) pressures[group.fluid].add(p);
            }
        }
        if (!hasUnknown) continue;
        states.push_back(&group);
        const auto T = group.vars.find("T"), p = group.vars.find("p");
        if (T != group.vars.end() && unknown(T->second)) groupsT.add(T->second);
        if (p != group.vars.end() && unknown(p->second)) groupsP.add(p->second);
        const auto fluid = FluidRegistry::getFluid(group.fluid);
        onlyIdealGases = onlyIdealGases && fluid && fluid->getType() == FluidType::IdealGas;
    }
    if (states.empty()) return starts;
    // Two temperatures (or pressures) that an equation ties to each other have one level; a variable that is equal to one
    // (P_2 = P_ex) belongs to them even if no property call reads it
    std::vector<std::pair<std::string, std::string>> equalities, pairs;
    for (const int id : equations) {
        const EquationInfo& eq = ir.getEquations()[id];
        std::vector<std::string> unknowns;
        for (const std::string& name : eq.variables)
            if (unknown(name)) unknowns.push_back(name);
        if (unknowns.size() != 2) continue;
        pairs.emplace_back(unknowns[0], unknowns[1]);
        if (eq.lhs && eq.rhs && eq.lhs->is<Variable>() && eq.rhs->is<Variable>()) equalities.push_back(pairs.back());
    }
    for (int pass = 0; pass < 2; ++pass)
        for (LevelGroups* groups : {&groupsT, &groupsP})
            for (const auto& [a, b] : equalities) {
                if (groups->has(a)) groups->add(b);
                else if (groups->has(b)) groups->add(a);
            }
    for (LevelGroups* groups : {&groupsT, &groupsP})
        for (const auto& [a, b] : pairs)
            if (groups->has(a) && groups->has(b)) groups->join(a, b);
    if (temperatures.empty()) { temperatures.add(283.15); temperatures.add(323.15); }
    if (temperatures.high - temperatures.low < 10.0) { temperatures.low -= 10.0; temperatures.high += 10.0; }

    for (const Spread& spread : spreads()) {
        if (static_cast<int>(starts.size()) >= count) break;
        if (spread.hot && !onlyIdealGases) continue;
        const double Tlow = spread.hot ? temperatures.high + 300.0 : std::max(temperatures.low - spread.below, 1.0);
        const double Thigh = spread.hot ? temperatures.high + 2200.0 : Tlow + spread.top * (temperatures.high + spread.above - Tlow);
        BlockStart start;
        start.label = spread.label;
        start.x.resize(static_cast<Eigen::Index>(block.size()));
        start.fromState.assign(block.size(), false);
        for (size_t i = 0; i < block.size(); ++i) {
            const auto found = state.find(block[i]);
            start.x[static_cast<Eigen::Index>(i)] = found == state.end() ? 1.0 : found->second;
        }

        size_t anonymous = groupsT.count();   // the states without a temperature variable take the levels after the others
        const size_t levels = std::max<size_t>(1, anonymous + static_cast<size_t>(std::count_if(states.begin(), states.end(),
            [](const diagram::CallGroup* s) { return !s->vars.count("T") && !s->numbers.count("T"); })));
        for (const diagram::CallGroup* s : states) {
            const auto variable = [&](const char* key) -> const std::string* {
                const auto found = s->vars.find(key);
                return found == s->vars.end() ? nullptr : &found->second;
            };
            const auto number = [&](const char* key) {
                const auto found = s->numbers.find(key);
                return found == s->numbers.end() ? kNaN : found->second;
            };
            const auto fluid = FluidRegistry::getFluid(s->fluid);
            if (!fluid) continue;
            const bool humidAir = fluid->getType() == FluidType::HumidAir;
            const auto saturation = saturationRange(s->fluid);

            // Pressure: known, or the level of its group between the pressures known for the fluid and, for a fluid that
            // can condense, those of saturation at the range of temperatures
            double p = kNaN;
            if (const std::string* name = variable("p"); name && isKnown(*name)) p = knownP(*name);
            else if (!name && std::isfinite(number("p"))) p = UnitConverter::toSI(number("p"), UnitType::Pressure, defaults.pressure);
            if (!(p > 0.0)) {
                Interval range;
                if (const auto found = pressures.find(s->fluid); found != pressures.end()) range = found->second;
                if (saturation && saturation->Tmin_K < Thigh) {
                    for (const double T : {Tlow, Thigh}) {
                        const double Ts = std::max(T, saturation->Tmin_K);
                        if (Ts >= saturation->Tcrit_K) range.add(1.3 * saturation->Pcrit_Pa);
                        else if (const auto psat = saturationPressure(s->fluid, Ts)) range.add(*psat);
                    }
                }
                if (range.empty()) range.add(kAtmosphere);
                const std::string* name = variable("p");
                const double level = name && groupsP.has(*name) ? levelOf(spread, groupsP.groupOf(*name), groupsP.count()) : 0.5;
                p = range.low * std::pow(range.high / range.low, level);
            }

            // Temperature: known, or fixed by another known property at that pressure, or the level of its group
            double T = kNaN;
            const std::string* nameT = variable("T");
            if (nameT && isKnown(*nameT)) T = knownT(*nameT);
            else if (!nameT && std::isfinite(number("T"))) T = UnitConverter::toSI(number("T"), UnitType::Temperature, defaults.temperature);
            for (const char* key : {"s", "h"}) {
                const std::string* name = variable(key);
                if (std::isfinite(T) || humidAir || !name || !isKnown(*name) || !state.count(*name)) continue;
                if (const auto at = temperatureAt(s->fluid, p, key, state.at(*name), unitsOf(*name))) T = *at;
            }
            if (!(T > 0.0)) {
                const size_t group = nameT && groupsT.has(*nameT) ? groupsT.groupOf(*nameT) : anonymous++;
                T = Tlow + (Thigh - Tlow) * levelOf(spread, group, levels);
            }

            // The third property: the relative humidity of humid air, or the quality of a two-phase state
            double third = humidAir ? number("RH") : number("Q");
            if (const std::string* name = variable(humidAir ? "RH" : "Q"))
                third = isKnown(*name) && state.count(*name) ? state.at(*name) : (humidAir ? spread.humidity : 0.5);
            else if (humidAir && !std::isfinite(third)) third = spread.humidity;
            if (humidAir) third = std::clamp(third, 0.01, 1.0);
            else if (!(third >= 0.0 && third <= 1.0)) third = kNaN;

            for (const auto& [key, name] : s->vars) {
                const auto found = position.find(name);
                if (found == position.end() || start.fromState[found->second]) continue;
                const auto value = computeStateValue(s->fluid, key, T, p, third, unitsOf(name));
                if (!value || !std::isfinite(*value)) continue;
                start.x[static_cast<Eigen::Index>(found->second)] = *value;
                start.fromState[found->second] = true;
            }
        }
        for (int pass = 0; pass < 2; ++pass)
            for (const auto& [a, b] : equalities) {
                const size_t i = position.at(a), j = position.at(b);
                if (start.fromState[i] == start.fromState[j]) continue;
                const size_t from = start.fromState[i] ? i : j, to = start.fromState[i] ? j : i;
                start.x[static_cast<Eigen::Index>(to)] = start.x[static_cast<Eigen::Index>(from)];
                start.fromState[to] = true;
            }
        if (std::find(start.fromState.begin(), start.fromState.end(), true) != start.fromState.end()) starts.push_back(std::move(start));
    }
    return starts;
}

}  // namespace coolsolve
