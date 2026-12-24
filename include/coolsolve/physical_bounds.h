#pragma once
/**
 * @file physical_bounds.h
 * @brief The values that a variable of a model can take physically, from the equations it is in (docs/solver_roadmap.md §6, V6).
 *
 * A root of the equations can be no solution of the problem: a law of mass action written with a square has one with a
 * negative amount of a species. The bounds never change an equation nor limit an iterate: a value outside them is reported
 * (warning W003), and *Try Harder* looks for another root.
 */
#include "coolsolve/ir.h"
#include <map>
#include <string>
#include <vector>

namespace coolsolve {

class PhysicalBounds {
public:
    /**
     * The bounded variables of a model, by what its equations do with them and never by their names:
     *  - the temperatures, pressures, densities and specific volumes of property calls: above absolute zero, above 0;
     *  - the humidity ratios (>= 0) of humid air, and the relative humidities given to a property function (0 to 1);
     *  - the fractions of a composition (0 to 1): the terms of `x_1 + x_2 + ... = 1`, and the shares `y_i = n_i/n` of a sum
     *    `n = n_1 + n_2 + ...` when every term has its share.
     */
    explicit PhysicalBounds(const IR& ir);

    /// What is wrong with \p value for the variable \p name ("n_NO/n_tot is a fraction: 0 to 1"); empty when nothing is.
    std::string violation(const std::string& name, double value) const;

    /// \p value, mirrored in the bound that it exceeds: an equation with a square often has its other root there.
    double reflected(const std::string& name, double value) const;

private:
    struct Bound {
        double low, high;       ///< in the unit of the variable
        bool openLow;           ///< the lower bound itself is not a possible value
        std::string what;
    };
    std::map<std::string, Bound, CaseInsensitiveLess> bounds_;
};

}  // namespace coolsolve
