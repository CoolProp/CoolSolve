#pragma once
/**
 * @file solver_starts.h
 * @brief Starting points spread over the thermodynamic states of a model (docs/solver_roadmap.md §9.3).
 */
#include "coolsolve/evaluator.h"
#include "coolsolve/ir.h"
#include <Eigen/Dense>
#include <functional>
#include <string>
#include <vector>

namespace coolsolve {

/// A starting point of a block: its values in the order of the variables of the block, and what it is for the user.
struct BlockStart {
    std::string label;
    Eigen::VectorXd x;
    /// The variables whose value comes from a thermodynamic state; the others keep that of the default guess, and are to
    /// be adjusted to the states by the caller (`settle`).
    std::vector<bool> fromState;
};

/**
 * @brief Starts whose states differ from each other: a start that puts every state of a block at one (T, p) takes away the
 *        temperature and pressure differences that its equations need (a heat exchanger without a temperature difference has
 *        a singular Jacobian).
 *
 * The states are those of the property calls of the model (diagram::groupStates), not of the names of its variables. Each
 * state that the block has to find gets a level of temperature, and each group of equal pressures one of pressure, spread
 * over the range of the values the model already knows (or a wider one); the other properties of the state follow from
 * the property functions. The starts are fixed: two runs give the same.
 *
 * @param block  variables of the block
 * @param state  values of the variables of the model
 * @param isKnown  whether a variable has its solution there: neither one of the block nor one of a block still to be solved,
 *                 which have their guess
 * @param count  how many starts at most
 * @return none when the block has no thermodynamic state to find
 */
std::vector<BlockStart> spreadStarts(const IR& ir, const std::vector<int>& equations, const std::vector<std::string>& block,
                                     const VariableValues& state, const std::function<bool(const std::string&)>& isKnown, int count);

}  // namespace coolsolve
