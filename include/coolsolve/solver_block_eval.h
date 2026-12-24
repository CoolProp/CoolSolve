#pragma once
/**
 * @file solver_block_eval.h
 * @brief A block as a problem of the solver strategies (internal: src/solver.cpp and src/solver_ladder.cpp).
 */
#include "coolsolve/evaluator.h"
#include "coolsolve/solver.h"

namespace coolsolve {

/**
 * Give \p problem the callback that evaluates \p blockEval: residuals F and, on request, the Jacobian J.
 * Each evaluation that computes the Jacobian also stores the residual scale S of the block in
 * `problem.residualScale` (EvaluationResult::scale), and a residual-only evaluation leaves it as it was:
 * the solvers weight their convergence tests with the scale of the last Jacobian evaluation.
 * The problem is written by its callback: one problem per thread.
 */
void setBlockEvaluate(NonLinearSolver::Problem& problem, BlockEvaluator& blockEval,
                      const VariableValues& externalVars, const StringValues& externalStringVars);

}  // namespace coolsolve
