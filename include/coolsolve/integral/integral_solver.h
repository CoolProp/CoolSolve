#pragma once
/**
 * @file integral_solver.h
 * @brief `IntegralSolver` — orchestrates the time-marching solve for an
 *        equation-based dynamic model.
 *
 * Reuses the algebraic `Solver` *unmodified* at every step: the integral
 * equations are stripped into a reduced "algebraic subsystem" IR, the state
 * variables `y` and the integration variable `t` are fixed as external values
 * each step, and the algebraic solve returns the derivatives `f = dy/dt`. An
 * `Integrator` then advances the state. See `docs/integral_table.md` §3
 * (Architecture) and §3.3 (RHS evaluation strategy).
 */
#include "coolsolve/ast.h"
#include "coolsolve/diagnostic.h"
#include "coolsolve/integral/integral_problem.h"
#include "coolsolve/integral/integral_table.h"
#include "coolsolve/integral/integrator.h"
#include "coolsolve/ir.h"
#include "coolsolve/solver.h"
#include "coolsolve/structural_analysis.h"

#include <memory>
#include <optional>
#include <string>
#include <vector>

namespace coolsolve {

/**
 * @brief Result of a dynamic solve, mirroring `SolveResult` for the algebraic
 *        solver plus the trajectory table.
 */
struct IntegralSolveResult {
    bool success = false;
    /// Success only with `success`; Cancelled or TimedOut when the march was interrupted.
    SolverStatus status = SolverStatus::EvaluationError;
    std::string errorMessage;

    IntegralProblem problem;                ///< Extracted dynamic structure.
    std::string method;                     ///< The integrator used (methodToString), "+ Richardson" when extrapolated.

    IntegralTable table;                    ///< Tabulated trajectory.
    int totalSteps = 0;                     ///< Accepted steps taken.
    int rejectedSteps = 0;                  ///< Steps rejected by an adaptive method (RK45, BDF; diagnostics).
    /// The algebraic solves of the march, those that failed included. A point where both a stage and a row are
    /// needed is solved once, and counted for the one that came first.
    long long rhsEvaluations = 0;           ///< For the right-hand sides, Jacobians and rejected steps included.
    long long jacobianEvaluations = 0;      ///< Of `rhsEvaluations`, those made for the Jacobians.
    long long rowEvaluations = 0;           ///< For the rows of the table.
    std::vector<double> acceptedStepSizes;  ///< Per-step `h` (diagnostics).

    /// Final-step algebraic result (variables, status, block results). Holds the values at
    /// the upper limit; the internal variables of the INTEGRAL extraction are removed.
    SolveResult algebraicResult;

    /// Warnings of the dynamic solve (unknown `$IntegralTable` column, steps that differ...).
    DiagnosticCollector diagnostics;
};

/**
 * @brief Time-marching solver for equation-based dynamic models.
 */
class IntegralSolver {
public:
    /**
     * @param program  Parsed AST (used to build the algebraic subsystem IR;
     *                  function/procedure definitions are preserved).
     * @param ir       Full IR (already inferred/initialised by the runner).
     * @param analysis Structural analysis of the full IR.
     * @param options  Algebraic solver options (reused per step).
     * @param lookupStore Lookup tables (`LOOKUP`, `INTERPOLATE`...) the model reads; owned by the
     *                  caller and must outlive the solver. Every algebraic solve of the march
     *                  (and of the initial point) uses it. May be null for a model without tables.
     */
    IntegralSolver(const Program& program, const IR& ir,
                   const StructuralAnalysisResult& analysis,
                   const SolverOptions& options,
                   const LookupTableStore* lookupStore = nullptr);

    /**
     * @brief March the system from `t0` to `tf` and tabulate the trajectory.
     *
     * The method, step size, and tolerances come from `intOpt`; the algebraic
     * solver options come from the constructor's `options`.
     */
    IntegralSolveResult solve(const IntegratorOptions& intOpt);

    /// Read-only access to the extracted problem (for diagnostics/debug output).
    const IntegralProblem& problem() const { return problem_; }

private:
    const IR& fullIr_;
    SolverOptions solverOpts_;              // copied (caller may pass a temporary)
    const LookupTableStore* lookupStore_;   // not owned; given to every algebraic Solver
    IntegralProblem problem_;

    /// Program of the algebraic subsystem *without* the integrator-owned variables: the
    /// statements of the model minus the equations declaring a user state, with the INTEGRAL
    /// calls of the other equations replaced by their auxiliary states, plus the equations
    /// defining the non-variable integrands and the initial values of the user states.
    Program baseProgram_;
    /// A square reduced system: `baseProgram_` + extra statements, with `v = <literal>` driver
    /// equations for the variables the integrator pins.
    struct ReducedSystem {
        std::unique_ptr<IR> ir;
        std::unique_ptr<StructuralAnalysisResult> analysis;
        std::unique_ptr<Solver> solver;
        std::map<std::string, ExprPtr> drivers;
    };
    std::unique_ptr<ReducedSystem> buildReduced(const std::vector<StmtPtr>& extraStatements,
                                                const std::vector<std::string>& driven) const;

    /// Resolve symbolic limits/step: solve what they depend on and read them. Returns false and sets
    /// `error` when they are not valid; throws as solveBlocks when they cannot be computed.
    bool resolveSymbolicInterval(double& t0, double& tf, double& step, std::string& error,
                                 DiagnosticCollector& diag);

    std::unique_ptr<ReducedSystem> march_;                   ///< algebraic subsystem, reused each step

    /// Evaluate the RHS f(t, y) by fixing (t, y) and solving the blocks of the algebraic subsystem that
    /// depend on them (`marchBlocks_`); the integrands are read from the state of `march_`.
    /// Throws as solveBlocks, or RhsEvaluationError for a state that is not finite.
    /// `solves` counts the algebraic solves: none at the point solved last.
    Eigen::VectorXd evaluateRHS(double t, const Eigen::VectorXd& y, long long& solves);

    /// The point whose solution `march_` holds, and f there: the end of a step, its row and the start of the
    /// next step are one point, solved once.
    struct SolvedPoint { double t; Eigen::VectorXd y, f; bool outputs = false; };   ///< `outputs`: solveOutputs was called
    std::optional<SolvedPoint> solved_;

    /// Solve blocks of `sys` in its current state. On failure, throws "<failure> at <t>: <cause>":
    /// RhsEvaluationError when another point may have a solution, else (an unknown function or fluid, an
    /// interruption) another std::runtime_error. `undefined`: see Solver::solveBlocks.
    void solveBlocks(ReducedSystem& sys, const std::vector<size_t>& blocks, const char* failure,
                     std::optional<double> t = std::nullopt, Solver::UndefinedValues* undefined = nullptr);

    /// " at <integration variable>=<t>", for the messages.
    std::string atPoint(double t) const;
    /// The message with the internal names of the INTEGRAL extraction replaced by what they are in the model.
    std::string inModelTerms(std::string message) const;

    /// The values of `march_` when the current step started, for a method that can try another point: after one
    /// without a solution, the next solves start from them, not from the last iterate of the solve that failed
    /// (which may lead to another root).
    std::vector<double> warmStart_;
    void saveWarmStart();
    void restoreWarmStart();

    /// Read the i-th state's derivative from the last algebraic solve.
    double readDerivative(int stateIndex) const;

    /// The blocks of `march_` that depend on the integration variable or on a state, and the others, solved
    /// once before the march: they keep their values along the trajectory. Both in topological order.
    std::vector<size_t> marchBlocks_, initialBlocks_;

    /// Those of the first that only the results need: explicit variables that no integrand, no block to solve by
    /// iteration and no check equation reads. They are solved at the rows of the table, not at every trial point.
    std::vector<size_t> outputBlocks_;

    /// The outputs without a value at the point solved last (an efficiency 0/0 at the start), with the reason.
    Solver::UndefinedValues undefined_;

    /// Solve `outputBlocks_` at the point solved last by evaluateRHS.
    void solveOutputs();

    /// Driver equations (`v = <literal>`) for integrator-owned variables
    /// (states + integration var). Each step the literal is updated to the
    /// integrator's current value so the algebraic solve sees them as fixed.
    static void setDriverValue(ReducedSystem& sys, const std::string& name, double value);
};

}  // namespace coolsolve
