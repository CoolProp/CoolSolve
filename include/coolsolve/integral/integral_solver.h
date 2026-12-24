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
#include <string>
#include <vector>

namespace coolsolve {

/**
 * @brief Result of a dynamic solve, mirroring `SolveResult` for the algebraic
 *        solver plus the trajectory table.
 */
struct IntegralSolveResult {
    bool success = false;
    /// Cancelled or TimedOut when the march was interrupted; otherwise the status of the solve that failed, if any.
    SolverStatus status = SolverStatus::Success;
    std::string errorMessage;

    IntegralProblem problem;                ///< Extracted dynamic structure.
    std::string method;                     ///< The integrator used (methodToString), "+ Richardson" when extrapolated.

    IntegralTable table;                    ///< Tabulated trajectory.
    int totalSteps = 0;                     ///< Accepted steps taken.
    int rejectedSteps = 0;                  ///< Steps rejected by an adaptive method (RK45, BDF; diagnostics).
    long long rhsEvaluations = 0;           ///< Evaluations of the right-hand side by the integrator, those of
                                            ///< the Jacobians and of the rejected steps included (not the rows).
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
    /// defining the non-variable integrands.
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

    /// Resolve symbolic limits/step: solve the model at the initial point (`t = lower limit`,
    /// auxiliary states 0) and read them. Returns false and sets `error` on failure.
    bool resolveSymbolicInterval(double& t0, double& tf, double& step, std::string& error,
                                 DiagnosticCollector& diag);

    std::unique_ptr<ReducedSystem> march_;                   ///< algebraic subsystem, reused each step

    /// Evaluate the RHS f(t, y) by fixing (t, y) and solving the blocks of the algebraic subsystem that
    /// depend on them (`marchBlocks_`); the integrands are read from the state of `march_`.
    /// Throws std::runtime_error on algebraic failure.
    Eigen::VectorXd evaluateRHS(double t, const Eigen::VectorXd& y);

    /// Read the i-th state's derivative from the last algebraic solve.
    double readDerivative(int stateIndex) const;

    /// Evaluate a state's base expression (initial value at t0) against the
    /// given variable map.
    double evalBaseExpr(const ExprPtr& expr,
                        const std::map<std::string, double, CaseInsensitiveLess>& vars) const;

    /// The blocks of `march_` that depend on the integration variable or on a state, in topological order:
    /// the others are solved once, at the initial point, and keep their values along the trajectory.
    std::vector<size_t> marchBlocks_;

    /// Driver equations (`v = <literal>`) for integrator-owned variables
    /// (states + integration var). Each step the literal is updated to the
    /// integrator's current value so the algebraic solve sees them as fixed.
    static void setDriverValue(ReducedSystem& sys, const std::string& name, double value);
};

}  // namespace coolsolve
