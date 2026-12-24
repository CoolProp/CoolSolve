#pragma once

#include "evaluator.h"
#include "lookup_table.h"
#include "structural_analysis.h"
#include "diagnostic.h"
#include <Eigen/Dense>
#include <functional>
#include <map>
#include <set>
#include <string>
#include <vector>
#include <chrono>
#include <thread>
#include <mutex>
#include <atomic>
#include <future>
#include <optional>

namespace coolsolve {

// ============================================================================
// Solver Status & Options
// ============================================================================

/**
 * @brief Status codes for solver operations.
 */
enum class SolverStatus {
    Success,           // Converged to solution
    MaxIterations,     // Reached max iterations without converging
    LineSearchFailed,  // Line search couldn't find a descent direction
    SingularJacobian,  // Jacobian is singular or near-singular
    InvalidInput,      // Invalid input (e.g., wrong dimensions)
    EvaluationError,   // Error during function evaluation
    Diverged,          // Solution diverged (residual increasing)
    ParseFailed,       // Input failed to parse
    Cancelled,         // Stopped by the user, or by another attempt that solved the block: never retried
    TimedOut,          // The deadline of the solve passed: never retried
    CheckFailed        // The solver converged but the verification of the original equations refused the result
};

/// The message of an interrupted strategy: "<who>: cancelled", or that the time budget of the solve is used up.
std::string interruptionMessage(const std::string& who, SolverStatus status);

/// True for the statuses that end a solve from outside (Cancelled, TimedOut): no other strategy is tried.
inline bool isInterruption(SolverStatus status) {
    return status == SolverStatus::Cancelled || status == SolverStatus::TimedOut;
}

/**
 * @brief Convert SolverStatus to string for logging.
 */
std::string statusToString(SolverStatus status);

/**
 * @brief Identifies a solver algorithm that can be used in the solver pipeline.
 *
 * Each value corresponds to a concrete NonLinearSolver subclass.
 * Solvers can be composed into fallback chains or run in parallel.
 */
enum class SolverStrategy {
    Newton,            ///< Damped Newton-Raphson with backtracking line search
    TrustRegion,       ///< Trust-region dogleg method
    LevenbergMarquardt,///< Levenberg-Marquardt (damped least-squares)
    Partitioned,       ///< Per-variable diagonal updates (tear-based)
    BisectionND,       ///< Multi-dimensional bisection (small systems only, n≤8)
    Homotopy,          ///< Homotopy continuation (global convergence)
    Kinsol,            ///< SUNDIALS-KINSOL-style inexact Newton / Picard / Anderson-accelerated fixed point
    PseudoTransient    ///< Pseudo-transient continuation (steady state of the pseudo-time flow V dx/dt = -F)
};

/**
 * @brief Globalisation strategy for the KINSOL solver (SUNDIALS KIN_* modes).
 *
 * Mirrors the three globalisation strategies of SUNDIALS KINSOL.  Selected at
 * solve time via `SolverOptions::kinsolGlobalStrategy`.
 */
enum class KinsolGlobalStrategy {
    LineSearch,  ///< KIN_LINESEARCH: inexact Newton + Dennis-Schnabel line search (default)
    Picard,      ///< KIN_PICARD:     fixed-point (Richardson) iteration x ← x − ωF
    FixedPoint   ///< KIN_FP:         fixed-point iteration with Anderson acceleration
};

/**
 * @brief Convert SolverStrategy to a human-readable string.
 */
std::string strategyToString(SolverStrategy strategy);

/**
 * @brief Parse a solver strategy name (case-insensitive) to enum.
 * @return true if parsing succeeded, false if the name is unknown.
 */
bool parseStrategy(const std::string& name, SolverStrategy& out);

/**
 * @brief Execution mode for the solver pipeline.
 *
 * - Sequential: solvers are tried one after another (fallback chain).
 * - Parallel:   solvers are launched simultaneously in separate threads;
 *               the first one to converge wins and the others are cancelled.
 */
enum class SolverPipelineMode {
    Sequential,  ///< Try solvers in order; stop at first success (default)
    Parallel     ///< Run solvers concurrently; first success wins
};

/**
 * @brief Convert SolverPipelineMode to string.
 */
std::string pipelineModeToString(SolverPipelineMode mode);

/**
 * @brief When to engage the multi-start fallback on a failed block.
 *
 * Replaces the legacy boolean `multiStartEnabled`.  The legacy flag is still
 * parsed from `coolsolve.conf` for backward compatibility and mapped to one
 * of these modes (`true` → `Always`, `false` → `Never`).
 */
enum class MultiStartMode {
    Always,        ///< Engage on every solve (legacy multiStartEnabled = true)
    InDeepSearch,  ///< Engage only when running a Deep Search (default)
    Never          ///< Never engage (legacy multiStartEnabled = false)
};

/**
 * @brief Convert MultiStartMode to string.
 */
std::string multiStartModeToString(MultiStartMode mode);

/**
 * @brief Parse a multi-start mode name (case-insensitive) to enum.
 * @return true if parsing succeeded, false if the name is unknown.
 */
bool parseMultiStartMode(const std::string& name, MultiStartMode& out);

/**
 * @brief Options for non-linear solvers.
 */
struct SolverOptions {
    int maxIterations = 100;          // Maximum Newton iterations
    double tolerance = 1e-9;          // Convergence tolerance (||F||_inf)
    double relativeTolerance = 1e-9;  // Relative tolerance (||F|| / ||F0||)
    double stepTolerance = 1e-12;     // Minimum step size
    bool verbose = false;             // Print iteration info
    
    // Line search options
    double lsAlpha = 1e-4;            // Armijo condition parameter
    double lsRho = 0.5;              // Step reduction factor
    int lsMaxIterations = 100;        // Max line search iterations
    double lsMinStep = 1e-10;         // Minimum step size in line search

    // Non-monotone line search (Grippo, Lampariello, Lucidi 1986).
    // Instead of requiring strict decrease at every step (monotone Armijo),
    // compare against the maximum merit value over the last M iterations.
    // This helps escape narrow curved valleys and saddle points that trap
    // monotone methods.  M=1 gives standard monotone behavior.
    // Applied to Newton (Armijo), TrustRegion (acceptance), and LM (acceptance).
    int lsNonMonotoneMemory = 10;     // Non-monotone memory M (default 10; 1 = monotone)

    // Variable scaling
    bool enableScaling = true;        // Enable automatic variable scaling for improved conditioning

    // Equation scaling, the row counterpart of enableScaling: when true, every Newton step of Newton, TrustRegion
    // and KINSOL (line search) solves the row- and column-equilibrated system (solveEquilibrated, solver_common.h),
    // so that a block whose equations have terms of very different sizes (an energy balance of 1E9 beside mole
    // fractions) keeps the directions of its small equations. LM and BisectionND are unchanged. Default off: the
    // plain column-pivoting QR of J, bit for bit. Forced on by Deep Search ("Try Harder").
    bool enableEquationScaling = false;

    // --- Broyden quasi-Newton (Jacobian reuse) ---
    // When > 0, the Newton solver computes a full Jacobian every K iterations
    // and uses Broyden rank-1 updates in between, saving O(n) CoolProp calls
    // per intermediate iteration.  If a Broyden step fails the line search,
    // a full Jacobian is automatically recomputed.  0 = disabled (default).
    int broydenRecomputeInterval = 0;

    // Trust region options
    double trInitialRadius = 10.0;    // Initial trust region radius (larger for aggressive steps)
    double trMaxRadius = 1000.0;      // Maximum trust region radius
    double trEta = 0.05;              // Threshold for accepting step (rho >= eta) - more lenient
    double trShrinkFactor = 0.5;      // Factor to shrink trust region on rejection (less aggressive)
    double trGrowFactor = 2.0;        // Factor to grow trust region on good steps
    bool trAdaptiveRadius = true;     // Adaptive initial radius based on Cauchy step norm

    // --- Broyden quasi-Newton for TrustRegion (hybrd-style Jacobian reuse) ---
    // When > 0, TrustRegion computes a full Jacobian every K iterations and
    // maintains a Broyden rank-1 approximation in between, saving O(n)
    // CoolProp calls per intermediate iteration. The Broyden state is kept
    // as an incrementally-updated QR factorization (Golub & Van Loan,
    // "Matrix Computations" Sec. 12.5, via solver_hybrd_qr.h) rather than a
    // raw dense matrix, for improved numerical stability across many
    // updates. 0 = disabled (default).
    int trBroydenRecomputeInterval = 0;
    // Powell restart criterion: force a full Jacobian recompute after this
    // many consecutive rejected steps while using a Broyden approximation
    // (MINPACK hybrd uses 2). Only relevant when trBroydenRecomputeInterval > 0.
    int trBroydenRestartRejects = 2;

    // Levenberg-Marquardt options
    double lmInitialLambda = 1e-3;    // Initial damping parameter
    double lmLambdaIncrease = 10.0;   // Factor to increase lambda on bad step (fallback; see Nielsen)
    double lmLambdaDecrease = 0.1;    // Factor to decrease lambda on good step (fallback; see Nielsen)
    double lmMinLambda = 1e-12;       // Minimum damping parameter
    double lmMaxLambda = 1e8;         // Maximum damping parameter
    bool lmNielsenUpdate = true;      // Use Nielsen's smooth lambda adaptation (default: true)
    bool lmGeodesicAcceleration = true; // Add geodesic acceleration correction (1 extra eval/iter)

    // Partitioned block solver options (variable-wise updates)
    int partitionedMaxIterations = 300;   // Max iterations for partitioned solver
    double partitionedRelaxation = 0.6;   // Relaxation factor for updates (0 < w <= 1)
    double partitionedMinDiagonal = 1e-12; // Minimum |dF_i/dx_i| to update variable
    int partitionedMinBlockSize = 4;      // Only use partitioned solver for blocks >= this size

    // --- Tearing (structural decomposition of algebraic loops) ---
    // When enabled, blocks above tearingMinBlockSize are solved by selecting a tear set
    // (feedback vertex set), solving the acyclic part sequentially, then Newton on tear residuals.
    bool enableTearing = false;           // Use tearing for large blocks when true
    int tearingMaxIterations = 100;      // Max outer (tear) Newton iterations
    int tearingMinBlockSize = 3;         // Only apply tearing to blocks of this size or larger
    int tearingInnerIterations = 5;      // Max 1D iterations per equation in acyclic solve

    // --- Symbolic Block Reduction ---
    // When enabled, blocks are pre-processed to reduce their size before the
    // iterative solver runs.  Techniques: explicit extraction, CoolProp call
    // inversion, and equation substitution.  Off by default (zero overhead).
    bool enableSymbolicReduction = false;

    // --- Multi-start fallback (roadmap §4.2) ---
    // When a multi-variable block fails the entire solver pipeline, the solver
    // retries it from a small set of alternative starting points derived from
    // each variable's inferred physical kind (pressure / temperature / enthalpy
    // ...).  This rescues models whose default initial guess lies in the wrong
    // convergence basin — the dominant failure mode when no .initials file is
    // provided.  Zero overhead when every block converges on the first try:
    // the candidate search only triggers after a block failure.
    // Size-1 blocks are skipped (Newton1D already does its own multi-probe).
    //
    // -- Legacy boolean (deprecated, kept for backward compatibility) --
    // Setting `multiStartEnabled = false` in coolsolve.conf forces
    // MultiStartMode::Never.  Setting it to `true` forces Always.  When both
    // are present in the file, the last one wins.  When neither is present,
    // `multiStartMode` (default InDeepSearch) decides.
    bool multiStartEnabled = true;
    // Canonical multi-start engagement mode (default: InDeepSearch).
    MultiStartMode multiStartMode = MultiStartMode::InDeepSearch;
    // Number of alternative starting points to try on a failed block.
    // Each candidate replays the full solver pipeline, so large values increase
    // the worst-case cost of a failure.  Default: 4.
    int  multiStartMaxRestarts = 4;
    // Number of threads used to evaluate multi-start candidates concurrently.
    // 1  = sequential (bit-for-bit identical to the original behaviour,
    //      zero threading overhead).
    // N>1= run up to N candidates concurrently (first-to-converge wins).
    // 0  = auto: min(hardware_concurrency, number of candidates).
    // Only consulted when multi-start is engaged (a block actually fails
    // and the mode allows it) — zero overhead otherwise.  Parallel candidates
    // reuse the thread-safe solveBlockSequential core (see
    // Solver::solveBlockMultiStartParallel).  Default: 4 — multi-start only
    // triggers on failure, so the threading overhead is amortised across the
    // expensive candidate re-solves.
    int  multiStartNumCores = 4;

    // --- BisectionND options ---
    // BisectionND is a derivative-free sign-change bisection solver.
    // It is only feasible for small blocks because it requires 2^n function evaluations
    // per probe phase, and the iteration cost also grows exponentially with n.
    // Blocks larger than bisectionNDMaxBlockSize are automatically skipped (InvalidInput).
    int bisectionNDMaxBlockSize = 8;   // Skip BisectionND for blocks with more than this many unknowns.
                                       // Default: 8. Increase with caution: cost is exponential in n.
    // Multiplier applied to maxIterations for the BisectionND bisection loop.
    // Because bisection converges slowly (linear), more iterations than Newton-type
    // solvers are often needed.  bisectionNDMaxBlockSize is unaffected by this factor.
    // Example: bisectionNDIterFactor = 5 gives 500 bisection steps when maxIterations = 100.
    double bisectionNDIterFactor = 1.0; // Multiplier for max bisection iterations (default: 1.0).

    // --- KINSOL options (SUNDIALS KINSOL-style solver) ---
    // KINSOL is a pipeline solver available as the strategy "Kinsol".  It is
    // OFF by default (not in the default pipeline); add it via
    //   solverPipeline = Newton, ..., Kinsol
    // Three globalisation strategies mirror SUNDIALS KIN_* and are selected by
    // `kinsolGlobalStrategy`:
    //   LineSearch – inexact Newton + Dennis-Schnabel line search.  Uses the
    //                Jacobian (exact linear solve via Householder QR).  The
    //                line search uses quadratic/cubic interpolation with the
    //                Armijo sufficient-decrease test on 0.5||F||², which is
    //                more sophisticated than the geometric backtracking used
    //                by the Newton solver.  (Default.)
    //   Picard     – fixed-point (Richardson) iteration x ← x − ωF(x).  No
    //                Jacobian.  Converges when ρ(I − ωJ) < 1.
    //   FixedPoint – fixed-point iteration with Anderson acceleration
    //                (Anderson 1965, Walker & Ni 2011).  Derivative-free; can
    //                converge for blocks where the Jacobian is zero/singular.
    // The mode is shared by every "Kinsol" entry in the pipeline.
    KinsolGlobalStrategy kinsolGlobalStrategy = KinsolGlobalStrategy::LineSearch;

    // Sufficient-decrease coefficient α for the KINSOL line search (Armijo).
    // Range (0, 1).  Smaller → stricter decrease.  (Default: 1e-4, as in SUNDIALS.)
    double kinsolLineSearchAlpha = 1e-4;

    // Maximum number of backtracking trials in the KINSOL line search per
    // Newton iteration.  (Default: 30.)
    int kinsolLineSearchMaxIters = 30;

    // Relaxation ω for Picard iteration: x_{k+1} = x_k − ω F(x_k).
    // Must be > 0.  (Default: 1.0.)
    double kinsolPicardOmega = 1.0;

    // History depth m for Anderson acceleration (KIN_FP).  Range [0, ~20].
    // m = 0 disables acceleration (degenerates to plain fixed point).
    // (Default: 5.)
    int kinsolAndersonDepth = 5;

    // Damping/relaxation θ for Anderson acceleration: the accepted iterate is
    // x_{k+1} = x_k + θ·(x_Anderson − x_k).  θ = 1 → pure Anderson (default);
    // θ < 1 → damped, more conservative.  Range (0, 1].  (Default: 1.0.)
    double kinsolAndersonRelaxation = 1.0;

    // --- Solver pipeline configuration ---
    // The pipeline defines which solvers to try and in what order.
    // Default: Newton.
    // BisectionND automatically returns InvalidInput for blocks > bisectionNDMaxBlockSize and is skipped.
    std::vector<SolverStrategy> solverPipeline = {
        SolverStrategy::Newton
    };

    /// Execution mode: sequential fallback or parallel (first-to-solve wins)
    SolverPipelineMode pipelineMode = SolverPipelineMode::Sequential;

    // --- Deep Search ("Try Harder") pipeline ---
    //
    // When `deepSearch` is true (set transiently by the GUI's "Try Harder"
    // button — never read from coolsolve.conf), the solver substitutes
    // `deepSearchPipeline` for `solverPipeline` and additionally forces
    // `enableTearing = true`, `enableSymbolicReduction = true` and
    // `enableEquationScaling = true` so that the hardest possible pass is
    // applied.  Default deepSearchPipeline is the
    // full sequential chain so that a single click tries every available
    // strategy before giving up.  Users may customise it (e.g. drop
    // BisectionND for very large models) via the `deepSearchPipeline` key in
    // coolsolve.conf.
    std::vector<SolverStrategy> deepSearchPipeline = {
        SolverStrategy::Newton,
        SolverStrategy::TrustRegion,
        SolverStrategy::LevenbergMarquardt,
        SolverStrategy::BisectionND,
        SolverStrategy::Homotopy,
        SolverStrategy::Partitioned,
        SolverStrategy::Kinsol
    };

    /// Execution mode for the Deep Search pipeline.
    SolverPipelineMode deepSearchPipelineMode = SolverPipelineMode::Sequential;

    /// Transient flag: when true, the solver uses `deepSearchPipeline` and
    /// forces tearing, symbolic reduction and equation scaling.  Set by the
    /// GUI "Try Harder" button via the `/api/v1/solve` body (`{"deepSearch": true}`); never
    /// parsed from coolsolve.conf.
    bool deepSearch = false;

    // Performance and safety
    int timeoutSeconds = 0;           // Budget of a whole solve (one point of a parametric study), in s (0 = none)

    // Progress callback (optional, for GUI/SSE reporting)
    // Called at the start/end of each block solve.
    // Parameters: blockIndex, totalBlocks, event ("start"/"done"/"fail"), iterations, residualNorm
    using ProgressCallback = std::function<void(
        int blockIndex, int totalBlocks,
        const std::string& event,
        int iterations, double residualNorm
    )>;
    ProgressCallback progressCallback = nullptr;

    // Cancellation token (optional, for GUI stop button)
    // Every strategy checks it at each iteration and ends with SolverStatus::Cancelled.
    std::atomic<bool>* cancelToken = nullptr;

    // --- Interruption (internal: set by the solver, never read from coolsolve.conf) ---
    // One absolute deadline for the whole solve: startClock() derives it from timeoutSeconds, and every copy of the
    // options (a strategy, a corrector, a worker thread) carries it.
    std::chrono::steady_clock::time_point deadline = std::chrono::steady_clock::time_point::max();
    // Raised by another attempt at the same block whose success makes this one useless (parallel attempts).
    const std::atomic<bool>* stopFlag = nullptr;

    // Passes through the pipeline while each lowers the residual (solveBlockSequential); fewer for an attempt of the ladder.
    int pipelineRounds = 10;

    /// Set the deadline `timeoutSeconds` from now, unless there is none to set or an earlier one already runs.
    void startClock() {
        if (timeoutSeconds > 0)
            deadline = std::min(deadline, std::chrono::steady_clock::now() + std::chrono::seconds(timeoutSeconds));
    }

    /// Why the solve must stop now: Cancelled (the user, or a parallel attempt that won) or TimedOut; nothing to go on.
    std::optional<SolverStatus> interruption() const {
        if ((cancelToken && cancelToken->load(std::memory_order_relaxed)) ||
            (stopFlag && stopFlag->load(std::memory_order_relaxed)))
            return SolverStatus::Cancelled;
        if (deadline != std::chrono::steady_clock::time_point::max() && std::chrono::steady_clock::now() >= deadline)
            return SolverStatus::TimedOut;
        return std::nullopt;
    }
    
    // CoolProp integration options
    CoolPropConfig coolpropConfig;

    // --- LaTeX Report ---
    // When true, a comprehensive LaTeX report is generated after a successful
    // solve.  The report includes model equations, variable solutions, block
    // structure, and solver statistics.  In debug mode (-d) this is always
    // enabled.  In non-debug mode the .tex file is written next to the model.
    // Configurable via coolsolve.conf: enableLatexReport = true/false
    bool enableLatexReport = true;

    // LaTeX compiler (default: pdflatex).  Used by the GUI to compile the
    // generated .tex file into a PDF report.  The server runs only pdflatex,
    // xelatex or lualatex and refuses any other value (src/server.cpp).
    std::string latexCompiler = "pdflatex";

    // --- Debug output ---
    // When non-empty, the solver writes a Markdown file (one per solve) showing
    // original vs reduced equations for every block where symbolic reduction
    // was applied.  Useful for inspecting what the reduction pass did.
    std::string debugReductionPath;

    // --- Equation-based integration (INTEGRAL / $IntegralTable) ---
    // All inert by default: a model without an INTEGRAL() call never reaches
    // this code path (zero overhead). Stored as plain values so solver.h stays
    // decoupled from the integrator module; the runner maps them into
    // IntegratorOptions via makeIntegratorOptions().
    //   integralMethod: "EulerExplicit" | "EulerImplicit" | "RK4" | "RK45" | "BDF"
    std::string integralMethod   = "RK4";   // integration method (default: RK4)
    double integralFixedStep     = 0.0;     // 0 => derive from integralMaxSteps
    int    integralMaxSteps      = 1000;    // upper bound on number of steps
    double integralRelTol        = 1e-6;    // RK45 / BDF relative error control (and Newton weights of BDF, EulerImplicit)
    double integralAbsTol        = 1e-9;    // RK45 / BDF absolute error floor (same uses)
    double integralMinStep       = 0.0;     // RK45 / BDF minimum step (0 = auto)
    double integralMaxStep       = 0.0;     // RK45 / BDF maximum step (0 = auto)
    bool   integralRichardson    = false;   // Richardson extrapolation (fixed step)
    double integralOutputInterval= 0.0;     // default output spacing when
                                            //   $IntegralTable omits the ':n'

    /**
     * @brief Resolve the multi-start engagement rule against the current
     *        run-time state.
     *
     * Combines the legacy `multiStartEnabled` bool with the canonical
     * `multiStartMode` enum:
     *   - `multiStartEnabled == false` always wins (legacy off).
     *   - `Always`       → engaged.
     *   - `Never`        → not engaged.
     *   - `InDeepSearch` → engaged only when `deepSearch == true`.
     */
    bool isMultiStartActive() const {
        if (!multiStartEnabled) return false;
        switch (multiStartMode) {
            case MultiStartMode::Always:       return true;
            case MultiStartMode::Never:        return false;
            case MultiStartMode::InDeepSearch: return deepSearch;
        }
        return false;
    }
};

/**
 * @brief Load solver options from a coolsolve.conf file.
 * Only keys present in the file are applied; others keep their current values.
 * @param path Path to the config file (e.g. dir/coolsolve.conf)
 * @param options Options to override (modified in place)
 * @return true if the file was found and read, false otherwise
 */
bool loadSolverOptionsFromFile(const std::string& path, SolverOptions& options);

/**
 * @brief Categories for solver/evaluator errors.
 */
enum class ErrorCategory {
    None,
    Timeout,
    Converged,
    MaxIterations,
    LineSearchFailed,
    SingularJacobian,
    Diverged,
    CoolPropError,
    UndefinedVariable,
    UnsupportedFunction,
    EvaluationError,
    Other
};

/**
 * @brief Categorize an error message into a high-level category.
 */
ErrorCategory categorizeError(const std::string& errorMsg);

/**
 * @brief Convert ErrorCategory to string.
 */
std::string categoryToString(ErrorCategory category);

// ============================================================================
// Solver Attempt (Per-Solver Result in Pipeline)
// ============================================================================

/**
 * @brief Result of a single solver strategy attempt on one block.
 */
struct SolverAttempt {
    SolverStrategy strategy;
    SolverStatus status;
    int iterations = 0;
    double finalResidual = 0.0;
    double elapsedMs = 0.0;
};

// ============================================================================
// Solver Trace (Debug Information)
// ============================================================================

/**
 * @brief Records the iteration history for debugging.
 */
/// One attempt of *Try Harder* on a block that *Solve* did not solve (Solver::solveBlockTryHarder).
struct LadderStep {
    std::string label;                 ///< what was tried
    SolverStatus status;
    double milliseconds = 0.0;
    std::string note;                  ///< why it failed, or which value of its root is physically impossible
};

struct SolverTrace {
    struct Iteration {
        int iter;
        double residualNorm;
        double stepNorm;
        double lambda;  // Line search step size
        std::vector<double> x;
        std::vector<double> residuals;
        std::string detail;  // Optional per-iteration detail (e.g. inner solver info for tearing)
    };
    
    std::vector<Iteration> iterations;
    SolverStatus finalStatus;
    std::chrono::duration<double> totalTime;
    std::string solverType;  // "Newton", "TrustRegion", "Tearing", etc.

    // Variable names for enriched trace output (especially for tearing)
    std::vector<std::string> varNames;
    // Tear variable names (only populated for tearing solver)
    std::vector<std::string> tearVarNames;

    // Singular Jacobian diagnostics (only populated when finalStatus == SingularJacobian)
    std::vector<double> singularJacobianF;           // Residual vector F at failure
    std::vector<std::vector<double>> singularJacobianJ;  // Jacobian matrix J at failure

    // Per-solver attempt results recorded during sequential pipeline execution
    std::vector<SolverAttempt> solverAttempts;

    // Symbolic reduction info recorded by solveBlock when reduction was applied
    bool symbolicReductionApplied = false;
    int originalBlockSize = 0;
    int reducedBlockSize = 0;
    int symInversions = 0;
    int symExtractions = 0;
    int symSubstitutions = 0;
    /// Original equation texts (before reduction)
    std::vector<std::string> originalEquations;
    /// Descriptions of reduction steps applied
    std::vector<std::string> reductionStepDescriptions;
    /// Remaining equation texts (after reduction)
    std::vector<std::string> reducedEquations;

    // Re-decomposition info (when reduced block splits into sub-SCCs)
    bool redecompositionApplied = false;
    int numSubBlocks = 0;
    std::vector<int> subBlockSizes;   // size of each sub-block after re-decomposition

    /// The attempts of *Try Harder* up to the one that solved the block; empty for a block that *Solve* solves.
    std::vector<LadderStep> ladder;
    
    std::string toString() const;
};

// ============================================================================
// Non-Linear Solver Interface (Strategy Pattern)
// ============================================================================

/**
 * @brief Abstract base class for non-linear solvers.
 * 
 * Defines the interface for solving F(x) = 0 where F: R^n -> R^n.
 */
class PhysicalBounds;

class NonLinearSolver {
public:
    /**
     * @brief Problem definition for the solver.
     */
    struct Problem {
        /**
         * @brief Callback to evaluate F(x) and optionally J(x).
         * 
         * @param x Current state vector
         * @param F Output: Residual vector F(x)
         * @param J Output: Jacobian matrix (if not null)
         * @param computeJacobian If true, compute and store Jacobian in J
         */
        std::function<void(const Eigen::VectorXd& x, 
                          Eigen::VectorXd& F, 
                          Eigen::MatrixXd& J, 
                          bool computeJacobian)> evaluate;
        int size;  // Number of equations/variables
        /**
         * Scale S of the residuals (`EvaluationResult::scale`), as of the last evaluation that computed the
         * Jacobian: `evaluate` keeps it across residual-only evaluations. The convergence decisions of the
         * solvers weight F with it (`weightedResidualNorm`, solver_common.h). Empty (no Jacobian evaluated yet,
         * or a problem that does not give a scale): weight 1, the absolute tests.
         */
        Eigen::VectorXd residualScale;

        /// The point a strategy returned and its residuals, set by the strategy (setEnd): its caller reads them
        /// there instead of evaluating the block once more (`Solver::residualsAtEnd`).
        Eigen::VectorXd endX, endF;
        void setEnd(const Eigen::VectorXd& x, const Eigen::VectorXd& F) { endX = x; endF = F; }
    };

    virtual ~NonLinearSolver() = default;

    /**
     * @brief Solve the non-linear system.
     * 
     * @param problem Problem definition
     * @param x_guess Initial guess (modified in place to contain solution)
     * @param options Solver options
     * @param trace Optional trace for debugging (nullptr to disable)
     * @return SolverStatus indicating success or failure mode
     */
    virtual SolverStatus solve(Problem& problem, 
                               Eigen::VectorXd& x_guess, 
                               const SolverOptions& options = SolverOptions(),
                               SolverTrace* trace = nullptr,
                               std::string* detailedError = nullptr) = 0;
};

// ============================================================================
// Newton Solver (Damped Newton-Raphson with Line Search)
// ============================================================================

/**
 * @brief Damped Newton-Raphson solver with backtracking line search.
 * 
 * Algorithm:
 * 1. Compute F(x), J(x)
 * 2. Check convergence: ||F||_inf < tol
 * 3. Solve J * dx = -F for Newton step dx
 * 4. Line search: find lambda in (0, 1] such that ||F(x + lambda*dx)|| < ||F(x)||
 * 5. Update x <- x + lambda * dx
 * 6. Repeat until convergence or max iterations
 */
class NewtonSolver : public NonLinearSolver {
public:
    SolverStatus solve(Problem& problem, 
                       Eigen::VectorXd& x_guess, 
                       const SolverOptions& options = SolverOptions(),
                       SolverTrace* trace = nullptr,
                       std::string* detailedError = nullptr) override;
    
private:
    /**
     * @brief Compute automatic scaling factors for variables.
     *
     * Variables with different magnitudes (T~300, P~1e7, h~3e5) create
     * ill-conditioned Jacobians. Scaling improves convergence.
     *
     * @param x Initial guess vector
     * @return Vector of scaling factors (one per variable)
     */
    Eigen::VectorXd computeScalingFactors(const Eigen::VectorXd& x) const;
};

// ============================================================================
// Trust Region Dogleg Solver
// ============================================================================

/**
 * @brief Trust region solver using the dogleg method.
 *
 * More robust than line search for highly nonlinear problems.
 * Adapts step size based on model accuracy and switches between
 * Newton and gradient descent directions as needed.
 *
 * Algorithm:
 * 1. Compute Newton step dx_n by solving J*dx_n = -F
 * 2. Compute Cauchy (steepest descent) step dx_c
 * 3. If ||dx_n|| <= Delta, use Newton step
 * 4. If ||dx_c|| >= Delta, use scaled Cauchy step
 * 5. Otherwise, use dogleg path interpolation
 * 6. Adapt trust radius Delta based on actual vs predicted reduction
 */
class TrustRegionSolver : public NonLinearSolver {
public:
    SolverStatus solve(Problem& problem,
                       Eigen::VectorXd& x_guess,
                       const SolverOptions& options = SolverOptions(),
                       SolverTrace* trace = nullptr,
                       std::string* detailedError = nullptr) override;
    
private:
    /**
     * @brief Compute automatic scaling factors for variables.
     */
    Eigen::VectorXd computeScalingFactors(const Eigen::VectorXd& x) const;
    
    /**
     * @brief Compute the dogleg step within the trust region.
     *
     * @param dx_n Newton step
     * @param dx_c Cauchy step (steepest descent)
     * @param delta Trust region radius
     * @return The dogleg step
     */
    Eigen::VectorXd doglegStep(const Eigen::VectorXd& dx_n,
                               const Eigen::VectorXd& dx_c,
                               double delta);
    
    /**
     * @brief Evaluate the model at a proposed step.
     *
     * m(p) = 0.5 * ||F + J*p||^2
     *
     * @param F Current residual
     * @param J Current Jacobian
     * @param p Proposed step
     * @return Model value
     */
    double evaluateModel(const Eigen::VectorXd& F,
                         const Eigen::MatrixXd& J,
                         const Eigen::VectorXd& p);
};

// ============================================================================
// Levenberg-Marquardt Solver
// ============================================================================

/**
 * @brief Levenberg-Marquardt solver for nonlinear least-squares problems.
 *
 * Blends Gauss-Newton and gradient descent via an adaptive damping parameter λ.
 * Particularly effective when the initial guess is far from the solution,
 * because the damping prevents oversized steps that would cause divergence.
 *
 * Solves: min 0.5*||F(x)||^2  by iterating
 *   (J^T J + λ I) dx = -J^T F
 *
 * - When λ is large → gradient descent (safe, slow)
 * - When λ is small → Gauss-Newton (fast, quadratic convergence near solution)
 * - λ is adapted based on actual vs predicted reduction (gain ratio).
 */
class LevenbergMarquardtSolver : public NonLinearSolver {
public:
    SolverStatus solve(Problem& problem,
                       Eigen::VectorXd& x_guess,
                       const SolverOptions& options = SolverOptions(),
                       SolverTrace* trace = nullptr,
                       std::string* detailedError = nullptr) override;

private:
    Eigen::VectorXd computeScalingFactors(const Eigen::VectorXd& x) const;
};

// ============================================================================
// Multi-Dimensional Bisection Solver (small systems only)
// ============================================================================

/**
 * @brief Multi-dimensional bisection for small nonlinear systems (n ≤ 8).
 *
 * Maintains a simplex of vertices with diverse residual sign patterns and
 * iteratively bisects the longest edge.  Guaranteed to converge if a simplex
 * with the right sign structure is found.  Only used as a last resort for
 * small blocks that resist Newton-type methods.
 */
class BisectionNDSolver : public NonLinearSolver {
public:
    SolverStatus solve(Problem& problem,
                       Eigen::VectorXd& x_guess,
                       const SolverOptions& options = SolverOptions(),
                       SolverTrace* trace = nullptr,
                       std::string* detailedError = nullptr) override;
};

// ============================================================================
// Homotopy Continuation Solver
// ============================================================================

/**
 * @brief Homotopy continuation solver for global convergence.
 *
 * Constructs H(x,t) = t·F(x) + (1-t)·(x-x0) and tracks the solution
 * from t=0 (trivial) to t=1 (target) using an existing solver as corrector.
 * Adaptive step-size control: increase dt on success, decrease on failure.
 */
class HomotopySolver : public NonLinearSolver {
public:
    SolverStatus solve(Problem& problem,
                       Eigen::VectorXd& x_guess,
                       const SolverOptions& options = SolverOptions(),
                       SolverTrace* trace = nullptr,
                       std::string* detailedError = nullptr) override;
};

// ============================================================================
// KINSOL Solver (SUNDIALS-style inexact Newton / Picard / Anderson FP)
// ============================================================================

/**
 * @brief SUNDIALS-KINSOL-style nonlinear solver with three globalisation
 *        strategies, selectable via SolverOptions::kinsolGlobalStrategy.
 *
 * Faithful port of the three SUNDIALS KINSOL globalisation modes into the
 * CoolSolve solver framework (no external library; algorithm implemented
 * directly in src/solver_kinsol.cpp).  References:
 *  - Hindmarsh, Brown, Lee, Serban, Shumaker, Woodward (2005): *SUNDIALS*,
 *    ACM Trans. Math. Softw. 31(3).  KINSOL linesearch follows Dennis &
 *    Schnabel, *Numerical Methods for Unconstrained Optimization and Nonlinear
 *    Equations* (1983), Alg. A6.3.1mod — quadratic then cubic interpolation
 *    with the Armijo sufficient-decrease test.
 *  - Anderson (1965): *Iterative Procedures for Nonlinear Integral Equations*,
 *    J. ACM 12(4).  Anderson-accelerated fixed point follows Walker & Ni
 *    (2011), *Anderson Acceleration for Fixed-Point Iterations*, SIAM J. Numer.
 *    Anal. 49(4), with a least-squares solve via column-pivoted QR.
 *
 * Modes:
 *  - LineSearch: inexact Newton (exact direct linear solve) + Dennis-Schnabel
 *    line search.  Uses the Jacobian.
 *  - Picard:     fixed-point (Richardson) iteration x ← x − ωF(x).  Jacobian-free.
 *  - FixedPoint: Anderson-accelerated fixed point.  Jacobian-free.
 *
 * The problem is posed as F(x) = 0; the Picard/FixedPoint maps use the
 * equivalent fixed-point form G(x) = x − ωF(x).
 */
class KINSOLSolver : public NonLinearSolver {
public:
    SolverStatus solve(Problem& problem,
                       Eigen::VectorXd& x_guess,
                       const SolverOptions& options = SolverOptions(),
                       SolverTrace* trace = nullptr,
                       std::string* detailedError = nullptr) override;

private:
    Eigen::VectorXd computeScalingFactors(const Eigen::VectorXd& x) const;

    /** @brief Dennis-Schnabel line search on φ(λ)=½||F(x+λs)||² (LineSearch mode). */
    double lineSearch(Problem& problem,
                      const Eigen::VectorXd& y,
                      const Eigen::VectorXd& s,
                      const Eigen::VectorXd& scale,
                      double phi0,
                      double dphi0,
                      const SolverOptions& options,
                      Eigen::VectorXd& F_out);

    /** @brief Inexact-Newton + line-search mode (KIN_LINESEARCH). */
    SolverStatus solveLineSearch(Problem& problem, Eigen::VectorXd& y,
                                 const Eigen::VectorXd& scale,
                                 const SolverOptions& options,
                                 SolverTrace* trace,
                                 std::string* detailedError);

    /** @brief Picard (Richardson) fixed-point mode (KIN_PICARD). */
    SolverStatus solvePicard(Problem& problem, Eigen::VectorXd& y,
                             const Eigen::VectorXd& scale,
                             const SolverOptions& options,
                             SolverTrace* trace,
                             std::string* detailedError);

    /** @brief Anderson-accelerated fixed-point mode (KIN_FP). */
    SolverStatus solveFixedPoint(Problem& problem, Eigen::VectorXd& y,
                                 const Eigen::VectorXd& scale,
                                 const SolverOptions& options,
                                 SolverTrace* trace,
                                 std::string* detailedError);
};

/**
 * @brief Pseudo-transient continuation (Kelley & Keyes 1998, docs/solver_roadmap.md §9.4): the pseudo-time flow
 *        V dx/dt = -F(x) followed to its steady state by implicit Euler steps, (V/d + J) s = -F.
 *
 * A small pseudo-time step d gives short, safe steps (each equation relaxes its own variable); as the residual falls d
 * grows and the iteration becomes Newton's. A step that cannot be evaluated or that raises the residual much is retried
 * with a smaller d. Its stationary points are the roots of F, and V keeps the step defined where J is singular.
 * V holds the entries J_{i,m(i)} of the matching m of equations and variables with the largest product of scaled entries.
 * No user option: the parameters are those of src/solver_ptc.cpp.
 */
class PseudoTransientSolver : public NonLinearSolver {
public:
    SolverStatus solve(Problem& problem, Eigen::VectorXd& x_guess, const SolverOptions& options = SolverOptions(),
                       SolverTrace* trace = nullptr, std::string* detailedError = nullptr) override;
};

// ============================================================================
// Specialized 1D Root-Finding Solver
// ============================================================================

/**
 * @brief Multi-phase 1D root-finding solver for size-1 implicit blocks.
 *
 * Unlike the n-dimensional NonLinearSolver hierarchy, this solver works
 * directly on a scalar evaluation function (residual + derivative).
 * It uses a four-phase approach:
 *   - Phase 1: Trust-region Newton with bracket detection; a Newton step
 *              that increases |F| is rejected and retried with half the step
 *   - Phase 2: Multi-probe sign-change exploration (~900 probes)
 *   - Phase 3: Bisection + Newton hybrid within bracket; a bracket that
 *              collapses without a small residual encloses a jump of F, not a
 *              root, and is given up (the next bracket is tried)
 *   - Phase 4: Final Newton polish (same step rejection) with relaxed tolerance
 *
 * A simplified solver (solveSimple) is also provided for use in symbolic
 * reduction where the problem is already well-conditioned.
 */
class Newton1DSolver {
public:
    /// Value of a 1D evaluation: residual, derivative and the residual scale S of `EvaluationResult::scale`
    /// (1: the absolute tests). Converts from a (residual, derivative) pair.
    struct Eval1DResult {
        double f = 0.0;
        double j = 0.0;
        double scale = 1.0;
        Eval1DResult() = default;
        Eval1DResult(double f_, double j_, double scale_ = 1.0) : f(f_), j(j_), scale(scale_) {}
        Eval1DResult(const std::pair<double, double>& fj) : f(fj.first), j(fj.second) {}
    };

    /// 1D evaluation function: given x, returns (residual, df/dx, scale).
    using Eval1D = std::function<Eval1DResult(double)>;

    /**
     * @brief Full multi-phase solve with probing and bracket detection.
     *
     * @param eval            Evaluation function f(x) → (residual, df/dx)
     * @param x               [in/out] Initial guess → converged solution
     * @param externalVars    External variable values (used for probe generation)
     * @param options         Solver options (tolerance, maxIterations, etc.)
     * @param trace           Optional trace for iteration recording
     * @param outErrorMessage Optional detailed error message on failure (the collapse of a bracket onto a
     *                        jump of F, or a fatal evaluation error)
     * @return SolverStatus::Success if converged, MaxIterations or EvaluationError otherwise
     */
    static SolverStatus solve(
        Eval1D& eval,
        double& x,
        const std::map<std::string, double>& externalVars,
        const SolverOptions& options,
        SolverTrace* trace = nullptr,
        std::string* outErrorMessage = nullptr);

    /**
     * @brief The same solve for a block of one unknown \p ownVariable: the probes of Phase 2 are taken around
     *        the values of \p state other than \p ownVariable, in the order of the map of the other overload.
     *        They are read only when Phase 2 is reached; Newton alone copies nothing.
     */
    static SolverStatus solve(
        Eval1D& eval,
        double& x,
        const VariableValues& state,
        const std::string& ownVariable,
        const SolverOptions& options,
        SolverTrace* trace = nullptr,
        std::string* outErrorMessage = nullptr);

    /**
     * @brief Simplified Newton solver for well-conditioned 1D problems.
     *
     * Basic Newton iteration without probing or bracket detection.
     * Used inside symbolic reduction where the reduced block is already
     * close to the solution.
     *
     * @param eval    Evaluation function f(x) → (residual, df/dx)
     * @param x       [in/out] Initial guess → converged solution
     * @param options Solver options (tolerance, maxIterations)
     * @return SolverStatus::Success if converged
     */
    static SolverStatus solveSimple(
        Eval1D& eval,
        double& x,
        const SolverOptions& options);

private:
    /// The values Phase 2 probes around (name -> value), asked for when Phase 2 is reached.
    using ProbeValues = std::function<std::map<std::string, double>()>;
    static SolverStatus solveWithProbes(Eval1D& eval, double& x, const ProbeValues& probeValues,
                                        const SolverOptions& options, SolverTrace* trace,
                                        std::string* outErrorMessage);
};

// ============================================================================
// Solver Factory
// ============================================================================

/**
 * @brief Create a NonLinearSolver instance for the given strategy.
 *
 * @param strategy The solver algorithm to instantiate
 * @return A unique_ptr to the solver (never null)
 */
std::unique_ptr<NonLinearSolver> createSolver(SolverStrategy strategy);

/// The iteration limit of \p strategy on a block of \p blockSize unknowns: `maxIterations`, raised to a minimum for the
/// strategies that take many cheap or conservative steps (the one table of these budgets).
int strategyIterationLimit(SolverStrategy strategy, size_t blockSize, const SolverOptions& options);

// ============================================================================
// Main Solver (Orchestrator)
// ============================================================================

/**
 * @brief Result of solving the complete system.
 */
struct SolveResult {
    bool success = false;
    SolverStatus status = SolverStatus::InvalidInput;
    std::string errorMessage;
    
    // Solution values
    std::map<std::string, double, CaseInsensitiveLess> variables;
    std::map<std::string, std::string, CaseInsensitiveLess> stringVariables;

    /// True for a name of `variables` that is a string variable: its numeric entry is a placeholder 0, which the
    /// outputs (`.sol`, `.initials`, the variable table of the GUI) leave out (CS-BUG-SOL-STRING, GitHub #4).
    bool isStringVariable(const std::string& name) const { return stringVariables.count(name) > 0; }

    // Statistics
    int totalIterations = 0;
    int blocksEvaluated = 0;
    std::chrono::duration<double> totalTime{0};
    
    // Per-block results
    struct BlockResult {
        size_t id;
        bool success;
        SolverStatus status;
        int iterations;
        double maxResidual;
        std::string errorMessage;

        // Symbolic reduction info
        int originalSize = 0;             ///< Original block size (number of variables)
        int reducedSize = 0;              ///< Size after symbolic reduction (== originalSize if not applied)
        bool symbolicReductionApplied = false;
        int inversionsApplied = 0;
        int extractionsApplied = 0;
        int substitutionsApplied = 0;

        // Per-solver attempt results (only populated when tracing is enabled)
        std::vector<SolverAttempt> solverAttempts;

        /// The attempts of *Try Harder* on this block (SolverTrace::ladder), and the one that solved it (empty: none needed).
        std::vector<LadderStep> ladder;
        std::string rescuedBy;

        // Re-decomposition info
        bool redecompositionApplied = false;
        int numSubBlocks = 0;
        std::vector<int> subBlockSizes;

        // Diagnostics for this block (warnings, info)
        DiagnosticCollector diagnostics;
    };
    std::vector<BlockResult> blockResults;
    
    // Per-block traces (for debugging)
    std::vector<SolverTrace> blockTraces;
    
    // Detailed error from evaluation or solver
    std::string detailedError;

    // Aggregated diagnostics from all phases
    DiagnosticCollector diagnostics;
};

/**
 * @brief Main solver class that orchestrates the solution of the entire system.
 *
 * Iterates through blocks in topological order:
 * - For size-1 blocks: Attempts direct evaluation, falls back to Newton if implicit
 * - For larger blocks: Uses the configured solver pipeline (fallback chain or parallel)
 *
 * The solver pipeline is configured via SolverOptions::solverPipeline and
 * SolverOptions::pipelineMode.  In **sequential** mode the solvers are tried
 * one after another; in **parallel** mode they are launched concurrently and
 * the first one to converge wins.
 */
class Solver {
public:
    /**
     * @brief Construct a solver with the given system.
     *
     * @param ir The intermediate representation of the equation system
     * @param analysis The structural analysis result
     * @param config CoolProp configuration
     */
    Solver(const IR& ir,
           const StructuralAnalysisResult& analysis,
           const CoolPropConfig& config = CoolPropConfig());
    
    /**
     * @brief Solve the complete system.
     *
     * @param options Solver options
     * @param enableTracing If true, record iteration traces for each block
     * @return SolveResult containing solution and status
     */
    SolveResult solve(const SolverOptions& options = SolverOptions(),
                      bool enableTracing = false);

    /**
     * @brief Solve the blocks \p blocks (indices, in topological order) in the current state, block by block
     *        as solve() does, without building a SolveResult: the other blocks keep their values.
     *
     * For a caller that solves part of the system many times and reads the values it needs from the state
     * (getEvaluator().getAllVariables()): the time march of an INTEGRAL model, which solves at every evaluation
     * of its right-hand side only the blocks that depend on the time or on a state.
     *
     * @param errorMessage On failure, the message of SolveResult::errorMessage (the block, its status, the error)
     * @return Success, or the status of the first block that failed
     */
    SolverStatus solveBlocks(const std::vector<size_t>& blocks, const SolverOptions& options,
                             std::string* errorMessage = nullptr);
    
    /**
     * @brief Set initial guess for a variable.
     */
    void setGuess(const std::string& name, double value);
    
    /**
     * @brief Set a string variable value.
     */
    void setStringVariable(const std::string& name, const std::string& value);
    
    /**
     * @brief Get the system evaluator (for inspection).
     */
    const SystemEvaluator& getEvaluator() const { return evaluator_; }
    SystemEvaluator& getEvaluator() { return evaluator_; }

    /** @brief Provide lookup table access for INTERPOLATE / LOOKUP calls. */
    void setLookupTableStore(const LookupTableStore* store) {
        lookupTableStore_ = store;
        evaluator_.setLookupTableStore(store);
    }
    
private:
    SystemEvaluator evaluator_;
    const IR& ir_;
    const StructuralAnalysisResult& analysis_;
    const LookupTableStore* lookupTableStore_ = nullptr;
    /// Variables for which the warning W002 (value below the tolerance) has been given: once per variable.
    std::set<std::string, CaseInsensitiveLess> tinyValueWarned_;
    std::shared_ptr<const PhysicalBounds> bounds_;                  ///< of the model, built when *Try Harder* first needs it
    std::chrono::steady_clock::duration ladderTime_{0};             ///< spent by the ladder on the blocks of this solve

    /**
     * @brief Warning W002 for the unknowns of a block solved implicitly (not an explicit equation `x = expr`,
     *        whose value is exact) whose value is not 0 and is below `tolerance` in magnitude: the block
     *        converged to a residual relative to the scale of its equations' terms, and a value that small
     *        has only the digits that the terms allow. Once per variable.
     */
    void warnTinyValues(size_t blockIndex, double tolerance, DiagnosticCollector& out);

    /// The options in effect: \p options, with the Deep Search pipeline, tearing, symbolic reduction and equation
    /// scaling when `deepSearch` is set (the GUI's "Try Harder").
    static SolverOptions effectiveOptions(const SolverOptions& options);

    /**
     * @brief Solve block \p blockIdx of the system (solve() and solveBlocks()): the pipeline with its multi-start
     *        fallback, then at the solution the strings its CALLs set, its CALL WARNING, the check of its clamped
     *        inputs and the warning W002. The diagnostics of its evaluations go to \p blockDiag.
     */
    SolverStatus solveSystemBlock(size_t blockIdx, const SolverOptions& opts, SolverTrace* trace,
                                  DiagnosticCollector& blockDiag, std::string& blockError, std::string& multistartInfo);

    /// "Block i (size n, vars: ...) failed: <status> - <error>", the message of a failed solve.
    std::string blockFailureMessage(size_t blockIdx, SolverStatus status, const std::string& blockError) const;
    
    /**
     * @brief Solve a single block using the configured solver pipeline.
     *
     * Dispatches to solveBlockSequential() or solveBlockParallel() depending
     * on the pipeline mode.
     *
     * @param blockIndex Index of the block to solve
     * @param options Solver options (includes pipeline config)
     * @param trace Optional trace for debugging
     * @param outErrorMessage Optional output for detailed error message
     * @return Status of solving this block
     */
    SolverStatus solveBlock(size_t blockIndex,
                           const SolverOptions& options,
                           SolverTrace* trace,
                           std::string* outErrorMessage = nullptr);

    /**
     * @brief Solve a block, retrying from alternative starting points if the
     *        normal pipeline fails (roadmap §4.2 multi-start fallback).
     *
     * Only engages when `options.multiStartEnabled` is true and the block has
     * more than one unknown.  Candidates are derived from each variable's
     * inferred physical kind so that, e.g., all pressure variables are shifted
     * together to a plausible operating level.  Zero overhead when the first
     * attempt converges.
     *
     * @param multistastInfo Optional: filled with a human-readable description
     *        of which candidate rescued the block (empty if multi-start did
     *        not engage or also failed).
     */
    SolverStatus solveBlockWithMultiStart(size_t blockIndex,
                                         const SolverOptions& options,
                                         SolverTrace* trace,
                                         std::string* outErrorMessage,
                                         std::string* multistartInfo);

    /**
     * @brief *Try Harder* on a block (src/solver_ladder.cpp): solveBlock with the options of *Solve*, then, if it fails or
     *        gives a physically impossible value, the ladder of reformulations, methods and starts.
     *
     * The first attempt in the order of the ladder that succeeds gives the solution, whatever the number of threads
     * (`multiStartNumCores`). All the blocks of a solve share a budget of time.
     * @param rescue  the attempt that solved the block, for the user; empty when *Solve* did
     */
    SolverStatus solveBlockTryHarder(size_t blockIndex, const SolverOptions& options, SolverTrace* trace,
                                     std::string* outErrorMessage, std::string* rescue);

    /**
     * @brief Build alternative starting vectors for a block from the inferred
     *        physical kind of each variable.
     *
     * Returns up to `maxRestarts` candidate vectors (excluding the default
     * guess, which is already tried before multi-start), each paired with a
     * short human-readable label.  Deterministic and reproducible (no
     * randomness) so debug output is diffable.  Two complementary strategies
     * are used depending on whether the block contains thermo variables:
     *   - thermo blocks: candidates re-evaluate every property via CoolProp at
     *     a coherent reference (T, P) state (pressure regimes);
     *   - purely-algebraic blocks: candidates scale the default guess by a set
     *     of factors (the failure is a wrong magnitude, e.g. C ~ 0.05 vs 1.0).
     */
    std::vector<std::pair<Eigen::VectorXd, std::string>>
    generateMultiStartCandidates(size_t blockIndex, int maxRestarts) const;

    /**
     * @brief Run multi-start candidates concurrently, first-to-converge wins.
     *
     * Reuses the thread-safe `solveBlockSequential` core (which only reads
     * `evaluator_` once for warm-start and otherwise operates on thread-local
     * x/trace), mirroring the established `solveBlockParallel` safety model.
     * Candidates are run in waves of size `numCores` to respect the core limit.
     * Self-contained: on a win it writes the solution to the evaluator, updates
     * `trace` and `multistartInfo`; on overall failure it restores the lowest-
     * residual candidate and returns `firstAttemptStatus`.
     *
     * Only invoked when `multiStartNumCores > 1`; the default single-core path
     * stays inline in solveBlockWithMultiStart() so the original sequential
     * behaviour is bit-for-bit unchanged when parallelism is off.
     *
     * Note: parallel candidates run the solver pipeline on the (unreduced)
     * block via solveBlockSequential; tearing and symbolic reduction, when
     * enabled, are applied only in the initial single-threaded attempt and in
     * the sequential multi-start path.
     */
    SolverStatus solveBlockMultiStartParallel(
        size_t blockIndex,
        const std::vector<std::pair<Eigen::VectorXd, std::string>>& candidates,
        const Eigen::VectorXd& originalGuess,
        const SolverOptions& options,
        int numCores,
        SolverStatus firstAttemptStatus,
        const std::string& firstAttemptError,
        SolverTrace* trace,
        std::string* outErrorMessage,
        std::string* multistartInfo);

    /**
     * @brief Run a single NonLinearSolver strategy on a block.
     *
     * Handles the Partitioned strategy specially (it needs the structural
     * matching information).  All other strategies go through the
     * NonLinearSolver interface.
     *
     * @return SolverStatus from the chosen strategy.
     */
    SolverStatus runSolverStrategy(SolverStrategy strategy,
                                   size_t blockIndex,
                                   NonLinearSolver::Problem& problem,
                                   BlockEvaluator& blockEval,
                                   const std::vector<std::string>& varNames,
                                   const VariableValues& externalVars,
                                   const StringValues& externalStringVars,
                                   Eigen::VectorXd& x,
                                   const SolverOptions& options,
                                   SolverTrace* trace,
                                   std::string* outErrorMessage);

    /**
     * @brief Sequential fallback: try each solver in the pipeline in order.
     */
    SolverStatus solveBlockSequential(size_t blockIndex,
                                      NonLinearSolver::Problem& problem,
                                      BlockEvaluator& blockEval,
                                      const std::vector<std::string>& varNames,
                                      const VariableValues& externalVars,
                                      const StringValues& externalStringVars,
                                      Eigen::VectorXd& x,
                                      const SolverOptions& options,
                                      SolverTrace* trace,
                                      std::string* outErrorMessage,
                                      const Eigen::VectorXd* warmStartGuess = nullptr);

    /**
     * @brief Parallel execution: launch all pipeline solvers concurrently.
     *
     * Each solver runs in its own thread with a copy of the initial guess.
     * The first solver to converge sets the solution; the others are
     * (logically) abandoned.
     */
    SolverStatus solveBlockParallel(size_t blockIndex,
                                    NonLinearSolver::Problem& problem,
                                    BlockEvaluator& blockEval,
                                    const std::vector<std::string>& varNames,
                                    const VariableValues& externalVars,
                                    const StringValues& externalStringVars,
                                    Eigen::VectorXd& x,
                                    const SolverOptions& options,
                                    SolverTrace* trace,
                                    std::string* outErrorMessage);

    /**
     * @brief Partitioned block solve using per-equation variable updates.
     *
     * Uses the equation-to-output-variable mapping from structural matching
     * to apply diagonal Newton-like updates per variable. This is a robust
     * fallback for highly nonlinear or ill-conditioned blocks.
     */
    SolverStatus solveBlockPartitioned(size_t blockIndex,
                                       BlockEvaluator& blockEval,
                                       const std::vector<std::string>& varNames,
                                       const VariableValues& externalVars,
                                       const StringValues& externalStringVars,
                                       Eigen::VectorXd& x,
                                       const SolverOptions& options,
                                       SolverTrace* trace,
                                       std::string* outErrorMessage = nullptr);
    
    /**
     * @brief Try to solve an explicit block directly.
     *
     * For size-1 blocks where the equation can be rearranged to x = expr(other_vars): x is set to the
     * value of expr, exactly (not to x - residual, which loses the digits of expr below ulp(x)).
     *
     * @param notFinite  receives the message of a value that is infinite or undefined (nothing is stored, false is
     *                   returned): the model gives it, no iteration can change it
     * @return true if solved directly, false if Newton iteration needed
     */
    bool tryExplicitSolve(size_t blockIndex, std::string* notFinite = nullptr);
    /// "x is not a finite number (infinite): <equation> with <the values it reads>", for the explicit block \p blockIndex.
    std::string nonFiniteMessage(size_t blockIndex, double value) const;

    /// The residuals at \p x: those of the point the last strategy returned (Problem::endF) when it is \p x, else one
    /// evaluation; empty when the block cannot be evaluated there.
    static Eigen::VectorXd residualsAtEnd(NonLinearSolver::Problem& problem, const Eigen::VectorXd& x);

    /**
     * @brief The last word on a point \p x that a strategy reports as converged: an equation of tiny coefficients must be
     *        met relative to its own terms too (`relativeEquationError`, solver_common.h), however large the rest of the
     *        block is.
     *
     * When one is not, Newton goes on with every equation divided by its own weight (`x` is then the better point).
     * @return Success, LineSearchFailed when an equation has no solution there, or an interruption
     */
    static SolverStatus confirmConvergence(NonLinearSolver::Problem& problem, Eigen::VectorXd& x,
                                           const SolverOptions& options, std::string* outErrorMessage);

    /**
     * @brief Solve a block using structural tearing (feedback vertex set + acyclic solve + Newton on tears).
     *
     * When enableTearing is true and the block is large enough, this can be tried first.
     */
    SolverStatus solveBlockTearing(size_t blockIndex,
                                   BlockEvaluator& blockEval,
                                   const std::vector<std::string>& varNames,
                                   const VariableValues& externalVars,
                                   const StringValues& externalStringVars,
                                   Eigen::VectorXd& x,
                                   const SolverOptions& options,
                                   SolverTrace* trace,
                                   std::string* outErrorMessage = nullptr);

    /**
     * @brief Write a Markdown debug report showing original vs reduced equations
     *        for every block where symbolic reduction was applied.
     */
    static void writeDebugReductionReport(const std::string& path,
                                          const SolveResult& result);
};

// ============================================================================
// Utility Functions
// ============================================================================

/**
 * @brief Generate a summary report of the solve process.
 */
std::string generateSolveReport(const SolveResult& result);

}  // namespace coolsolve
