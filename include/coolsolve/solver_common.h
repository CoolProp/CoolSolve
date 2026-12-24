#pragma once
/**
 * @file solver_common.h
 * @brief Shared utilities for all non-linear solvers.
 *
 * Contains helper functions used by Newton, TrustRegion, LM, and other
 * solvers to avoid code duplication across implementations.
 */

#include "evaluator.h"
#include <Eigen/Dense>
#include <vector>
#include <algorithm>
#include <cmath>
#include <limits>
#include <string_view>

namespace coolsolve {

// ============================================================================
// Weighted residual (convergence tests)
// ============================================================================

/// Smallest relative weight of a residual: an equation of terms below it is met at |F| < tolerance * this
/// (1E-21 at the default tolerance): terms of 1E-23 are rounding noise of the iteration, not values to resolve.
constexpr double kMinResidualWeight = 1e-12;

/// Rounding level of an equation, in ulp of the scale S of its terms: the residual of a sum of tens of terms,
/// each from a CoolProp call or an AD product with a few ulp of error, cannot be resolved below it.
constexpr double kRoundingUlps = 64.0;

/// Relative weight w of an equation of finite scale S in a block of largest finite scale \p blockScale (`weightedResidual`).
inline double relativeResidualWeight(double scale, double blockScale) {
    return blockScale < 1.0 ? std::max(scale, kMinResidualWeight) : 1.0;
}

/// Rounding level 64 eps S of an equation of finite scale S (`kRoundingUlps`).
inline double residualRoundingLevel(double scale) {
    return kRoundingUlps * std::numeric_limits<double>::epsilon() * scale;
}

/**
 * @brief Weighted residual rho of an equation of residual \p f and scale S = \p scale (`EvaluationResult::scale`)
 *        in a block whose largest finite scale is \p blockScale (`blockResidualScale`; S itself for one equation).
 *
 * A convergence test `rho < thr` (thr = `tolerance`) is exactly |F| < max(thr * w, 64 eps S), with
 *   - w = max(S, 1E-12) in a block in which every equation has terms below 1 (blockScale < 1): the test is relative
 *     to the terms (an equation of terms 1E-20 is met at 1E-21, not at 1E-9, which any value below 1E-9 satisfies);
 *   - w = 1 otherwise, the absolute test for every equation of the block (an equation of tiny terms beside
 *     enthalpies of 1E6 is rounding noise of the block: examples `condenser_3zones`, library `CSL-0127`);
 *   - 64 eps S, the rounding level (`kRoundingUlps`), the same for every threshold: a residual within it gives
 *     rho = 0. It exceeds tolerance * w only for S > 7E4 (default tolerance).
 * A non-finite S (an infinite derivative, `sqrt` at 0) gives the absolute test rho = |F|; a NaN \p f gives NaN.
 */
inline double weightedResidual(double f, double scale, double blockScale) {
    const double r = std::abs(f);
    if (!std::isfinite(scale)) return r;
    if (r <= residualRoundingLevel(scale)) return 0.0;   // false for a NaN f
    return r / relativeResidualWeight(scale, blockScale);
}

/// The largest finite entry of \p scale (0 when there is none): the `blockScale` of `weightedResidual`.
template <class Scale>   // Eigen::VectorXd or std::vector<double>
double blockResidualScale(const Scale& scale) {
    double blockScale = 0.0;
    for (Eigen::Index i = 0; i < static_cast<Eigen::Index>(scale.size()); ++i)
        if (std::isfinite(scale[i])) blockScale = std::max(blockScale, static_cast<double>(scale[i]));
    return blockScale;
}

/**
 * @brief ||rho||_inf with rho_i the weighted residual of equation i (`weightedResidual`); NaN if a residual is NaN.
 *
 * An empty or mismatching \p scale (a problem that gives none: no Jacobian has been evaluated yet, or a
 * hand-built problem) means the plain ||F||_inf.
 */
template <class Scale>   // Eigen::VectorXd or std::vector<double>
double weightedResidualNorm(const Eigen::VectorXd& F, const Scale& scale) {
    const bool weighted = static_cast<Eigen::Index>(scale.size()) == F.size();
    const double blockScale = weighted ? blockResidualScale(scale) : 0.0;
    double norm = 0.0;
    for (Eigen::Index i = 0; i < F.size(); ++i) {
        const double rho = weighted ? weightedResidual(F[i], scale[i], blockScale) : std::abs(F[i]);
        if (!(rho <= norm)) {
            if (std::isnan(rho)) return rho;
            norm = rho;
        }
    }
    return norm;
}

/// Residual at which an equation of finite scale S is met: max(tolerance * w, 64 eps S) (`weightedResidual`).
inline double allowedResidual(double scale, double blockScale, double tolerance) {
    if (!std::isfinite(scale)) return tolerance;
    return std::max(tolerance * relativeResidualWeight(scale, blockScale), residualRoundingLevel(scale));
}

/**
 * @brief Compute automatic variable-scaling factors.
 *
 * Variables with widely different magnitudes (T~300, P~1e7, h~3e5) produce
 * ill-conditioned Jacobians.  Scaling each variable by its order of magnitude
 * improves convergence.
 *
 * @param x  Current iterate (unscaled)
 * @return   Vector of scaling factors (s_i ≈ 10^floor(log10|x_i|), clamped to [1e-6, 1e6]).
 */
inline Eigen::VectorXd computeScalingFactors(const Eigen::VectorXd& x) {
    const int n = x.size();
    Eigen::VectorXd scale(n);
    for (int i = 0; i < n; ++i) {
        double xi = std::abs(x(i));
        if (xi < 1.0) {
            scale(i) = 1.0;
        } else {
            double log10x = std::floor(std::log10(xi));
            scale(i) = std::pow(10.0, log10x);
            scale(i) = std::max(1e-6, std::min(scale(i), 1e6));
        }
    }
    return scale;
}

// ============================================================================
// Equation scaling: the equilibrated Newton step (`SolverOptions::enableEquationScaling`)
// ============================================================================

/// The power of two nearest below 1/m for a magnitude m > 0 (1 for 0 or a non-finite m): scaling by it is exact.
inline double inversePowerOfTwo(double m) {
    if (!(m > 0.0) || !std::isfinite(m)) return 1.0;
    int exponent = 0;
    std::frexp(m, &exponent);   // m = f 2^exponent, f in [0.5, 1)
    return std::ldexp(1.0, -exponent);
}

/**
 * @brief The solution of J dx = rhs by a sparse LU factorisation of the equilibrated matrix, for a large block: its equations
 *        have a few variables each, and the dense QR of 3599 unknowns takes 10 s where this takes some 20 ms.
 * @return false, \p x unchanged, for a small or a dense matrix, and when the matrix is singular or nearly so or the solution
 *         inaccurate: the caller then takes the pivoted QR (src/solver_linear.cpp)
 */
bool solveSparse(const Eigen::MatrixXd& J, const Eigen::VectorXd& rhs, Eigen::VectorXd& x);

/// The variables that the equations of a block do not determine at a point, and the equations that depend on each other there.
struct RankLoss {
    std::vector<Eigen::Index> variables, equations;   ///< both empty: the Jacobian has full rank
};

/**
 * @brief Whether the Jacobian \p J of a block has full rank at its solution \p x, for changes of the variables relative to their
 *        values. A missing equation, or one that repeats others, leaves a family of solutions, of which a solver finds one.
 *        A dense block of more than 1000 unknowns is not examined.
 */
RankLoss findRankLoss(const Eigen::MatrixXd& J, const Eigen::VectorXd& x);

/**
 * @brief The solution of J dx = rhs by a column-pivoting QR factorisation of the equilibrated matrix R J C.
 *
 * R and C are diagonal: each row of J is scaled so that its largest entry is in [0.5, 1), then each column of the
 * result likewise, by powers of two (exact: the scaling adds no rounding; the row/column equilibration of LAPACK's
 * xGEEQU). A large sparse block takes solveSparse instead, unless \p rank is asked for. A block whose equations have terms of very different sizes (an energy balance of 1E9 J/kmol beside the
 * equations of mole fractions, register CS-BUG-BLOCK-SCALE-SPREAD) has a Jacobian whose condition number is ~1E19 as it stands
 * and ~1E5 equilibrated: the QR, which treats the pivots below eps times its largest one as zero, then keeps every
 * direction of the small equations.
 * @param rank  when given, the rank the QR found for the equilibrated matrix
 */
inline Eigen::VectorXd solveEquilibrated(const Eigen::MatrixXd& J, const Eigen::VectorXd& rhs, Eigen::Index* rank = nullptr) {
    if (Eigen::VectorXd x; !rank && solveSparse(J, rhs, x)) return x;
    const Eigen::Index rows = J.rows(), cols = J.cols();
    Eigen::VectorXd r(rows), c(cols);
    for (Eigen::Index i = 0; i < rows; ++i) r(i) = inversePowerOfTwo(J.row(i).cwiseAbs().maxCoeff());
    Eigen::MatrixXd A = r.asDiagonal() * J;
    for (Eigen::Index j = 0; j < cols; ++j) c(j) = inversePowerOfTwo(A.col(j).cwiseAbs().maxCoeff());
    A = A * c.asDiagonal();
    Eigen::ColPivHouseholderQR<Eigen::MatrixXd> qr(A);
    if (rank) *rank = qr.rank();
    return c.cwiseProduct(qr.solve(r.cwiseProduct(rhs)));
}

/**
 * @brief The Newton step of Newton, TrustRegion and KINSOL: the solution of J dx = rhs.
 *
 * \p equationScaling false (the default of `SolverOptions::enableEquationScaling`): the column-pivoting QR of J,
 * exactly as the solvers always took it (solveSparse for a large sparse block). True: the QR of the equilibrated system (solveEquilibrated), at every step,
 * with no trigger and no comparison of two steps.
 * @param rank  when given, the rank the QR found for the matrix it factorised (KINSOL's singularity test)
 */
inline Eigen::VectorXd solveNewtonStep(const Eigen::MatrixXd& J, const Eigen::VectorXd& rhs, bool equationScaling,
                                       Eigen::Index* rank = nullptr) {
    if (equationScaling) return solveEquilibrated(J, rhs, rank);
    if (Eigen::VectorXd x; !rank && solveSparse(J, rhs, x)) return x;
    Eigen::ColPivHouseholderQR<Eigen::MatrixXd> qr(J);
    if (rank) *rank = qr.rank();
    return qr.solve(rhs);
}

// ============================================================================
// Non-Monotone Merit History
// ============================================================================

/**
 * @brief Tracks recent merit function values for non-monotone line search.
 *
 * Standard (monotone) line search requires φ(x_{k+1}) < φ(x_k) at every step.
 * This can trap solvers in narrow curved valleys or near saddle points.
 *
 * Non-monotone line search (Grippo, Lampariello, Lucidi 1986) relaxes this
 * to: φ(x_{k+1}) < max(φ(x_{k-M+1}), ..., φ(x_k)) + sufficient decrease.
 * The solver can temporarily accept larger merit values to escape local traps,
 * while still guaranteeing global convergence.
 *
 * **Bounded reference** (`boundedRef`): the raw max can be arbitrarily larger
 * than the current merit when a single early bad iterate inflates the window.
 * This makes the Armijo condition trivially satisfied, allowing steps that
 * destroy recent progress.  `boundedRef(phi, R)` caps the reference at
 * `R × phi`, preventing the reference from exceeding `R` times the current
 * merit.  Default ratio R = 10.
 *
 * Usage in solver iteration loop:
 *   NonMonotoneHistory history(options.lsNonMonotoneMemory);
 *   // each iteration:
 *   double phi = 0.5 * F.squaredNorm();
 *   history.push(phi);
 *   double refPhi = history.boundedRef(phi);  // bounded non-monotone reference
 *
 * When memory == 1, this degenerates to monotone line search (maxValue = current phi).
 */
struct NonMonotoneHistory {
    explicit NonMonotoneHistory(int memory) : memory_(std::max(memory, 1)) {}

    /// Record a new merit function value.
    void push(double phi) {
        values_.push_back(phi);
        if (static_cast<int>(values_.size()) > memory_)
            values_.erase(values_.begin());
    }

    /// Maximum of the stored merit values (the non-monotone reference).
    double maxValue() const {
        if (values_.empty()) return 0.0;
        return *std::max_element(values_.begin(), values_.end());
    }

    /**
     * @brief Bounded non-monotone reference value.
     *
     * Returns min(max(history), currentPhi * maxRatio).  This prevents
     * the reference from being arbitrarily larger than the current merit,
     * which can cause the Armijo condition to admit steps that destroy
     * recent progress (observed when a single early bad iterate inflates
     * the history window far above the current merit).
     *
     * @param currentPhi  Current merit value φ(x_k)
     * @param maxRatio    Maximum allowed ratio refPhi / currentPhi (e.g. 10)
     * @return Bounded reference value for the non-monotone Armijo condition
     */
    double boundedRef(double currentPhi, double maxRatio = 10.0) const {
        double mv = maxValue();
        double cap = currentPhi * maxRatio;
        return std::min(mv, cap);
    }

    bool empty() const { return values_.empty(); }
    int size() const { return static_cast<int>(values_.size()); }

private:
    int memory_;
    std::vector<double> values_;
};

/**
 * @brief Acceptance test of a backtracking line-search step.
 *
 * Non-monotone Armijo condition (Grippo et al. 1986)
 *   φ(x + λd) ≤ refPhi + α λ ∇φ·d,  with ∇φ·d = -2 φ₀ for a Newton step,
 * plus two relaxations near a minimum, where φ only changes by rounding
 * noise and the strict test would reject every step.  Used by the Newton
 * line search and by the tearing outer iteration.
 *
 * @param phiNew  Merit at the trial point (non-finite → rejected)
 * @param phi0    Merit at the start of the step
 * @param refPhi  Non-monotone reference (`NonMonotoneHistory::boundedRef`)
 * @param lambda  Step length of the trial point
 * @param alpha   Armijo parameter (`SolverOptions::lsAlpha`)
 */
inline bool lineSearchAccepts(double phiNew, double phi0, double refPhi,
                              double lambda, double alpha) {
    if (!std::isfinite(phiNew)) return false;
    if (phiNew <= refPhi - alpha * lambda * 2.0 * phi0) return true;
    // Near-minimum relaxation
    if (phi0 < 0.05 && phiNew < phi0 * 2.0) return true;
    if (lambda < 0.01 && phi0 < 0.1 && phiNew <= phi0 * 1.5) return true;
    return false;
}

/**
 * @brief Record one iteration in a SolverTrace.
 *
 * Centralises the boilerplate that every solver repeats to push an
 * iteration record.
 */
struct SolverTrace;  // forward — full definition in solver.h

// ============================================================================
// Fatal error detection
// ============================================================================

/**
 * @brief Check if an exception message indicates a fatal evaluation error
 *        that no solver strategy can recover from.
 *
 * Fatal errors include unsupported functions or unknown fluids, where
 * iterating with different values won't help, and a `CALL ERROR` of the model
 * (EES halts the calculation as soon as any iterate reaches it; the message is
 * "CALL ERROR: <text>", see ExpressionEvaluator::evaluateProcedureCall).
 * A CoolProp failure is not fatal: it is recoverable (a penalty value).
 * The end of an evaluation that an EvaluationGuard interrupts leaves the solvers in the same way: see fatalErrorStatus.
 */
inline bool isFatalEvaluationError(std::string_view what) {
    return what.find("Unknown or unsupported function") != std::string_view::npos
        || what.find("Unknown fluid") != std::string_view::npos
        || what.find("CALL ERROR: ") != std::string_view::npos
        || what.find(kEvaluationInterrupted) != std::string_view::npos;
}

/**
 * @brief Rethrow the exception being handled if it is a fatal evaluation error.
 *
 * Call it first in every `catch` block that would otherwise treat an evaluation
 * failure as a recoverable point (backtrack, shrink the step, try another
 * start): a fatal error then leaves the solver as an exception, which
 * `Solver::runSolverStrategy` turns into `SolverStatus::EvaluationError` with
 * the message. Does nothing for any other exception.
 */
inline void rethrowIfFatalEvaluationError() {
    try {
        throw;
    } catch (const std::exception& e) {
        if (isFatalEvaluationError(e.what())) throw;
    } catch (...) {
    }
}

// ============================================================================
// Rounding noise: the only reason to accept a point that misses the tolerance
// ============================================================================

/**
 * @brief The smallest residual of each equation that can be told from noise at the point \p v, the sum of
 *  - the resolution of the variables: the change of F when any of them moves by one ulp, sum_j |J_ij| ulp(v_j); and
 *  - the jitter of the evaluation of F (a sum that cancels, a property call that iterates to its own tolerance): the
 *    largest deviation of F from its linearisation over a few tiny moves of the variables. The moves go from a few ulp to
 *    1E-11 of the variable: an inner iteration takes the same path, with the same error, from points that differ by an
 *    ulp, and at 1E-11 the curvature of F is still far below its noise.
 * It costs kNoiseSamples residual evaluations: call it on a stall only.
 * @param evaluate  `evaluate(v, F)`: the residuals at v; an exception (other than a fatal one) skips the sample
 * @param F, J      residuals and Jacobian at \p v, in the same coordinates
 */
template <class Evaluate>
Eigen::VectorXd residualNoiseFloor(const Evaluate& evaluate, const Eigen::VectorXd& v, const Eigen::VectorXd& F,
                                   const Eigen::MatrixXd& J) {
    constexpr int kNoiseSamples = 6;
    constexpr double eps = std::numeric_limits<double>::epsilon();
    static constexpr double pattern[kNoiseSamples][5] = {{1, -1, 2, -2, 3},  {-1, 2, -3, 1, -2}, {2, 3, 1, -1, -3},
                                                         {-3, 1, -2, 2, 1}, {1, 2, 3, -1, 1},    {-2, -1, 1, 3, 2}};
    static constexpr double moves[kNoiseSamples] = {eps, 1e-13, 1e-12, 1e-12, 4e-12, 4e-12};   // relative, times the pattern
    const Eigen::VectorXd ulp = v.cwiseAbs() * eps;
    Eigen::VectorXd floor = J.cwiseAbs() * ulp;
    Eigen::VectorXd jitter = Eigen::VectorXd::Zero(F.size());
    Eigen::VectorXd moved(v.size()), Fm(F.size());
    for (int k = 0; k < kNoiseSamples; ++k) {
        for (Eigen::Index j = 0; j < v.size(); ++j) moved[j] = v[j] * (1.0 + pattern[k][j % 5] * moves[k]);
        try {
            evaluate(moved, Fm);
        } catch (...) {
            rethrowIfFatalEvaluationError();
            continue;
        }
        const Eigen::VectorXd linear = F + J * (moved - v);
        for (Eigen::Index i = 0; i < F.size(); ++i) {
            const double d = std::abs(Fm[i] - linear[i]);
            if (d > jitter[i]) jitter[i] = d;   // false for a NaN
        }
    }
    return floor + jitter;
}

/// Noise an equation can claim at most, relative to the scale S of its terms: a larger deviation over so small a move is
/// a jump of F (a pole, the penalty value of a failed property call), which is no root.
constexpr double kMaxRelativeNoise = 1e-6;

/**
 * @brief True when no representable point does better than \p v: every equation is within what the convergence test
 *        allows plus two units of its noise floor (`residualNoiseFloor`, at most `kMaxRelativeNoise` of its terms). A
 *        stalled iteration is a solution then, and only then: any other stall is a failure, however small its residual looks (`1 + 0.001*(x-1)^2 = 0.9995` has no
 *        root and stalls at 5E-4).
 * @param scale  the residual scale S at the point (empty: the absolute test)
 */
template <class Evaluate>
bool isAtNoiseFloor(const Evaluate& evaluate, const Eigen::VectorXd& v, const Eigen::VectorXd& F, const Eigen::MatrixXd& J,
                    const Eigen::VectorXd& scale, double tolerance) {
    if (!F.allFinite() || !J.allFinite()) return false;
    const bool weighted = scale.size() == F.size();
    const double blockScale = weighted ? blockResidualScale(scale) : 0.0;
    const Eigen::VectorXd floor = residualNoiseFloor(evaluate, v, F, J);
    for (Eigen::Index i = 0; i < F.size(); ++i) {
        const double allowed = weighted ? allowedResidual(scale[i], blockScale, tolerance) : tolerance;
        const double terms = weighted && std::isfinite(scale[i]) ? scale[i] : 1.0;
        if (!(std::abs(F[i]) <= allowed + 2.0 * std::min(floor[i], kMaxRelativeNoise * terms))) return false;
    }
    return true;
}

/**
 * @brief Tells an iteration when to look whether it has reached the rounding noise (`isAtNoiseFloor`): its weighted
 *        residual is small and has not halved over 2, 4, 8, ... successive iterations. The test costs a few evaluations,
 *        and an iteration that converges never asks for it.
 */
struct StallDetector {
    /// Weighted residual above which a slow iteration is not taken for one that reached the noise.
    static constexpr double kSmallResidual = 1e-3;
    double best = std::numeric_limits<double>::infinity();
    int stalled = 0;

    bool worthChecking(double rho) {
        stalled = rho < 0.5 * best ? 0 : stalled + 1;
        best = std::min(best, rho);
        return rho < kSmallResidual && stalled >= 2 && (stalled & (stalled - 1)) == 0;
    }
};

/**
 * @brief Largest error of an equation relative to its weight, max_i |F_i| / weight_i (0 for a residual within the rounding
 *        level of its terms S_i; 0 without a scale).
 *
 * The convergence test is absolute for every equation of a block that holds terms of order 1 or more (`weightedResidual`).
 * An equation of tiny terms can then pass while it is not met at all:
 * `1e-12*(y+x^2-1) = 0` with `y = x` passes at x = y = 1, where it is off by a third of its terms
 * (`Solver::confirmConvergence`).
 * @param weight  S itself (a quick test: an equation it accepts is met), or `equationWeights`
 */
inline double relativeEquationError(const Eigen::VectorXd& F, const Eigen::VectorXd& scale, const Eigen::VectorXd& weight) {
    if (scale.size() != F.size()) return 0.0;
    double worst = 0.0;
    for (Eigen::Index i = 0; i < F.size(); ++i) {
        const double r = std::abs(F[i]);
        if (!std::isfinite(scale[i]) || r <= residualRoundingLevel(scale[i])) continue;
        worst = std::max(worst, r / std::max(weight[i], kMinResidualWeight));
    }
    return worst;
}

/// The magnitude that makes an equation one of tiny terms or not: the larger of its terms S_i and of its coefficients
/// |J_ij| (its terms for unknowns of order 1). The terms alone are no measure where they vanish at the solution: in
/// `DT = 0` nothing but DT itself is left, and no residual is small beside it.
inline Eigen::VectorXd equationWeights(const Eigen::VectorXd& scale, const Eigen::MatrixXd& J) {
    return scale.cwiseMax(J.rowwise().lpNorm<Eigen::Infinity>()).cwiseMax(kMinResidualWeight);
}

/// Error relative to its weight that an equation may keep where the convergence test of its block passes.
constexpr double kMetEquation = 1e-6;
/// Error relative to its weight from which an equation is not met: the tolerance of the final verification (`checkSolution`).
constexpr double kUnmetEquation = 1e-3;

/**
 * @brief Give \p problem (a `NonLinearSolver::Problem`) its residual scale when it has none yet, by one
 *        evaluation with the Jacobian at \p x, for a solver that otherwise evaluates residuals only (KINSOL
 *        Picard and fixed point, BisectionND): its tests are then weighted as those of the other solvers.
 *        A failed evaluation leaves the scale empty (the absolute tests); a fatal evaluation error is rethrown.
 */
template <class Problem>
void ensureResidualScale(Problem& problem, const Eigen::VectorXd& x) {
    if (problem.residualScale.size() != 0) return;
    Eigen::VectorXd F(x.size());              // sized, as the solvers' own evaluations are
    Eigen::MatrixXd J(x.size(), x.size());
    try {
        problem.evaluate(x, F, J, true);
    } catch (...) {
        rethrowIfFatalEvaluationError();
    }
}

}  // namespace coolsolve
