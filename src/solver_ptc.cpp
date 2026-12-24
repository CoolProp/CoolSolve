/**
 * @file solver_ptc.cpp
 * @brief Pseudo-transient continuation: the steady state of V dx/dt = -F(x) by implicit Euler steps of growing length.
 *
 * One iteration solves (V/d + J) s = -F and moves by s. The pseudo-time step d follows the residual (switched evolution
 * relaxation, Mulder & van Leer 1985): it grows as the residual falls, up to Newton's step, and shrinks when a step has to
 * be rejected. V is the matched diagonal of J: with the matching m of the largest product of scaled entries, the entry
 * J_{i,m(i)} of equation i, so that d has no unit and each equation relaxes its own variable in the direction that lowers
 * its residual. The cost of an iteration is that of Newton: one evaluation with the Jacobian, one factorization.
 *
 * Stationary points are the roots of F alone (Levenberg-Marquardt can settle where J'F = 0 with F != 0). A root whose
 * V^-1 J has an eigenvalue of negative real part repels the flow: the steps then stay short, and the iteration ends as
 * stalled.
 */
#include "coolsolve/solver.h"
#include "coolsolve/solver_common.h"
#include <cmath>
#include <iostream>
#include <sstream>

namespace coolsolve {

namespace {

constexpr double kFirstStep = 1.0;        ///< pseudo-time step at the start: half of Newton's step on a matched equation
constexpr double kSmallestStep = 1e-7;    ///< the flow is stuck below it
constexpr double kLargestStep = 1e12;     ///< Newton's step
constexpr double kMaxGrowth = 10.0;       ///< of d in one iteration
constexpr double kMinShrink = 0.2;        ///< of d in one accepted iteration
constexpr double kRejectGrowth = 3.0;     ///< a step that multiplies the residual by more is rejected
constexpr double kRejectFactor = 0.2;     ///< of d after a rejection
constexpr double kSmallDiagonal = 1e-3;   ///< least matched entry relative to the largest of its equation (both scaled)
constexpr int kPatience = 40;             ///< iterations without a residual 10 % lower than the best: stalled
constexpr Eigen::Index kLargestMatching = 400;   ///< the matching is O(n^3): larger blocks pair greedily

/**
 * The column matched to each row of \p A: the assignment of largest product of |A_ij| (Hungarian method on -log|A_ij|,
 * O(n^3)), so that the matched entries dominate as far as a permutation can make them.
 */
std::vector<Eigen::Index> matchRows(const Eigen::MatrixXd& A) {
    const Eigen::Index n = A.rows();
    constexpr double kNoEntry = 1e4;   // -log of an entry that is zero (exp(-1e4) does not exist)
    Eigen::MatrixXd cost(n, n);
    for (Eigen::Index j = 0; j < n; ++j)
        for (Eigen::Index i = 0; i < n; ++i) {
            const double a = std::abs(A(i, j));
            cost(i, j) = a > 0.0 && std::isfinite(a) ? -std::log(a) : kNoEntry;
        }
    std::vector<Eigen::Index> column(n, -1);
    if (n > kLargestMatching) {   // the largest entry of each row whose column is free
        std::vector<char> taken(n, 0);
        for (Eigen::Index i = 0; i < n; ++i) {
            Eigen::Index best = -1;
            for (Eigen::Index j = 0; j < n; ++j)
                if (!taken[j] && (best < 0 || cost(i, j) < cost(i, best))) best = j;
            taken[best] = 1;
            column[i] = best;
        }
        return column;
    }
    const double inf = std::numeric_limits<double>::infinity();
    std::vector<double> u(n + 1, 0.0), v(n + 1, 0.0);
    std::vector<Eigen::Index> rowOf(n + 1, 0), way(n + 1, 0);
    for (Eigen::Index i = 1; i <= n; ++i) {
        rowOf[0] = i;
        Eigen::Index j0 = 0;
        std::vector<double> minv(n + 1, inf);
        std::vector<char> used(n + 1, 0);
        do {
            used[j0] = 1;
            const Eigen::Index i0 = rowOf[j0];
            double delta = inf;
            Eigen::Index j1 = 0;
            for (Eigen::Index j = 1; j <= n; ++j) {
                if (used[j]) continue;
                const double c = cost(i0 - 1, j - 1) - u[i0] - v[j];
                if (c < minv[j]) { minv[j] = c; way[j] = j0; }
                if (minv[j] < delta) { delta = minv[j]; j1 = j; }
            }
            for (Eigen::Index j = 0; j <= n; ++j) {
                if (used[j]) { u[rowOf[j]] += delta; v[j] -= delta; }
                else minv[j] -= delta;
            }
            j0 = j1;
        } while (rowOf[j0] != 0);
        do {
            const Eigen::Index j1 = way[j0];
            rowOf[j0] = rowOf[j1];
            j0 = j1;
        } while (j0);
    }
    for (Eigen::Index j = 1; j <= n; ++j) column[rowOf[j] - 1] = j - 1;
    return column;
}

}  // namespace

SolverStatus PseudoTransientSolver::solve(Problem& problem, Eigen::VectorXd& x, const SolverOptions& options,
                                          SolverTrace* trace, std::string* detailedError) {
    const auto startTime = std::chrono::high_resolution_clock::now();
    if (trace) {
        if (trace->solverType.empty()) trace->solverType = "PseudoTransient";
        else if (trace->solverType.find("PseudoTransient") == std::string::npos) trace->solverType += " -> PseudoTransient";
    }
    const Eigen::Index n = problem.size;
    if (n <= 0 || x.size() != n) return SolverStatus::InvalidInput;

    const Eigen::VectorXd scale = options.enableScaling ? computeScalingFactors(x) : Eigen::VectorXd::Ones(n);
    Eigen::VectorXd y = x.cwiseQuotient(scale), F(n), S, yTrial(n), FTrial(n);
    Eigen::MatrixXd J(n, n), JTrial(n, n);   // with respect to y

    auto finish = [&](SolverStatus status, const std::string& message = std::string()) {
        x = y.cwiseProduct(scale);
        problem.setEnd(x, F);
        if (detailedError && !message.empty()) *detailedError = message;
        if (trace) {
            trace->finalStatus = status;
            trace->totalTime = std::chrono::high_resolution_clock::now() - startTime;
        }
        return status;
    };
    auto residuals = [&](const Eigen::VectorXd& yt, Eigen::VectorXd& Ft) {
        Eigen::MatrixXd none;
        problem.evaluate(yt.cwiseProduct(scale), Ft, none, false);
    };

    problem.evaluate(x, F, JTrial, true);
    S = problem.residualScale;
    if (!F.allFinite()) return finish(SolverStatus::EvaluationError, "Pseudo-transient: the residuals are not finite at the start");
    J = JTrial * scale.asDiagonal();

    // The residual that drives the steps: each equation relative to its terms and coefficients at the start
    Eigen::VectorXd weight(n);
    for (Eigen::Index i = 0; i < n; ++i) {
        weight[i] = std::max(J.row(i).lpNorm<Eigen::Infinity>(), S.size() == n && std::isfinite(S[i]) ? S[i] : 0.0);
        if (!(weight[i] > 0.0) || !std::isfinite(weight[i])) weight[i] = 1.0;
    }
    auto merit = [&](const Eigen::VectorXd& f) { return f.cwiseQuotient(weight).norm(); };
    const std::vector<Eigen::Index> column = matchRows(weight.cwiseInverse().asDiagonal() * J);

    double step = kFirstStep, norm = merit(F), best = norm;
    int sinceBest = 0;
    StallDetector stall;
    for (int iter = 0; iter < options.maxIterations; ++iter) {
        if (const auto stop = options.interruption()) return finish(*stop, interruptionMessage("Pseudo-transient", *stop));
        const double rho = weightedResidualNorm(F, S);
        if (trace) {
            SolverTrace::Iteration ti;
            ti.iter = iter;
            ti.residualNorm = F.lpNorm<Eigen::Infinity>();
            ti.stepNorm = 0.0;
            ti.lambda = step;
            const Eigen::VectorXd xu = y.cwiseProduct(scale);
            ti.x.assign(xu.data(), xu.data() + n);
            ti.residuals.assign(F.data(), F.data() + n);
            trace->iterations.push_back(std::move(ti));
        }
        if (options.verbose)
            std::cout << "PseudoTransient iter " << iter << ": ||F||_inf = " << F.lpNorm<Eigen::Infinity>() << ", step = " << step << std::endl;
        if (rho < options.tolerance) return finish(SolverStatus::Success);
        if (stall.worthChecking(rho) && isAtNoiseFloor(residuals, y, F, J, S, options.tolerance)) return finish(SolverStatus::Success);

        bool accepted = false;
        while (!accepted) {
            if (step < kSmallestStep)
                return finish(SolverStatus::LineSearchFailed, "Pseudo-transient: no step lowers the residuals at iteration " + std::to_string(iter));
            Eigen::MatrixXd M = J;
            for (Eigen::Index i = 0; i < n; ++i) {
                double d = J(i, column[i]);
                const double least = kSmallDiagonal * J.row(i).lpNorm<Eigen::Infinity>();
                if (!(std::abs(d) >= least)) d = std::copysign(least, d);
                M(i, column[i]) += d / step;
            }
            const Eigen::VectorXd dy = solveEquilibrated(M, -F);
            if (dy.allFinite()) {
                yTrial = y + dy;
                if (yTrial == y)
                    return isAtNoiseFloor(residuals, y, F, J, S, options.tolerance)
                        ? finish(SolverStatus::Success)
                        : finish(SolverStatus::LineSearchFailed, "Pseudo-transient: the step no longer changes the variables");
                try {
                    problem.evaluate(yTrial.cwiseProduct(scale), FTrial, JTrial, true);
                    accepted = FTrial.allFinite() && JTrial.allFinite() && merit(FTrial) <= kRejectGrowth * norm;
                } catch (const std::exception&) {
                    rethrowIfFatalEvaluationError();
                }
                if (!accepted) problem.residualScale = S;   // the scale stays that of the iterate
                else if (trace && !trace->iterations.empty()) trace->iterations.back().stepNorm = dy.lpNorm<Eigen::Infinity>();
            }
            if (!accepted) {
                step *= kRejectFactor;
                if (options.interruption()) break;   // the top of the loop returns the reason
            }
        }
        if (!accepted) continue;

        y.swap(yTrial);
        F.swap(FTrial);
        J = JTrial * scale.asDiagonal();
        S = problem.residualScale;
        const double newNorm = merit(F);
        step = std::min(kLargestStep, step * std::clamp(newNorm > 0.0 ? 1.5 * norm / newNorm : kMaxGrowth, kMinShrink, kMaxGrowth));
        norm = newNorm;
        if (norm < 0.9 * best) {
            best = norm;
            sinceBest = 0;
        } else if (++sinceBest >= kPatience) {
            return finish(SolverStatus::LineSearchFailed, "Pseudo-transient: stalled, the residuals no longer fall");
        }
    }
    if (weightedResidualNorm(F, S) < options.tolerance) return finish(SolverStatus::Success);
    std::ostringstream ss;
    ss << "Pseudo-transient: max iterations (" << options.maxIterations << ") reached, last ||F|| = " << F.lpNorm<Eigen::Infinity>();
    return finish(SolverStatus::MaxIterations, ss.str());
}

}  // namespace coolsolve
