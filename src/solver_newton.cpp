/**
 * @file solver_newton.cpp
 * @brief Newton solver with non-monotone backtracking line search and optional
 *        Broyden quasi-Newton Jacobian reuse.
 *
 * Uses the Grippo-Lampariello-Lucidi (1986) non-monotone line search:
 * instead of requiring strict decrease at every step (standard Armijo),
 * the merit function is compared against the maximum over the last M
 * iterations.  This helps escape narrow curved valleys and saddle points
 * that trap monotone methods.  When M=1, behaviour is identical to the
 * classic monotone Armijo line search.
 *
 * When broydenRecomputeInterval > 0, the full Jacobian is computed only
 * every K iterations; intermediate iterations use a Broyden Type-I rank-1
 * update (Broyden 1965), saving O(n) CoolProp evaluations per iteration.
 * If a Broyden step fails the line search, the full Jacobian is
 * automatically recomputed and the step retried.
 *
 * Success means that every equation is met to the tolerance, or that the
 * iteration stalled where no representable point does better
 * (isAtNoiseFloor, solver_common.h). Any other stall is a failure.
 */
#include "coolsolve/solver.h"
#include "coolsolve/solver_common.h"
#include <iostream>
#include <iomanip>
#include <sstream>
#include <cmath>

namespace coolsolve {

namespace {
/// An iterate this many times larger than the starting point (at least 1) has run away.
constexpr double kDivergenceFactor = 1e6;
}  // namespace

// ============================================================================
// Newton Solver Implementation
// ============================================================================

Eigen::VectorXd NewtonSolver::computeScalingFactors(const Eigen::VectorXd& x) const {
    return coolsolve::computeScalingFactors(x);
}

SolverStatus NewtonSolver::solve(Problem& problem,
                                 Eigen::VectorXd& x,
                                 const SolverOptions& options,
                                 SolverTrace* trace,
                                 std::string* detailedError) {
    auto startTime = std::chrono::high_resolution_clock::now();

    if (trace) {
        if (trace->solverType.empty())
            trace->solverType = "Newton";
        else if (trace->solverType.find("Newton") == std::string::npos)
            trace->solverType += " -> Newton";
    }

    const int n = problem.size;
    if (n <= 0 || x.size() != n) return SolverStatus::InvalidInput;

    // Scaling
    Eigen::VectorXd scale = options.enableScaling
        ? computeScalingFactors(x) : Eigen::VectorXd::Ones(n);
    if (options.verbose && options.enableScaling) {
        std::cout << "Newton: Scaling factors min=" << scale.minCoeff()
                  << ", max=" << scale.maxCoeff() << std::endl;
    }

    // The iterate, in scaled coordinates: y, its residuals F, its Jacobian J (or the Broyden approximation) and the
    // residual scale S of its equations. They always belong together.
    Eigen::VectorXd y = x.cwiseQuotient(scale);
    Eigen::VectorXd F(n), dy(n), S;
    Eigen::MatrixXd J(n, n);
    double initialResidualNorm = 0.0;
    double initialDistance = 0.0;   // convergenceDistance at the start (relativeTolerance)
    const double startMagnitude = std::max(x.lpNorm<Eigen::Infinity>(), 1.0);

    // Non-monotone merit history (Grippo et al. 1986)
    NonMonotoneHistory meritHistory(options.lsNonMonotoneMemory);

    // --- Broyden quasi-Newton state ---
    const int broydenK = options.broydenRecomputeInterval;
    const bool useBroyden = (broydenK > 0 && n > 1);
    Eigen::MatrixXd B;            // Broyden Jacobian approximation (scaled coords)
    Eigen::VectorXd F_prev;       // Previous residual (for rank-1 update)
    Eigen::VectorXd y_prev;       // Previous iterate in scaled coords
    int itersSinceFullJ = 0;      // Count iterations since last full Jacobian
    bool forceFullJacobian = false; // Retry flag when Broyden step fails

    if (useBroyden && options.verbose) {
        std::cout << "Newton: Broyden recompute interval K=" << broydenK << std::endl;
    }

    // Every return after this point gives back the iterate and its residuals (Problem::end).
    auto finish = [&](SolverStatus status) {
        x = y.cwiseProduct(scale);
        problem.setEnd(x, F);
        if (trace) {
            trace->finalStatus = status;
            trace->totalTime = std::chrono::high_resolution_clock::now() - startTime;
        }
        return status;
    };
    auto residualNormOf = [&](const Eigen::VectorXd& f, const Eigen::VectorXd& s) {
        // The convergence tests use the weighted residual (weightedResidual, solver_common.h)
        return options.ownRowWeights ? ownWeightedResidualNorm(f, s) : weightedResidualNorm(f, s);
    };
    auto atNoiseFloor = [&]() {
        auto residuals = [&](const Eigen::VectorXd& yt, Eigen::VectorXd& Ft) {
            Eigen::MatrixXd none;
            problem.evaluate(yt.cwiseProduct(scale), Ft, none, false);
        };
        const bool atFloor = isAtNoiseFloor(residuals, y, F, J, S, options.tolerance, options.ownRowWeights);
        if (atFloor && options.verbose) std::cout << "Newton: accepted at the rounding noise of the equations" << std::endl;
        return atFloor;
    };

    // A full step is nearly always accepted, and the next iteration needs the Jacobian there: the trial point of a full
    // step is evaluated with its Jacobian, and becomes the next iterate without another evaluation.
    bool haveF = false, haveJ = false;   // F, J of the iterate y are known
    Eigen::VectorXd yTrial(n), FTrial(n);
    Eigen::MatrixXd JTrial, JUnscaled(n, n);
    StallDetector stall;

    for (int iter = 0; iter < options.maxIterations; ++iter) {
        if (const auto stop = options.interruption()) {
            if (detailedError) *detailedError = interruptionMessage("Newton", *stop);
            if (!haveF) return *stop;   // nothing evaluated yet: x is the start
            return finish(*stop);
        }

        // --- Evaluate F and J (full or Broyden update) ---
        bool fullJacobianThisIter = !useBroyden || iter == 0 ||
                                    itersSinceFullJ >= broydenK ||
                                    forceFullJacobian;
        if (fullJacobianThisIter) {
            if (!haveJ) {
                problem.evaluate(y.cwiseProduct(scale), F, JUnscaled, true);
                J = JUnscaled * scale.asDiagonal();
                S = problem.residualScale;
            }
            if (useBroyden) {
                B = J;
                itersSinceFullJ = 0;
                forceFullJacobian = false;
            }
        } else {
            // Residual-only evaluation + Broyden rank-1 update
            if (!haveF) problem.evaluate(y.cwiseProduct(scale), F, JTrial, false);

            // Broyden Type-I update: B += (dF - B*dy) * dy^T / (dy^T * dy)
            Eigen::VectorXd dF = F - F_prev;
            Eigen::VectorXd dy_actual = y - y_prev;
            double dy2 = dy_actual.squaredNorm();
            if (dy2 > 1e-30) {
                B += ((dF - B * dy_actual) * dy_actual.transpose()) / dy2;
            }
            J = B;
            itersSinceFullJ++;
        }
        haveF = haveJ = true;

        // Save state for Broyden update on next iteration
        if (useBroyden) {
            F_prev = F;
            y_prev = y;
        }

        double residualNorm = F.lpNorm<Eigen::Infinity>();
        const double rhoNorm = residualNormOf(F, S);
        const double distance = convergenceDistance(F, S, options.tolerance);
        if (iter == 0) { initialResidualNorm = residualNorm; initialDistance = distance; }

        // Track merit for non-monotone line search
        double phi = 0.5 * F.squaredNorm();
        meritHistory.push(phi);
        double refPhi = meritHistory.boundedRef(phi);

        if (options.verbose) {
            std::cout << "Newton iter " << iter << ": ||F||_inf = " << residualNorm;
            if (useBroyden)
                std::cout << (fullJacobianThisIter ? " [full J]" : " [Broyden]");
            if (options.lsNonMonotoneMemory > 1)
                std::cout << " (refPhi=" << refPhi << ", M=" << meritHistory.size() << ")";
            std::cout << std::endl;
        }

        // Record trace
        if (trace) {
            SolverTrace::Iteration ti;
            ti.iter = iter;
            ti.residualNorm = residualNorm;
            ti.stepNorm = 0.0;
            ti.lambda = 1.0;
            Eigen::VectorXd xu = y.cwiseProduct(scale);
            ti.x = std::vector<double>(xu.data(), xu.data() + xu.size());
            ti.residuals = std::vector<double>(F.data(), F.data() + F.size());
            trace->iterations.push_back(ti);
        }

        // Convergence: absolute
        if (rhoNorm < options.tolerance) return finish(SolverStatus::Success);
        // Convergence: relative
        if (!options.ownRowWeights && initialDistance > 0 && distance / initialDistance < options.relativeTolerance)
            return finish(SolverStatus::Success);
        // An iteration that no longer lowers a small residual may have reached the rounding noise of the equations
        if (stall.worthChecking(rhoNorm) && atNoiseFloor()) return finish(SolverStatus::Success);

        // Solve J*dy = -F (solveNewtonStep, solver_common.h: the equilibrated system when enableEquationScaling)
        dy = solveNewtonStep(J, -F, options.enableEquationScaling);

        if (!dy.allFinite()) {
            // If using Broyden approximation, retry with full Jacobian
            if (useBroyden && !fullJacobianThisIter) {
                forceFullJacobian = true;
                haveJ = false;
                continue;
            }
            // A step that is not finite because the iterate has run away (its derivatives
            // underflow or overflow) is a diverged iteration, not a singular Jacobian.
            const double magnitude = y.cwiseProduct(scale).lpNorm<Eigen::Infinity>();
            if (iter > 0 && !(magnitude <= kDivergenceFactor * startMagnitude)) {
                if (detailedError) {
                    std::ostringstream ss;
                    ss << "Diverged at iteration " << iter << ": ||x||_inf = " << magnitude
                       << " (start " << startMagnitude << "), ||F||_inf = " << residualNorm
                       << " (initial " << initialResidualNorm << ").\n";
                    *detailedError = ss.str();
                }
                return finish(SolverStatus::Diverged);
            }
            if (trace) {
                trace->singularJacobianF.assign(F.data(), F.data() + F.size());
                trace->singularJacobianJ.resize(J.rows());
                // Element-wise copy: J is column-major, so J.row(r).data() is not
                // a contiguous row (it read J(r..r+n-1, 0) and beyond).
                for (Eigen::Index r = 0; r < J.rows(); ++r) {
                    trace->singularJacobianJ[r].resize(J.cols());
                    for (Eigen::Index c = 0; c < J.cols(); ++c)
                        trace->singularJacobianJ[r][c] = J(r, c);
                }
            }
            return finish(SolverStatus::SingularJacobian);
        }

        // Backtracking line search in scaled coordinates: non-monotone Armijo condition (Grippo et al. 1986) with
        // refPhi = max(φ_{k-M+1}, ..., φ_k) (M=1: monotone). lambda = 0: no step is accepted.
        double lambda = 0.0;
        bool trialHasJ = false;
        double step = 1.0;
        for (int lsIter = 0; lsIter < options.lsMaxIterations; ++lsIter) {
            yTrial = y + step * dy;
            trialHasJ = lsIter == 0 && !useBroyden;
            bool evaluated = true;
            try {
                problem.evaluate(yTrial.cwiseProduct(scale), FTrial, trialHasJ ? JUnscaled : JTrial, trialHasJ);
            } catch (const std::exception&) {
                rethrowIfFatalEvaluationError();
                evaluated = false;
            }
            if (evaluated && lineSearchAccepts(0.5 * FTrial.squaredNorm(), phi, refPhi, step, options.lsAlpha)) {
                lambda = step;
                break;
            }
            if (trialHasJ) problem.residualScale = S;   // the scale stays that of the iterate
            step *= options.lsRho;
            if (evaluated && step < options.lsMinStep) break;
            if ((lsIter & 7) == 7 && options.interruption()) break;   // the top of the loop returns the reason
        }

        if (lambda == 0.0) {
            // If Broyden step failed line search, retry with full Jacobian
            if (useBroyden && !fullJacobianThisIter) {
                forceFullJacobian = true;
                haveJ = false;
                continue;
            }
            if (options.interruption()) continue;

            if (atNoiseFloor()) return finish(SolverStatus::Success);
            // Fallback: tiny step
            for (double fb : {0.1, 0.01, 0.001}) {
                yTrial = y + fb * dy;
                try {
                    problem.evaluate(yTrial.cwiseProduct(scale), FTrial, JTrial, false);
                    if (0.5 * FTrial.squaredNorm() < phi) { lambda = fb; trialHasJ = false; break; }
                } catch (...) { rethrowIfFatalEvaluationError(); continue; }
            }
            if (lambda == 0.0) {
                if (detailedError) {
                    std::ostringstream ss;
                    ss << "Line search failed at iteration " << iter << ".\n"
                       << "Residual norm ||F|| = " << residualNorm << "\n"
                       << "Newton step norm ||dy|| = " << dy.norm() << "\n";
                    *detailedError = ss.str();
                }
                return finish(SolverStatus::LineSearchFailed);
            }
        }

        if (yTrial == y) {   // the step is below the resolution of the variables: no later iteration can differ
            if (atNoiseFloor()) return finish(SolverStatus::Success);
            if (detailedError) {
                std::ostringstream ss;
                ss << "Line search failed at iteration " << iter << ": the step no longer changes the variables.\n"
                   << "Residual norm ||F|| = " << residualNorm << "\n";
                *detailedError = ss.str();
            }
            return finish(SolverStatus::LineSearchFailed);
        }

        // The trial point is the next iterate
        const double stepNorm = (lambda * dy).lpNorm<Eigen::Infinity>();
        y.swap(yTrial);
        F.swap(FTrial);
        haveF = true;
        haveJ = trialHasJ;
        if (trialHasJ) {
            J = JUnscaled * scale.asDiagonal();
            S = problem.residualScale;
        }
        if (trace && !trace->iterations.empty()) {
            trace->iterations.back().stepNorm = stepNorm;
            trace->iterations.back().lambda = lambda;
        }
    }

    // The iteration limit: the last accepted step has its residuals, and may be the solution
    if (haveF && residualNormOf(F, S) < options.tolerance) return finish(SolverStatus::Success);
    if (detailedError) {
        std::ostringstream ss;
        ss << "Max iterations (" << options.maxIterations << ") reached. Last ||F|| = " << F.lpNorm<Eigen::Infinity>();
        *detailedError = ss.str();
    }
    return finish(SolverStatus::MaxIterations);
}

}  // namespace coolsolve
