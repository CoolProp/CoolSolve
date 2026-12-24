/**
 * @file solver_lm.cpp
 * @brief Levenberg-Marquardt solver with Nielsen's lambda adaptation,
 *        cumulative diagonal scaling, and optional geodesic acceleration.
 *
 * Uses a non-monotone criterion (Grippo et al. 1986) for step acceptance:
 * a step is accepted if φ(x_new) < max(recent φ values), rather than
 * requiring strict decrease.
 *
 * Improvements over the basic LM:
 * - **Nielsen's lambda adaptation**: Smoother lambda transitions using
 *   λ = λ * max(1/3, 1 - (2ρ-1)³) on acceptance, λ = λ*ν with ν doubling
 *   on consecutive rejections (Nielsen 1999, Madsen et al. 2004).
 * - **Cumulative diagonal scaling**: D_k = max(D_{k-1}, diag(J^T J)),
 *   preventing scale collapse when the Jacobian changes dramatically.
 * - **Geodesic acceleration** (Transtrum & Sethna 2012): Adds a second-order
 *   correction to the LM step by evaluating the directional second derivative
 *   of F along the velocity step.  Costs 1 extra residual evaluation per
 *   iteration but can halve the number of iterations on curved problems.
 *   Controlled by `lmGeodesicAcceleration` (default: true).
 */
#include "coolsolve/solver.h"
#include "coolsolve/solver_common.h"
#include <iostream>
#include <iomanip>
#include <sstream>
#include <cmath>

namespace coolsolve {

namespace {
/// Relative change of the merit below which neither the model nor the actual step of an iteration lowers it.
constexpr double kFlatMerit = 1e-14;
}  // namespace

// ============================================================================
// Levenberg-Marquardt Solver Implementation
// ============================================================================

Eigen::VectorXd LevenbergMarquardtSolver::computeScalingFactors(const Eigen::VectorXd& x) const {
    return coolsolve::computeScalingFactors(x);
}

SolverStatus LevenbergMarquardtSolver::solve(Problem& problem,
                                              Eigen::VectorXd& x,
                                              const SolverOptions& options,
                                              SolverTrace* trace,
                                              std::string* detailedError) {
    auto startTime = std::chrono::high_resolution_clock::now();

    if (trace) {
        if (trace->solverType.empty())
            trace->solverType = "LevenbergMarquardt";
        else if (trace->solverType.find("LevenbergMarquardt") == std::string::npos)
            trace->solverType += " -> LevenbergMarquardt";
    }

    const int n = problem.size;
    if (n <= 0 || x.size() != n) return SolverStatus::InvalidInput;

    Eigen::VectorXd scale = options.enableScaling
        ? computeScalingFactors(x) : Eigen::VectorXd::Ones(n);

    Eigen::VectorXd y = x.cwiseQuotient(scale);
    Eigen::VectorXd F(n), S;   // residuals and residual scale at y
    Eigen::MatrixXd J(n, n), J_unscaled(n, n), JtJ;
    Eigen::VectorXd JtF;
    double lambda = options.lmInitialLambda;
    double nu = 2.0;   // Nielsen's rejection multiplier (doubles on consecutive rejects)
    double initialDistance = 0.0;   // convergenceDistance (solver_common.h) at the start: relativeTolerance

    // Cumulative diagonal scaling (Nielsen): D never decreases across iterations
    Eigen::VectorXd D_cumulative = Eigen::VectorXd::Constant(n, 1e-6);

    // Non-monotone merit history (Grippo et al. 1986)
    NonMonotoneHistory meritHistory(options.lsNonMonotoneMemory);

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
    auto atNoiseFloor = [&]() {
        auto residuals = [&](const Eigen::VectorXd& yt, Eigen::VectorXd& Ft) {
            Eigen::MatrixXd none;
            problem.evaluate(yt.cwiseProduct(scale), Ft, none, false);
        };
        return isAtNoiseFloor(residuals, y, F, J, S, options.tolerance);
    };
    StallDetector stall;
    // The iteration cannot go on from y: a solution if y is at the rounding noise of the equations, else a failure.
    auto stalledAt = [&](const char* why) {
        if (atNoiseFloor()) return finish(SolverStatus::Success);
        if (detailedError) {
            std::ostringstream ss;
            ss << "Levenberg-Marquardt: stalled at ||F|| = " << F.lpNorm<Eigen::Infinity>() << ", " << why << ".";
            *detailedError = ss.str();
        }
        return finish(SolverStatus::LineSearchFailed);
    };
    // F, J and the normal equations stay those of y while its steps are rejected, and those of an accepted trial point
    // (evaluated with its Jacobian) are those of the next iterate.
    bool havePoint = false;
    int acceptedSteps = 0, normalOf = -1;   // the iterate that JtJ and JtF belong to

    for (int iter = 0; iter < options.maxIterations; ++iter) {
        if (const auto stop = options.interruption()) {
            if (detailedError) *detailedError = interruptionMessage("LevenbergMarquardt", *stop);
            if (!havePoint) return *stop;
            return finish(*stop);
        }

        if (!havePoint) {
            problem.evaluate(y.cwiseProduct(scale), F, J_unscaled, true);
            J = J_unscaled * scale.asDiagonal();
            S = problem.residualScale;
            havePoint = true;
        }

        double residualNorm = F.lpNorm<Eigen::Infinity>();
        // The convergence tests use the weighted residual (weightedResidual, solver_common.h)
        const double rhoNorm = weightedResidualNorm(F, S);
        const double distance = convergenceDistance(F, S, options.tolerance);
        if (iter == 0) initialDistance = distance;

        if (options.verbose)
            std::cout << "LM iter " << iter << ": ||F||=" << residualNorm
                      << ", lambda=" << lambda << ", nu=" << nu;

        // Track merit for non-monotone acceptance
        double phi_track = 0.5 * F.squaredNorm();
        meritHistory.push(phi_track);
        double refPhi = meritHistory.boundedRef(phi_track);

        if (options.verbose) {
            if (options.lsNonMonotoneMemory > 1)
                std::cout << " (refPhi=" << refPhi << ", M=" << meritHistory.size() << ")";
            std::cout << std::endl;
        }

        if (trace) {
            SolverTrace::Iteration ti;
            ti.iter = iter;
            ti.residualNorm = residualNorm;
            ti.stepNorm = 0.0;
            ti.lambda = lambda;
            Eigen::VectorXd xu = y.cwiseProduct(scale);
            ti.x = std::vector<double>(xu.data(), xu.data() + xu.size());
            ti.residuals = std::vector<double>(F.data(), F.data() + F.size());
            trace->iterations.push_back(ti);
        }

        // Convergence checks
        if (rhoNorm < options.tolerance) return finish(SolverStatus::Success);
        if (initialDistance > 0 && distance / initialDistance < options.relativeTolerance) return finish(SolverStatus::Success);
        if (stall.worthChecking(rhoNorm) && atNoiseFloor()) return finish(SolverStatus::Success);

        // Normal equations: (J^T J + lambda * D) dy = -J^T F, formed once per iterate
        if (normalOf != acceptedSteps) {
            JtJ = J.transpose() * J;
            JtF = J.transpose() * F;
            normalOf = acceptedSteps;
            // Cumulative Marquardt diagonal scaling (Nielsen): D_k = max(D_{k-1}, diag(J^T J))
            for (int i = 0; i < n; ++i)
                D_cumulative(i) = std::max(D_cumulative(i), JtJ(i, i));
        }

        // Build damped system
        Eigen::MatrixXd A = JtJ;
        for (int i = 0; i < n; ++i)
            A(i, i) += lambda * std::max(D_cumulative(i), 1e-6);

        Eigen::ColPivHouseholderQR<Eigen::MatrixXd> qr(A);
        Eigen::VectorXd v = qr.solve(-JtF);  // "velocity" step

        if (!v.allFinite()) {
            lambda *= options.lmLambdaIncrease;
            nu = 2.0;
            if (lambda > options.lmMaxLambda) return finish(SolverStatus::SingularJacobian);
            continue;
        }

        // --- Geodesic acceleration (Transtrum & Sethna 2012) ---
        // Compute second-order correction: a = -(J^TJ + λD)^{-1} J^T fvv
        // where fvv ≈ (F(x+hv) - F(x) - h*J*v) / (h²/2) is the directional
        // second derivative of F along v.
        Eigen::VectorXd dy = v;  // total step = v + 0.5*a
        if (options.lmGeodesicAcceleration && v.norm() > 1e-15) {
            double h = std::sqrt(std::numeric_limits<double>::epsilon()) * std::max(1.0, y.norm()) /
                       std::max(1e-15, v.norm());
            Eigen::VectorXd y_pert = y + h * v;
            Eigen::VectorXd F_pert(n);
            Eigen::MatrixXd J_dummy;
            try {
                problem.evaluate(y_pert.cwiseProduct(scale), F_pert, J_dummy, false);
                // fvv = (F_pert - F - h*J*v) / (0.5*h*h)
                Eigen::VectorXd fvv = (F_pert - F - h * (J * v)) / (0.5 * h * h);
                Eigen::VectorXd a = qr.solve(-J.transpose() * fvv);
                if (a.allFinite()) {
                    // Only apply acceleration if it doesn't dominate the velocity step
                    // (avoids instability when the second-order term is unreliable)
                    double accelRatio = (0.5 * a).norm() / v.norm();
                    if (accelRatio < 1.0) {
                        dy = v + 0.5 * a;
                        if (options.verbose)
                            std::cout << "  LM geodesic: |a|/|v| = " << accelRatio << std::endl;
                    }
                }
            } catch (...) {
                rethrowIfFatalEvaluationError();
                // Perturbation failed — fall back to velocity-only step
            }
        }

        // Trial point, evaluated with its Jacobian: that of the next iterate if the step is accepted
        Eigen::VectorXd y_new = y + dy;
        if (y_new == y) return stalledAt("the step no longer changes the variables");
        Eigen::VectorXd F_new(n);
        double phi_old = 0.5 * F.squaredNorm();
        double phi_new;
        try {
            problem.evaluate(y_new.cwiseProduct(scale), F_new, J_unscaled, true);
            phi_new = 0.5 * F_new.squaredNorm();
        } catch (...) {
            rethrowIfFatalEvaluationError();
            problem.residualScale = S;
            lambda *= options.lmLambdaIncrease;
            nu = 2.0;
            if (lambda > options.lmMaxLambda) return finish(SolverStatus::EvaluationError);
            continue;
        }

        // Gain ratio (based on current phi for lambda management)
        Eigen::VectorXd D = D_cumulative.cwiseMax(1e-6);
        double predicted = 0.5 * dy.dot(lambda * D.cwiseProduct(dy) - JtF);
        double actual = phi_old - phi_new;
        double rho = (std::abs(predicted) > 1e-30) ? actual / predicted : 0.0;

        // A minimum of the merit that is no root (J^T F = 0 with F != 0): neither the model nor the step lowers it
        if (predicted <= kFlatMerit * phi_old && std::abs(actual) <= kFlatMerit * phi_old && std::isfinite(phi_new))
            return stalledAt("a local minimum of the residual norm that is not a solution");

        // Non-monotone acceptance: accept if φ_new < max(recent history)
        if (phi_new < refPhi) {
            // Accept step: the trial point is the next iterate
            y = y_new;
            F = F_new;
            J = J_unscaled * scale.asDiagonal();
            S = problem.residualScale;
            ++acceptedSteps;
            double stepNorm = dy.lpNorm<Eigen::Infinity>();
            if (trace && !trace->iterations.empty())
                trace->iterations.back().stepNorm = stepNorm;

            // Nielsen's smooth lambda adaptation (Madsen et al. 2004):
            //   λ = λ * max(1/3, 1 - (2ρ - 1)³), ν = 2
            if (options.lmNielsenUpdate) {
                double tmp = 2.0 * rho - 1.0;
                double factor = std::max(1.0 / 3.0, 1.0 - tmp * tmp * tmp);
                lambda = std::max(lambda * factor, options.lmMinLambda);
                nu = 2.0;
            } else {
                // Legacy behavior
                if (rho > 0.75)
                    lambda = std::max(lambda * options.lmLambdaDecrease, options.lmMinLambda);
                else if (rho < 0.25)
                    lambda = std::min(lambda * options.lmLambdaIncrease, options.lmMaxLambda);
            }
        } else {
            // Reject step — Nielsen's exponential increase: λ *= ν, ν *= 2
            problem.residualScale = S;   // the scale stays that of the iterate
            if (options.lmNielsenUpdate) {
                lambda = std::min(lambda * nu, options.lmMaxLambda);
                nu *= 2.0;
            } else {
                lambda = std::min(lambda * options.lmLambdaIncrease, options.lmMaxLambda);
            }
        }
    }

    // The iteration limit: the last accepted step may be the solution
    if (havePoint && weightedResidualNorm(F, S) < options.tolerance) return finish(SolverStatus::Success);
    if (detailedError) {
        std::ostringstream ss;
        ss << "Levenberg-Marquardt: Max iterations (" << options.maxIterations << ") reached.";
        *detailedError = ss.str();
    }
    return finish(SolverStatus::MaxIterations);
}

}  // namespace coolsolve
