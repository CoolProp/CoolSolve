/**
 * @file solver_ladder.cpp
 * @brief *Try Harder*: the ladder of attempts on a block that *Solve* cannot solve (docs/solver_roadmap.md §9).
 *
 * A block is first solved exactly as *Solve* does. One that fails, or whose root is physically impossible
 * (physical_bounds.h), climbs the ladder:
 *   1. the same problem reformulated: symbolic reduction, tearing, equation scaling;
 *   2. other methods from the same start (`deepSearchPipeline`), the first two before the slower ones;
 *   3. other starts: states spread over the known range (solver_starts.h), one thermodynamic state for the whole block. Each
 *      start is first given a few Newton iterations only: a good one needs no more, and a bad one does not hold up the next.
 * The attempts of 2 and 3 are independent of each other and run on several threads, in the order of the ladder. The first of
 * them *in that order* that succeeds gives the solution, not the first to finish: two runs give the same root.
 * An attempt succeeds on the terms of *Solve* (every equation met) and with physically possible values; without one, a
 * root that only the bounds reject is kept, and reported.
 */
#include "coolsolve/physical_bounds.h"
#include "coolsolve/solver.h"
#include "coolsolve/solver_block_eval.h"
#include "coolsolve/solver_common.h"
#include "coolsolve/solver_starts.h"
#include <algorithm>
#include <atomic>
#include <cmath>
#include <mutex>
#include <set>
#include <thread>

namespace coolsolve {

namespace {

using Clock = std::chrono::steady_clock;

constexpr double kLadderSeconds = 60.0;        ///< on the failing blocks of one solve, when timeoutSeconds sets no limit
constexpr double kReformulateShare = 0.25;     ///< of the time left, at most, for the reformulated block
constexpr double kAttemptShare = 0.25;         ///< of the time left at its start, at most, for one attempt
constexpr int kSpreadStarts = 12;
constexpr int kOneStateStarts = 6;
constexpr int kAttemptRounds = 3;              ///< of the strategies of an attempt, while they lower the residual
constexpr int kShortIterations = 25;           ///< of Newton in the short attempts: from a good start it needs about ten

/// One attempt of the ladder: strategies from a start.
struct Attempt {
    std::string label;                         ///< for the user: "pseudo-transient continuation"
    Eigen::VectorXd start;
    std::vector<bool> fixed;                   ///< the values of `start` given by a state; empty: nothing to settle
    bool settleAll = true;                     ///< settle every other variable, or only those that no equation gives directly
    std::vector<SolverStrategy> strategies;
    bool isShort = false;                      ///< Newton only, for kShortIterations: the long attempts come after all of these
};

/// What became of an attempt.
struct Outcome {
    SolverStatus status = SolverStatus::InvalidInput;
    bool ran = false;
    std::string implausible;                   ///< a root, with a value that is physically impossible (or a trivial one)
    std::string error;
    double milliseconds = 0.0, residual = std::numeric_limits<double>::infinity();
    Eigen::VectorXd x;
    SolverTrace trace;
};

/// ||W^-1 F||, with W the weights of the equations at the point where they were last computed; infinite where F is not finite.
double weightedNorm(const Eigen::VectorXd& F, const Eigen::VectorXd& weight) {
    const double norm = F.cwiseQuotient(weight).norm();
    return std::isfinite(norm) ? norm : std::numeric_limits<double>::infinity();
}

/// Residuals \p F and, on request, Jacobian \p J at \p x; false when they are not finite or cannot be evaluated.
bool finiteAt(NonLinearSolver::Problem& problem, const Eigen::VectorXd& x, Eigen::VectorXd& F, Eigen::MatrixXd& J, bool jacobian) {
    try {
        problem.evaluate(x, F, J, jacobian);
        return F.allFinite() && (!jacobian || J.allFinite());
    } catch (const std::exception&) {
        rethrowIfFatalEvaluationError();
        return false;
    }
}

/**
 * Make a start usable: equal guesses (every variable without a guess is at 1) cancel in a difference and divide by zero, and
 * no method can leave a point without finite residuals and derivatives. The variables that may move are taken apart.
 */
void takeApart(NonLinearSolver::Problem& problem, Eigen::VectorXd& x, const std::vector<bool>& fixed) {
    constexpr double factors[] = {0.6, 0.85, 0.7, 0.95, 0.75, 0.55, 0.9};
    Eigen::VectorXd F(x.size());
    Eigen::MatrixXd J(x.size(), x.size());
    if (finiteAt(problem, x, F, J, true)) return;
    Eigen::VectorXd apart = x;
    size_t k = 0;
    for (Eigen::Index j = 0; j < x.size(); ++j)
        if (fixed.empty() || !fixed[static_cast<size_t>(j)]) apart[j] *= factors[k++ % std::size(factors)];
    if (finiteAt(problem, apart, F, J, true)) x = apart;
}

/**
 * Give the variables of a start that are still at a bare guess (\p open: flows, heat rates, effectivenesses) the value that an
 * equation fixes once the others of that equation are known, and so on from one equation to the next: `C = M*cp`, then
 * `NTU = AU/C`, then `epsilon = 1 - exp(-NTU)`, ... Each is found by Newton on its own equation.
 * @param equations  the variables of each equation, by their position in the block
 * @param open       on return, the variables that were not reached
 */
void propagate(NonLinearSolver::Problem& problem, Eigen::VectorXd& x, std::vector<bool>& open,
               const std::vector<std::vector<Eigen::Index>>& equations, const SolverOptions& options) {
    constexpr int kNewtonSteps = 6;
    const Eigen::Index n = x.size();
    Eigen::VectorXd F(n);
    Eigen::MatrixXd J(n, n);
    std::vector<char> used(static_cast<size_t>(n), 0);
    for (Eigen::Index round = 0; round < n && !options.interruption(); ++round) {
        std::vector<std::pair<Eigen::Index, Eigen::Index>> toSolve;   // equation, its only open variable
        std::vector<char> claimed(static_cast<size_t>(n), 0);
        for (Eigen::Index i = 0; i < n; ++i) {
            if (used[static_cast<size_t>(i)]) continue;
            Eigen::Index only = -1, count = 0;
            for (const Eigen::Index j : equations[static_cast<size_t>(i)])
                if (open[static_cast<size_t>(j)]) { only = j; ++count; }
            if (count != 1 || claimed[static_cast<size_t>(only)]) continue;
            claimed[static_cast<size_t>(only)] = 1;
            toSolve.emplace_back(i, only);
        }
        if (toSolve.empty()) return;
        Eigen::VectorXd xt = x;
        std::vector<char> dead(toSolve.size(), 0);
        for (int step = 0; step < kNewtonSteps; ++step) {
            if (!finiteAt(problem, xt, F, J, true)) break;
            x = xt;   // the last point that can be evaluated
            double worst = 0.0;
            for (size_t k = 0; k < toSolve.size(); ++k) {
                const auto [i, j] = toSolve[k];
                const double move = -F[i] / J(i, j);
                if (dead[k] || !std::isfinite(move)) { dead[k] = 1; continue; }
                xt[j] += move;
                worst = std::max(worst, std::abs(move) / std::max(1e-12, std::abs(xt[j])));
            }
            if (worst < 1e-6) break;
        }
        for (size_t k = 0; k < toSolve.size(); ++k) {
            used[static_cast<size_t>(toSolve[k].first)] = 1;
            if (!dead[k]) open[static_cast<size_t>(toSolve[k].second)] = false;
        }
    }
}

/**
 * Adjust the variables \p open of a start (flows, heat rates, effectivenesses) to the others, its thermodynamic states: a few
 * Gauss-Newton steps on them alone.
 * @param sameWeights  the weights of the equations stay those of the first step; otherwise they follow the variables
 */
void settle(NonLinearSolver::Problem& problem, Eigen::VectorXd& x, const std::vector<bool>& open, bool sameWeights, const SolverOptions& options) {
    constexpr int kSteps = 12;
    std::vector<Eigen::Index> free;
    for (Eigen::Index j = 0; j < x.size(); ++j)
        if (open[static_cast<size_t>(j)]) free.push_back(j);
    if (free.empty()) return;
    const Eigen::Index n = x.size();
    Eigen::VectorXd F(n), Ft(n);
    Eigen::MatrixXd J(n, n), none;
    if (!finiteAt(problem, x, F, J, true)) return;
    Eigen::VectorXd weight = equationWeights(problem.residualScale, J);
    for (int step = 0; step < kSteps && !options.interruption(); ++step) {
        if (!sameWeights) weight = equationWeights(problem.residualScale, J);
        const Eigen::VectorXd scale = computeScalingFactors(x);
        Eigen::MatrixXd A(n, static_cast<Eigen::Index>(free.size()));
        for (size_t k = 0; k < free.size(); ++k)
            A.col(static_cast<Eigen::Index>(k)) = J.col(free[k]).cwiseQuotient(weight) * scale[free[k]];
        const Eigen::VectorXd ds = A.completeOrthogonalDecomposition().solve(-F.cwiseQuotient(weight));
        if (!ds.allFinite()) return;
        const double norm = weightedNorm(F, weight);
        double moved = std::numeric_limits<double>::infinity();   // the norm after the step
        for (double length = 1.0; length > 0.02 && !(moved < norm); length *= 0.5) {
            Eigen::VectorXd xt = x;
            for (size_t k = 0; k < free.size(); ++k) xt[free[k]] += length * ds[static_cast<Eigen::Index>(k)] * scale[free[k]];
            if (!finiteAt(problem, xt, Ft, none, false)) continue;
            moved = weightedNorm(Ft, weight);
            if (moved < norm) x = xt;
        }
        if (!(moved < 0.9 * norm) || !finiteAt(problem, x, F, J, true)) return;
    }
}

/**
 * A variable that is zero at the root \p x to the accuracy of the solution, or an empty name. The trivial root of a balance
 * (no heat exchanged, a specific heat of 0) meets every equation; it is the answer only when there is no other.
 */
std::string vanishingVariable(NonLinearSolver::Problem& problem, const std::vector<std::string>& names, const Eigen::VectorXd& x,
                              double tolerance) {
    const Eigen::Index n = x.size();
    if (n < 2) return "";
    Eigen::VectorXd F(n);
    Eigen::MatrixXd J(n, n);
    if (!finiteAt(problem, x, F, J, true) || problem.residualScale.size() != n) return "";
    const double blockScale = blockResidualScale(problem.residualScale);
    Eigen::VectorXd allowed(n);
    for (Eigen::Index i = 0; i < n; ++i) allowed[i] = allowedResidual(problem.residualScale[i], blockScale, tolerance);
    const Eigen::MatrixXd inverse = J.partialPivLu().inverse();
    if (!inverse.allFinite()) return "";
    const Eigen::VectorXd accuracy = inverse.cwiseAbs() * allowed;
    for (Eigen::Index j = 0; j < n; ++j)
        if (std::abs(x[j]) <= 10.0 * accuracy[j]) return names[static_cast<size_t>(j)];
    return "";
}

std::vector<std::string> implausibleValues(const PhysicalBounds& bounds, const std::vector<std::string>& names, const Eigen::VectorXd& x) {
    std::vector<std::string> found;
    for (size_t i = 0; i < names.size(); ++i)
        if (std::string what = bounds.violation(names[i], x[static_cast<Eigen::Index>(i)]); !what.empty()) found.push_back(std::move(what));
    return found;
}

}  // namespace

SolverStatus Solver::solveBlockTryHarder(size_t blockIndex, const SolverOptions& options, SolverTrace* trace,
                                         std::string* outErrorMessage, std::string* rescue) {
    BlockEvaluator& block = evaluator_.getBlock(blockIndex);
    const std::vector<std::string>& names = block.getVariables();
    const Eigen::Index n = static_cast<Eigen::Index>(names.size());
    auto currentValues = [&] {
        Eigen::VectorXd x(n);
        for (Eigen::Index i = 0; i < n; ++i) x[i] = evaluator_.getVariableValue(names[static_cast<size_t>(i)]);
        return x;
    };
    auto setValues = [&](const Eigen::VectorXd& x) {
        for (Eigen::Index i = 0; i < n; ++i) evaluator_.setVariableValue(names[static_cast<size_t>(i)], x[i]);
    };
    const Eigen::VectorXd guess = currentValues();

    // The block as *Solve* takes it
    std::string firstError;
    const SolverStatus first = solveBlock(blockIndex, options, trace, &firstError);
    if (outErrorMessage) *outErrorMessage = firstError;
    const bool explicitBlock = n == 0 || (trace && trace->solverType == "Explicit");
    if (first == SolverStatus::Success && explicitBlock) return first;
    if (isInterruption(first) || first == SolverStatus::EvaluationError || first == SolverStatus::InvalidInput) return first;
    if (!bounds_) bounds_ = std::make_shared<const PhysicalBounds>(ir_);
    const Eigen::VectorXd firstEnd = currentValues();
    Outcome fallback;   // the first root that only the bounds reject
    if (first == SolverStatus::Success) {
        const auto wrong = implausibleValues(*bounds_, names, firstEnd);
        if (wrong.empty()) return first;
        fallback.ran = true;
        fallback.implausible = wrong.front();
        fallback.x = firstEnd;
    }

    // The time of the ladder: that of the solve when timeoutSeconds limits it, a fixed one for all its blocks otherwise
    const auto ladderStart = Clock::now();
    const auto seconds = [](double s) { return std::chrono::duration_cast<Clock::duration>(std::chrono::duration<double>(s)); };
    const auto deadline = std::min(options.deadline, ladderStart + std::max(Clock::duration::zero(), seconds(kLadderSeconds) - ladderTime_));
    struct TimeSpent {
        Clock::time_point start;
        Clock::duration& total;
        ~TimeSpent() { total += Clock::now() - start; }
    } timeSpent{ladderStart, ladderTime_};
    const auto timeLeft = [&] { return deadline == Clock::time_point::max() ? seconds(3600.0) : deadline - Clock::now(); };

    std::vector<LadderStep> steps;
    std::string callError;   // the first CALL ERROR met by an attempt: it does not stop the others, and is reported if none solves
    const auto finish = [&](const Outcome* won, const std::string& label) {
        if (trace) trace->ladder = steps;
        if (!won) {
            setValues(firstEnd);
            if (outErrorMessage && !callError.empty()) *outErrorMessage += "\n" + callError;
            return first;
        }
        setValues(won->x);
        if (trace) {
            const std::vector<LadderStep> kept = trace->ladder;
            if (won->trace.solverAttempts.size() || !won->trace.iterations.empty()) *trace = won->trace;
            trace->ladder = kept;
            trace->finalStatus = SolverStatus::Success;
            trace->solverType = "TryHarder(" + label + ")" + (trace->solverType.empty() ? "" : "->" + trace->solverType);
        }
        if (rescue) *rescue = label;
        if (outErrorMessage) outErrorMessage->clear();
        return SolverStatus::Success;
    };

    // 1. Reformulated: on this thread, since the reduction works on the values of the evaluator
    if (n > 1 && timeLeft() > Clock::duration::zero()) {
        SolverOptions reformulated = options;
        reformulated.enableSymbolicReduction = reformulated.enableTearing = reformulated.enableEquationScaling = true;
        reformulated.solverPipeline = {SolverStrategy::Newton, SolverStrategy::TrustRegion};
        reformulated.pipelineMode = SolverPipelineMode::Sequential;
        reformulated.deadline = Clock::now() + std::chrono::duration_cast<Clock::duration>(timeLeft() * kReformulateShare);
        setValues(guess);
        Outcome out;
        const auto t0 = Clock::now();
        out.status = solveBlock(blockIndex, reformulated, &out.trace, &out.error);
        out.ran = true;
        out.milliseconds = std::chrono::duration<double, std::milli>(Clock::now() - t0).count();
        out.x = currentValues();
        if (out.status == SolverStatus::Success)
            if (const auto wrong = implausibleValues(*bounds_, names, out.x); !wrong.empty()) out.implausible = wrong.front();
        const std::string label = "reduced or torn block, scaled equations";
        steps.push_back({label, out.status, out.milliseconds, out.implausible});
        if (out.status == SolverStatus::Success && out.implausible.empty()) return finish(&out, label);
        if (out.status == SolverStatus::Success && !fallback.ran) fallback = std::move(out);
        if (options.cancelToken && options.cancelToken->load()) { setValues(firstEnd); return SolverStatus::Cancelled; }
    }

    // 2 and 3. The attempts, in their order
    setValues(guess);
    std::vector<Attempt> attempts;
    const auto add = [&](std::string label, const Eigen::VectorXd& start, std::vector<SolverStrategy> strategies, std::vector<bool> fixed = {}) {
        attempts.push_back({std::move(label), start, std::move(fixed), true, std::move(strategies)});
    };
    using S = SolverStrategy;
    std::set<std::string, CaseInsensitiveLess> toSolve;   // this block and the next ones: their values are guesses
    for (size_t b = blockIndex; b < evaluator_.getNumBlocks(); ++b)
        toSolve.insert(evaluator_.getBlock(b).getVariables().begin(), evaluator_.getBlock(b).getVariables().end());
    const auto isKnown = [&](const std::string& name) { return !toSolve.count(name); };
    const std::vector<BlockStart> spread = spreadStarts(ir_, block.getEquationIds(), names, evaluator_.getAllVariables(), isKnown, kSpreadStarts);
    const auto oneState = generateMultiStartCandidates(blockIndex, kOneStateStarts);
    const auto addSpread = [&](size_t from, size_t to, bool settleAll) {
        for (size_t k = from; k < std::min(to, spread.size()); ++k) {
            add("start: " + spread[k].label + (settleAll ? "" : " (2)"), spread[k].x, {S::Newton, S::PseudoTransient, S::TrustRegion}, spread[k].fromState);
            attempts.back().settleAll = settleAll;
        }
    };
    const auto addOneState = [&](size_t from, size_t to) {
        for (size_t k = from; k < std::min(to, oneState.size()); ++k) add("start: " + oneState[k].second, oneState[k].first, {S::Newton, S::TrustRegion});
    };
    const auto shortAttempts = [&](size_t from) {   // those added since: Newton only, a few iterations
        for (size_t k = from; k < attempts.size(); ++k) {
            attempts[k].isShort = true;
            attempts[k].strategies = {S::Newton};
        }
    };
    const std::vector<SolverStrategy>& methods = options.deepSearchPipeline;   // from the guess values
    const auto addMethod = [&](size_t m) {
        if (m >= methods.size() || (methods[m] == S::BisectionND && n > options.bisectionNDMaxBlockSize)) return;
        add(strategyToString(methods[m]), guess, methods[m] == S::Newton ? std::vector<S>{S::Newton} : std::vector<S>{methods[m], S::Newton});
    };
    const bool newStarts = options.isMultiStartActive();
    if (fallback.ran) {   // from the other side of the bounds that the root found so far exceeds
        Eigen::VectorXd mirrored = fallback.x;
        for (Eigen::Index i = 0; i < n; ++i) mirrored[i] = bounds_->reflected(names[static_cast<size_t>(i)], mirrored[i]);
        add("start: the root found, its impossible values mirrored in their bounds", mirrored, {S::Newton, S::PseudoTransient, S::TrustRegion});
    }
    // The order was measured on the blocks of the model library that Solve does not solve: the spread states solve half of
    // them, one state for the whole block (compressors) or another method a fifth, often much more slowly
    addMethod(0);
    if (newStarts) {
        const size_t from = attempts.size();
        addSpread(0, 4, true);
        addOneState(0, 3);
        addSpread(4, spread.size(), true);
        addOneState(3, oneState.size());
        shortAttempts(from);
        addSpread(0, 4, true);
        addOneState(0, 3);
        addSpread(4, spread.size(), true);
    }
    addMethod(1);
    if (newStarts) addOneState(3, oneState.size());
    for (size_t m = 2; m < methods.size(); ++m) addMethod(m);
    if (newStarts) addSpread(0, spread.size(), false);

    std::vector<std::vector<Eigen::Index>> variablesOf;   // of each equation, by their position in the block
    for (const int id : block.getEquationIds()) {
        std::vector<Eigen::Index> positions;
        for (Eigen::Index i = 0; i < n; ++i)
            if (ir_.getEquations()[static_cast<size_t>(id)].variables.count(names[static_cast<size_t>(i)])) positions.push_back(i);
        variablesOf.push_back(std::move(positions));
    }

    const VariableValues& external = evaluator_.getAllVariables();   // read only until the threads have ended
    const StringValues& externalStrings = evaluator_.getAllStringVariables();
    std::vector<Outcome> outcomes(attempts.size());
    std::vector<std::atomic<bool>> stop(attempts.size());
    std::atomic<size_t> next{0}, winner{attempts.size()};
    std::mutex winnerMutex;

    const auto run = [&](size_t k) {
        const Attempt& attempt = attempts[k];
        Outcome& out = outcomes[k];
        SolverOptions opts = options;
        opts.solverPipeline = attempt.strategies;
        opts.pipelineMode = SolverPipelineMode::Sequential;
        opts.enableTearing = opts.enableSymbolicReduction = false;
        opts.stopFlag = &stop[k];
        opts.pipelineRounds = attempt.isShort ? 1 : kAttemptRounds;
        if (attempt.isShort) opts.maxIterations = std::min(opts.maxIterations, kShortIterations);
        opts.deadline = Clock::now() + std::chrono::duration_cast<Clock::duration>(timeLeft() * kAttemptShare);
        out.ran = true;
        out.x = attempt.start;
        const auto t0 = Clock::now();
        try {
            NonLinearSolver::Problem problem;
            problem.size = static_cast<int>(n);
            setBlockEvaluate(problem, block, external, externalStrings);
            takeApart(problem, out.x, attempt.fixed);
            if (!attempt.fixed.empty()) {
                std::vector<bool> open(names.size());   // neither from a state nor with a guess of its own (a specific heat)
                for (size_t i = 0; i < names.size(); ++i) {
                    const VariableInfo* info = ir_.getVariable(names[i]);
                    open[i] = !attempt.fixed[i] && !(info && !info->inferredProperty.empty());
                }
                propagate(problem, out.x, open, variablesOf, opts);
                if (attempt.settleAll)
                    for (size_t i = 0; i < names.size(); ++i) open[i] = !attempt.fixed[i];
                settle(problem, out.x, open, !attempt.settleAll, opts);
            }
            const Eigen::VectorXd start = out.x;
            out.status = solveBlockSequential(blockIndex, problem, block, names, external, externalStrings, out.x, opts, &out.trace, &out.error, &start);
            if (out.status == SolverStatus::Success) {
                std::vector<std::string> clamped;   // a property input limited at the solution: not a solution
                block.evaluate(std::vector<double>(out.x.data(), out.x.data() + n), external, externalStrings, false, nullptr, &clamped);
                if (!clamped.empty()) {
                    out.status = SolverStatus::EvaluationError;
                    out.error = clamped.front();
                } else if (const auto wrong = implausibleValues(*bounds_, names, out.x); !wrong.empty()) {
                    out.implausible = wrong.front();
                } else if (const std::string zero = vanishingVariable(problem, names, out.x, options.tolerance); !zero.empty()) {
                    out.implausible = zero + " is 0 at this root";
                }
            }
        } catch (const std::exception& e) {   // a CALL ERROR met by an exploratory start is no answer of the model
            out.status = SolverStatus::EvaluationError;
            out.error = e.what();
        }
        out.milliseconds = std::chrono::duration<double, std::milli>(Clock::now() - t0).count();
        if (out.status != SolverStatus::Success || !out.implausible.empty()) return;
        std::lock_guard<std::mutex> lock(winnerMutex);
        if (k < winner) {
            winner = k;
            for (size_t j = k + 1; j < attempts.size(); ++j) stop[j] = true;   // whatever they find comes after it
        }
    };
    const auto work = [&] {
        for (size_t k = next++; k < attempts.size() && k < winner; k = next++) {
            if (timeLeft() <= Clock::duration::zero() || (options.cancelToken && options.cancelToken->load())) return;
            run(k);
        }
    };
    int threads = options.multiStartNumCores > 0 ? options.multiStartNumCores : static_cast<int>(std::thread::hardware_concurrency());
    threads = std::clamp(threads, 1, static_cast<int>(attempts.size()));
    std::vector<std::thread> pool;
    for (int t = 1; t < threads; ++t) pool.emplace_back(work);
    work();
    for (std::thread& t : pool) t.join();
    for (size_t k = 0; k < attempts.size() && k <= winner; ++k)
        if (outcomes[k].ran) steps.push_back({attempts[k].label + (attempts[k].isShort ? " (short)" : ""), outcomes[k].status, outcomes[k].milliseconds,
                                              outcomes[k].implausible.empty() ? outcomes[k].error.substr(0, 200) : outcomes[k].implausible});
    if (winner < attempts.size()) return finish(&outcomes[winner], attempts[winner].label);
    for (size_t k = 0; k < attempts.size() && callError.empty(); ++k)
        if (isFatalEvaluationError(outcomes[k].error)) callError = attempts[k].label + ": " + outcomes[k].error;
    if (options.cancelToken && options.cancelToken->load()) { setValues(firstEnd); return SolverStatus::Cancelled; }
    if (const auto stopped = options.interruption()) { setValues(firstEnd); return *stopped; }
    for (size_t k = 0; k < attempts.size() && !fallback.ran; ++k)
        if (outcomes[k].status == SolverStatus::Success) { fallback = std::move(outcomes[k]); fallback.error = attempts[k].label; }
    if (fallback.ran) return finish(&fallback, first == SolverStatus::Success ? "" : "a root with an impossible value: " + fallback.implausible);
    return finish(nullptr, "");
}

}  // namespace coolsolve
