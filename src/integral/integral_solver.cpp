/**
 * @file integral_solver.cpp
 * @brief Time-marching orchestrator for the equation-based dynamic solver.
 *
 * Strategy: the integral equations `y = base + INTEGRAL(dydt, t, t0, tf)` are
 * *removed* from a working copy of the IR, producing an "algebraic subsystem"
 * in which the state variables `y` and the integration variable `t` have no
 * defining equation — they become free external values that the integrator
 * fixes each step. The algebraic `Solver` (reused unmodified) then resolves
 * the remaining equations (the derivative definitions `dydt = f(...)` and any
 * algebraic constraints) and the integrand values are read back as `f = dy/dt`.
 * See docs/integral_table.md §2 (Algorithm overview) and §3 (Architecture).
 */
#include "coolsolve/constants.h"
#include "coolsolve/ees_string.h"
#include "coolsolve/integral/integral_solver.h"

#include "coolsolve/parser.h"   // astToString
#include "coolsolve/solver_common.h"   // isFatalEvaluationError
#include "coolsolve/variable_inference.h"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <limits>
#include <optional>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>

namespace coolsolve {

namespace {

std::string toLowerCopy(const std::string& s) { return eesFoldCase(s); }

/// The user or the time budget stops the march (Cancelled, TimedOut): no other step is tried.
struct InterruptedMarch : std::runtime_error {
    InterruptedMarch(SolverStatus why, const std::string& what) : std::runtime_error(what), status(why) {}
    SolverStatus status;
};

/// Does `expr` contain a top-level-or-nested INTEGRAL() call?
bool containsIntegralCall(const ExprPtr& expr) {
    if (!expr) return false;
    bool found = false;
    std::visit([&](const auto& node) {
        using T = std::decay_t<decltype(node)>;
        if constexpr (std::is_same_v<T, FunctionCall>) {
            std::string n = node.name;
            std::transform(n.begin(), n.end(), n.begin(),
                           [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
            if (n == "integral") found = true;
        }
    }, expr->node);
    if (found) return true;
    std::visit([&](const auto& node) {
        using T = std::decay_t<decltype(node)>;
        if constexpr (std::is_same_v<T, UnaryOp>) {
            found = containsIntegralCall(node.operand);
        } else if constexpr (std::is_same_v<T, BinaryOp>) {
            found = containsIntegralCall(node.left) || containsIntegralCall(node.right);
        } else if constexpr (std::is_same_v<T, FunctionCall>) {
            for (const auto& a : node.args) if ((found = containsIntegralCall(a))) return;
            for (const auto& na : node.namedArgs) if ((found = containsIntegralCall(na.second))) return;
        } else if constexpr (std::is_same_v<T, Variable>) {
            for (const auto& idx : node.indices) if ((found = containsIntegralCall(idx))) return;
        }
    }, expr->node);
    return found;
}

/// Variables of `ir` that (structurally) depend on one of `seeds`: the closure of the seeds
/// through the blocks of the analysis. A block depends on a seed when one of its inputs does
/// (an equation variable it does not determine); a loop (block of several variables) that
/// contains a dependent variable is dependent as a whole.
std::set<std::string, CaseInsensitiveLess> dependentVariables(
    const IR& ir, const StructuralAnalysisResult& analysis,
    const std::set<std::string, CaseInsensitiveLess>& seeds) {
    std::set<std::string, CaseInsensitiveLess> dep = seeds;
    const auto& eqs = ir.getEquations();
    bool changed = true;
    for (int pass = 0; changed && pass < 1000; ++pass) {
        changed = false;
        for (const auto& blk : analysis.blocks) {
            std::set<std::string, CaseInsensitiveLess> outputs(blk.variables.begin(), blk.variables.end());
            bool dynamic = false;
            if (blk.variables.size() > 1) {
                for (const auto& v : blk.variables)
                    if (dep.count(v)) { dynamic = true; break; }
            }
            for (int id : blk.equationIds) {
                if (dynamic) break;
                if (id < 0 || id >= static_cast<int>(eqs.size())) continue;
                for (const auto& v : eqs[id].variables)
                    if (!outputs.count(v) && dep.count(v)) { dynamic = true; break; }
            }
            if (!dynamic) continue;
            for (const auto& v : blk.variables)
                if (dep.insert(v).second) changed = true;
        }
    }
    return dep;
}

/// The blocks that depend on the variables \p dynamic, those that determine one of them and the check equations
/// (blocks without variable) that read one, and the others; both in topological order.
struct BlockSplit { std::vector<size_t> dependent, independent; };
BlockSplit splitBlocks(const IR& ir, const StructuralAnalysisResult& analysis,
                       const std::set<std::string, CaseInsensitiveLess>& dynamic) {
    const auto anyDynamic = [&](const auto& names) {
        return std::any_of(names.begin(), names.end(), [&](const std::string& v) { return dynamic.count(v) > 0; });
    };
    const auto& equations = ir.getEquations();
    const auto readsDynamic = [&](int id) {
        return id >= 0 && id < static_cast<int>(equations.size()) && anyDynamic(equations[id].variables);
    };
    BlockSplit split;
    for (size_t b = 0; b < analysis.blocks.size(); ++b) {
        const auto& block = analysis.blocks[b];
        const bool dependent = block.variables.empty()
            ? std::any_of(block.equationIds.begin(), block.equationIds.end(), readsDynamic)
            : anyDynamic(block.variables);
        (dependent ? split.dependent : split.independent).push_back(b);
    }
    return split;
}

}  // namespace

// ============================================================================
// Construction — build the algebraic subsystem
// ============================================================================

IntegralSolver::IntegralSolver(const Program& program, const IR& ir,
                               const StructuralAnalysisResult& analysis,
                               const SolverOptions& options,
                               const LookupTableStore* lookupStore)
    : fullIr_(ir), solverOpts_(options), lookupStore_(lookupStore) {
    // The time-march loop reuses the algebraic `Solver` thousands of times
    // (several RHS evaluations per integration step). The per-block
    // `progressCallback` is designed for a single top-level solve (a handful
    // of block events); firing it inside every internal step floods the GUI's
    // SSE progress stream with tens of thousands of events and freezes the
    // browser. The parametric study follows the same convention — it does not
    // propagate `progressCallback` to its per-point solves (server.cpp ~1870).
    // The `cancelToken` is preserved so the Stop button stays responsive.
    solverOpts_.progressCallback = nullptr;

    problem_ = extractIntegralProblem(ir, analysis);

    // The $IntegralTable spec (if any), straight off the AST.
    IntegralTableSpec tableSpec;
    for (const auto& stmt : program.statements) {
        if (stmt->is<Directive>()) {
            const auto& d = stmt->as<Directive>();
            if (d.hasIntegralTableSpec) {
                tableSpec = d.integralTableSpec;
                break;
            }
        }
    }

    if (!problem_.hasIntegral) {
        problem_.valid = false;
        problem_.errorMessage = "no INTEGRAL() equations found";
        return;
    }
    if (!problem_.valid) return;   // solve() reports problem_.errorMessage

    // 1. Build the program of the algebraic subsystem: the equations declaring a user state
    //    (`y = base + INTEGRAL(...)`) are removed (the integrator owns `y`), the equations that
    //    hold INTEGRAL calls inside a larger expression are replaced by their copy with the
    //    auxiliary states, and the non-variable integrands get an equation of their own.
    //    The reduced system then pins the integrator-owned variables (states + integration
    //    variable) with "driver" equations (v = <literal>): they make it square (otherwise the
    //    free states/time fail the analyzer's squareness gate) and let the integrator set these
    //    values each step by mutating the shared NumberLiteral.
    //
    //    The plain additive form is only a state of its own when its base is constant along the
    //    trajectory (it is evaluated once, at t0). A base that depends on the integration variable
    //    or on a state through the algebraic equations is detected on the reduced system and the
    //    equation is then handled with an auxiliary state, like any other form.
    std::set<int> forceAuxiliary;
    for (int attempt = 0; attempt < 2; ++attempt) {
        if (attempt == 1) problem_ = extractIntegralProblem(ir, analysis, &forceAuxiliary);
        if (!problem_.valid) return;
        problem_.tableSpec = tableSpec;

        baseProgram_ = Program{};
        baseProgram_.sourceFilename = program.sourceFilename;
        std::map<std::pair<const Expression*, const Expression*>, const RewrittenEquation*> rewritten;
        for (const auto& rw : problem_.rewrittenEquations)
            rewritten[{rw.originalLhs.get(), rw.originalRhs.get()}] = &rw;
        size_t rewrittenFound = 0, declarationsDropped = 0;
        for (const auto& stmt : program.statements) {
            if (stmt->is<Equation>()) {
                const auto& eq = stmt->as<Equation>();
                auto it = rewritten.find({eq.lhs.get(), eq.rhs.get()});
                if (it != rewritten.end()) {
                    auto copy = std::make_shared<Statement>(*stmt);
                    copy->as<Equation>().lhs = it->second->lhs;
                    copy->as<Equation>().rhs = it->second->rhs;
                    baseProgram_.statements.push_back(copy);
                    ++rewrittenFound;
                    continue;
                }
                if (containsIntegralCall(eq.rhs) || containsIntegralCall(eq.lhs)) {
                    ++declarationsDropped;   // declaration of a user state
                    continue;
                }
            }
            baseProgram_.statements.push_back(stmt);
        }
        if (rewrittenFound != problem_.rewrittenEquations.size() ||
            declarationsDropped != problem_.integralEquationIds.size()) {
            problem_.valid = false;
            problem_.errorMessage =
                "INTEGRAL() calls inside a DUPLICATE loop are not supported: write the equations "
                "one by one (see docs/integral_table.md §7.1).";
            return;
        }
        for (const auto& [name, expr] : problem_.integrandEquations)
            baseProgram_.statements.push_back(makeEquation(makeVariable(name), expr));
        for (const auto& st : problem_.states)
            if (!st.auxiliary) baseProgram_.statements.push_back(makeEquation(makeVariable(st.baseVar), st.baseExpr));

        std::vector<std::string> driven;
        for (const auto& st : problem_.states) driven.push_back(st.name);
        driven.push_back(problem_.integrationVar);
        march_ = buildReduced({}, driven);

        // A user state whose base depends on t or on a state is not a plain initial value.
        forceAuxiliary.clear();
        if (attempt == 0 && march_->analysis->success) {
            std::set<std::string, CaseInsensitiveLess> seeds(driven.begin(), driven.end());
            const auto dynamic = dependentVariables(*march_->ir, *march_->analysis, seeds);
            for (const auto& st : problem_.states)
                if (!st.auxiliary && dynamic.count(st.baseVar)) forceAuxiliary.insert(st.equationId);
        }
        if (forceAuxiliary.empty()) break;
    }

    // The blocks the march solves at every evaluation of the right-hand side: those that depend on the
    // integration variable or on a state (the driver blocks included), and the check equations that read
    // such a variable, verified at every evaluation. The others, the initial values of the states among
    // them, are solved once, before the march, and keep their values.
    if (problem_.valid && march_ && march_->analysis->success) {
        std::set<std::string, CaseInsensitiveLess> seeds;
        for (const auto& st : problem_.states) seeds.insert(st.name);
        seeds.insert(problem_.integrationVar);
        BlockSplit split = splitBlocks(*march_->ir, *march_->analysis,
                                       dependentVariables(*march_->ir, *march_->analysis, seeds));
        marchBlocks_ = std::move(split.dependent);
        initialBlocks_ = std::move(split.independent);

        // The outputs: from the last block to the first, those that nothing kept so far reads
        std::set<std::string, CaseInsensitiveLess> needed(problem_.internalNames.begin(), problem_.internalNames.end());
        needed.insert(seeds.begin(), seeds.end());
        for (const auto& st : problem_.states) needed.insert(st.integrandVar);
        std::vector<size_t> forRates;
        for (auto b = marchBlocks_.rbegin(); b != marchBlocks_.rend(); ++b) {
            const BlockEvaluator& block = march_->solver->getEvaluator().getBlock(*b);
            if (block.isExplicitAssignment() && !block.hasStringCallOutputs() && !needed.count(block.getVariables()[0])) {
                outputBlocks_.push_back(*b);
                continue;
            }
            forRates.push_back(*b);
            for (const int id : block.getEquationIds()) {
                const auto& reads = march_->ir->getEquations()[static_cast<size_t>(id)].variables;
                needed.insert(reads.begin(), reads.end());
            }
        }
        marchBlocks_.assign(forRates.rbegin(), forRates.rend());
        std::reverse(outputBlocks_.begin(), outputBlocks_.end());
    }
}

std::unique_ptr<IntegralSolver::ReducedSystem> IntegralSolver::buildReduced(
    const std::vector<StmtPtr>& extraStatements, const std::vector<std::string>& driven) const {
    auto sys = std::make_unique<ReducedSystem>();
    Program prog;
    prog.sourceFilename = baseProgram_.sourceFilename;
    prog.statements = baseProgram_.statements;
    for (const auto& st : extraStatements) prog.statements.push_back(st);
    for (const auto& name : driven) {
        ExprPtr lit = makeNumber(0.0);
        sys->drivers[name] = lit;
        prog.statements.push_back(makeEquation(makeVariable(name), lit));
    }

    // Build the reduced IR, run inference/initialisation on it, then copy the user's
    // guesses / loaded initials from the full IR.
    sys->ir = std::make_unique<IR>(IR::fromAST(prog));
    inferVariables(*sys->ir);
    initializeVariables(*sys->ir);
    for (const auto& [name, info] : sys->ir->getVariables()) {
        (void)info;
        if (const auto* full = fullIr_.getVariable(name)) {
            auto* mut = sys->ir->getVariableMutable(name);
            if (mut) {
                mut->guessValue = full->guessValue;
                mut->solutionValue = full->solutionValue;
                mut->lowerBound = full->lowerBound;
                mut->upperBound = full->upperBound;
            }
        }
    }

    // Structural analysis on the reduced (algebraic) system, and the algebraic solver
    // (reused at every time step).
    sys->analysis = std::make_unique<StructuralAnalysisResult>(StructuralAnalyzer::analyze(*sys->ir));
    sys->solver = std::make_unique<Solver>(*sys->ir, *sys->analysis, solverOpts_.coolpropConfig);
    if (lookupStore_) sys->solver->setLookupTableStore(lookupStore_);
    return sys;
}

// ============================================================================
// RHS evaluation and helpers
// ============================================================================

std::string IntegralSolver::inModelTerms(std::string message) const {
    const auto rename = [&](const std::string& internal, const std::string& text) {
        if (!problem_.isInternal(internal)) return;
        for (size_t at = 0; (at = message.find(internal, at)) != std::string::npos; at += text.size())
            message.replace(at, internal.size(), text);
    };
    // From the last call: the internal names of the first are the beginning of those of the 10th
    for (size_t k = problem_.states.size(); k-- > 0;) {
        const auto& st = problem_.states[k];
        const std::string of = st.tableName.empty() ? "INTEGRAL() number " + std::to_string(k + 1) : st.tableName;
        rename(st.baseVar, "initial value of " + of);
        rename(st.integrandVar, "integrand of " + of);
        rename(problem_.calls[k].loVar, "lower limit of " + of);
        rename(problem_.calls[k].hiVar, "upper limit of " + of);
        rename(problem_.calls[k].stepVar, "step of " + of);
        if (st.auxiliary) rename(st.name, "integral of " + of);
    }
    return message;
}

std::string IntegralSolver::atPoint(double t) const {
    std::ostringstream at;
    at << " at " << problem_.integrationVar << "=" << std::setprecision(12) << t;   // as a row of the table: 12346170
    return at.str();
}

void IntegralSolver::solveBlocks(ReducedSystem& sys, const std::vector<size_t>& blocks, const char* failure,
                                 std::optional<double> t, Solver::UndefinedValues* undefined) {
    std::string error;
    const SolverStatus status = sys.solver->solveBlocks(blocks, solverOpts_, &error, undefined);
    if (status == SolverStatus::Success) return;
    if (status == SolverStatus::Cancelled) throw InterruptedMarch(status, "Integration cancelled by user");
    error = failure + (t ? atPoint(*t) : "") + ": " + inModelTerms(error);
    if (status == SolverStatus::TimedOut) throw InterruptedMarch(status, error);
    // An unknown function or fluid is an error everywhere. A CALL ERROR may hold at this point only: a guard on a
    // trial value that the trajectory never takes. One that it does take stops the march at any step.
    if (isFatalEvaluationError(error) && error.find("CALL ERROR: ") == std::string::npos) throw std::runtime_error(error);
    throw RhsEvaluationError(error);
}

Eigen::VectorXd IntegralSolver::evaluateRHS(double t, const Eigen::VectorXd& y, long long& solves) {
    if (solved_ && solved_->t == t && solved_->y == y) return solved_->f;
    solved_.reset();
    for (int i = 0; i < y.size(); ++i)
        if (!std::isfinite(y(i)))
            throw RhsEvaluationError(inModelTerms(problem_.states[i].name) + " is not a finite number" + atPoint(t));

    // Pin the integrator-owned variables: update the driver equations' literals
    // (so the explicit driver blocks resolve to these values) and set them as
    // algebraic guesses so any block reading them as an external sees the same.
    setDriverValue(*march_, problem_.integrationVar, t);
    march_->solver->setGuess(problem_.integrationVar, t);
    for (int i = 0; i < static_cast<int>(problem_.states.size()); ++i) {
        setDriverValue(*march_, problem_.states[i].name, y(i));
        march_->solver->setGuess(problem_.states[i].name, y(i));
    }

    ++solves;
    try {
        solveBlocks(*march_, marchBlocks_, "Algebraic solve failed", t);
    } catch (const RhsEvaluationError&) {
        restoreWarmStart();
        throw;
    }

    // f_i = derivative of state i, read from the algebraic solution (finite: the algebraic solver refuses
    // any other value).
    const auto& state = march_->solver->getEvaluator().getAllVariables();
    Eigen::VectorXd f(static_cast<int>(problem_.states.size()));
    for (int i = 0; i < f.size(); ++i) {
        const auto& sv = problem_.states[i];
        auto it = state.find(sv.integrandVar);
        if (it == state.end())
            throw std::runtime_error("The integrand '" + sv.integrandVar + "' of INTEGRAL() is not "
                                     "a variable of the model (nothing defines it)");
        f(i) = it->second;
    }
    solved_ = SolvedPoint{t, y, f};
    return f;
}

void IntegralSolver::solveOutputs() {
    if (solved_->outputs) return;
    undefined_.clear();
    solveBlocks(*march_, outputBlocks_, "Algebraic solve failed", solved_->t, &undefined_);
    solved_->outputs = true;
}

void IntegralSolver::saveWarmStart() {
    warmStart_.clear();
    for (const auto& variable : march_->solver->getEvaluator().getAllVariables()) warmStart_.push_back(variable.second);
}

void IntegralSolver::restoreWarmStart() {
    if (warmStart_.empty()) return;
    auto value = warmStart_.begin();
    for (const auto& variable : march_->solver->getEvaluator().getAllVariables())
        march_->solver->setGuess(variable.first, *value++);
}

double IntegralSolver::readDerivative(int /*stateIndex*/) const {
    // Reserved for future streaming use; evaluation happens in evaluateRHS.
    return 0.0;
}

void IntegralSolver::setDriverValue(ReducedSystem& sys, const std::string& name, double value) {
    auto it = sys.drivers.find(name);
    if (it != sys.drivers.end() && it->second && it->second->is<NumberLiteral>())
        it->second->as<NumberLiteral>().value = value;
}

// ============================================================================
// Symbolic limits: solve the model at the initial point and read them
// ============================================================================

bool IntegralSolver::resolveSymbolicInterval(double& t0, double& tf, double& step,
                                             std::string& error, DiagnosticCollector& diag) {
    // Each limit / step is a variable defined by its expression, so the algebraic solver evaluates it like
    // any other equation (property calls, arrays, user functions...). t is defined by `t = <lower limit>`.
    std::vector<StmtPtr> extra;
    const auto& calls = problem_.calls;
    extra.push_back(makeEquation(makeVariable(problem_.integrationVar), makeVariable(calls[0].loVar)));
    for (const auto& c : calls) {
        extra.push_back(makeEquation(makeVariable(c.loVar), c.lowerExpr));
        extra.push_back(makeEquation(makeVariable(c.hiVar), c.upperExpr));
        if (c.stepExpr) extra.push_back(makeEquation(makeVariable(c.stepVar), c.stepExpr));
    }
    std::vector<std::string> driven;
    for (const auto& st : problem_.states) driven.push_back(st.name);
    auto sys = buildReduced(extra, driven);
    if (!sys->analysis->success) {
        error = "The algebraic equations of the model are not structurally solvable (" +
                sys->analysis->errorMessage + ")";
        return false;
    }

    // The limits and the step must not change along the trajectory: they cannot depend on the
    // integration variable or on a state (EES evaluates them once).
    std::set<std::string, CaseInsensitiveLess> seeds(driven.begin(), driven.end());
    seeds.insert(problem_.integrationVar);
    const auto dynamic = dependentVariables(*sys->ir, *sys->analysis, seeds);
    for (const auto& c : calls) {
        const struct { const std::string* var; const ExprPtr* expr; const char* what; } checks[] = {
            {&c.loVar, &c.lowerExpr, "lower limit"}, {&c.hiVar, &c.upperExpr, "upper limit"},
            {&c.stepVar, &c.stepExpr, "step"}};
        for (const auto& chk : checks) {
            if (chk.var->empty() || !dynamic.count(*chk.var)) continue;
            error = std::string("The ") + chk.what + " '" + astToString(*chk.expr) + "' of INTEGRAL() depends on the "
                    "integration variable '" + problem_.integrationVar + "' or on a state of the model: the "
                    "limits and the step must stay constant during the integration";
            return false;
        }
    }

    // The rest of the model, which depends on them, is not needed here
    solveBlocks(*sys, splitBlocks(*sys->ir, *sys->analysis, dynamic).independent,
                "Solving the model at the initial point to resolve the INTEGRAL limits failed");
    const auto& state = sys->solver->getEvaluator().getAllVariables();
    auto value = [&](const std::string& name, double& out) {
        auto it = state.find(name);
        if (it == state.end() || !std::isfinite(it->second)) return false;
        out = it->second;
        return true;
    };
    double lo0 = 0.0, hi0 = 0.0;
    if (!value(calls[0].loVar, lo0) || !value(calls[0].hiVar, hi0)) {
        error = "The limits of INTEGRAL() could not be evaluated (not finite)";
        return false;
    }
    t0 = lo0;
    tf = hi0;
    step = 0.0;
    bool stepTaken = false;
    for (const auto& c : calls) {
        double lo = 0.0, hi = 0.0;
        if (!value(c.loVar, lo) || !value(c.hiVar, hi)) {
            error = "The limits of INTEGRAL() could not be evaluated (not finite)";
            return false;
        }
        const double tolLo = 1e-9 * std::max(1.0, std::abs(lo0));
        const double tolHi = 1e-9 * std::max(1.0, std::abs(hi0));
        if (std::abs(lo - lo0) > tolLo || std::abs(hi - hi0) > tolHi) {
            error = "All INTEGRAL() calls must share the same [lo, hi] interval; found [" +
                    std::to_string(lo0) + ", " + std::to_string(hi0) + "] and [" +
                    std::to_string(lo) + ", " + std::to_string(hi) + "]";
            return false;
        }
        if (c.stepExpr) {
            double h = 0.0;
            if (!value(c.stepVar, h)) {
                error = "The step of INTEGRAL() could not be evaluated (not finite)";
                return false;
            }
            if (h < 0.0) {
                error = "INTEGRAL() step must be positive (0 = automatic step); got " + std::to_string(h);
                return false;
            }
            if (h > 0.0) {
                if (!stepTaken) { step = h; stepTaken = true; }
                else if (h != step)
                    diag.push(DiagnosticSeverity::Warning, "I002",
                              "INTEGRAL() calls use different steps (" + std::to_string(step) + " and " +
                              std::to_string(h) + "): the first explicit step is used for the whole integration",
                              "integral");
            }
        }
    }
    return true;
}

/// More rows than this over the integration interval is an output interval typed wrongly.
constexpr double kMaxTableRows = 1.0e6;

// ============================================================================
// Time-march loop
// ============================================================================

IntegralSolveResult IntegralSolver::solve(const IntegratorOptions& intOpt) {
    IntegralSolveResult result;
    result.problem = problem_;
    const bool fixedStepMethod =
        intOpt.method == IntegratorOptions::EulerExplicit ||
        intOpt.method == IntegratorOptions::EulerImplicit ||
        intOpt.method == IntegratorOptions::RK4;
    const bool explicitFixedStep = fixedStepMethod && intOpt.method != IntegratorOptions::EulerImplicit;
    result.method = methodToString(intOpt.method) + (intOpt.richardson && fixedStepMethod ? " + Richardson" : "");
    if (!problem_.valid || problem_.states.empty()) {
        result.errorMessage = problem_.errorMessage.empty()
                                  ? std::string("invalid IntegralProblem")
                                  : problem_.errorMessage;
        return result;
    }
    if (!march_ || !march_->analysis || !march_->analysis->success) {
        result.errorMessage = "Algebraic subsystem analysis failed";
        if (march_ && march_->analysis && !march_->analysis->errorMessage.empty())
            result.errorMessage += ": " + inModelTerms(march_->analysis->errorMessage);
        return result;
    }
    const auto fail = [&](const std::exception& e) {
        result.errorMessage = e.what();
        if (const auto* stop = dynamic_cast<const InterruptedMarch*>(&e)) result.status = stop->status;
        return result;
    };
    for (const auto& w : problem_.warnings)
        result.diagnostics.push(DiagnosticSeverity::Warning, "I002", w, "integral");

    // ---- Integration interval and step -------------------------------------
    // Constant limits and step (the common case) are folded at extraction; symbolic ones are
    // read from the model solved at the initial point.
    double t0 = problem_.lowerLimit;
    double tf = problem_.upperLimit;
    double modelStep = problem_.fixedStep;    // 5th INTEGRAL argument, 0 = automatic
    if (!problem_.limitsConstant || !problem_.stepConstant) {
        std::string error;
        try {
            if (!resolveSymbolicInterval(t0, tf, modelStep, error, result.diagnostics)) {
                result.errorMessage = error;
                return result;
            }
        } catch (const std::exception& e) {
            return fail(e);
        }
    }
    if (!(tf > t0)) {
        result.errorMessage = "Invalid integration interval [" + std::to_string(t0) + ", " +
                              std::to_string(tf) + "]: the upper limit must be greater than the lower limit";
        return result;
    }
    const double span = tf - t0;
    // Report the interval and step actually used (resolved when the limits are symbolic).
    result.problem.lowerLimit = t0;
    result.problem.upperLimit = tf;
    result.problem.fixedStep = modelStep;

    // Build the integrator (Richardson only for fixed-step methods).
    auto ig = wrapRichardson(createIntegrator(intOpt.method),
                             intOpt.richardson && fixedStepMethod);

    // Step size. An explicit step (5th INTEGRAL argument, else `integralFixedStep`) is honoured as
    // given: the number of steps follows from (hi - lo) / step and `integralMaxSteps` does not
    // apply. Without one, a fixed-step method takes exactly `integralMaxSteps` steps; RK45 and BDF
    // adapt (the step of the model is their first trial step) within a budget of attempted steps.
    const bool adaptive = (intOpt.method == IntegratorOptions::RK45 || intOpt.method == IntegratorOptions::BDF);
    const int maxSteps = std::max(1, intOpt.maxSteps);
    double h = 0.0;
    long long plannedSteps = 0;   // fixed-step methods; for the adaptive ones, the steps their budget counts
    if (!adaptive) {
        const double explicitStep = modelStep > 0.0 ? modelStep : intOpt.fixedStep;
        if (explicitStep > 0.0) {
            const double n = span / explicitStep;
            if (!(n < 2.0e9)) {
                result.errorMessage = "The integration step " + std::to_string(explicitStep) +
                                      " would need more than 2e9 steps over [" + std::to_string(t0) +
                                      ", " + std::to_string(tf) + "]";
                return result;
            }
            plannedSteps = std::max<long long>(1, static_cast<long long>(std::ceil(n - 1e-9)));
            h = explicitStep;
        } else {
            plannedSteps = maxSteps;
            h = span / static_cast<double>(maxSteps);
        }
    } else {
        h = (modelStep > 0.0) ? modelStep : std::min(span / 10.0, span);
        // The budget counts at least the steps of the step of the model: a model whose step takes more than
        // `integralMaxSteps` steps runs with an adaptive method as it does with a fixed-step one.
        const double modelSteps = modelStep > 0.0 ? std::min(std::ceil(span / modelStep - 1e-9), 5.0e8) : 0.0;
        plannedSteps = std::max<long long>(maxSteps, static_cast<long long>(modelSteps));
    }
    // The smallest step of an adaptive method: `integralMinStep` when given, else the resolution of the
    // integration variable at t (ten times the spacing of the doubles there, as scipy; around t = 0, where that
    // spacing vanishes, 1e-30 of the interval). A fraction of the interval such as 1e-9 is too much: the error
    // control passes a jump of the right-hand side at the lower limit, with a state that starts at 0, only with
    // a first step of about absTol / jump (below 1e-9 s for the 50 000 s of examples/ice_storage_tank).
    const auto minStepAt = [&](double tt) {
        if (intOpt.minStep > 0.0) return intOpt.minStep;
        const double a = std::abs(tt);
        return std::max(10.0 * (std::nextafter(a, std::numeric_limits<double>::infinity()) - a), span * 1e-30);
    };
    const double hMax = intOpt.maxStep > 0.0 ? intOpt.maxStep : span;
    const double tolT = 1e-9 * span;   // what is left of the interval below this is not a step

    // ---- Set up the table --------------------------------------------------
    // Column names are matched to the model's variables without regard to case (EES names are
    // case-insensitive); the header uses the spelling of the model.
    auto canonical = [&](const std::string& name, bool& known) {
        const auto& vars = fullIr_.getVariables();
        auto it = vars.find(name);
        known = it != vars.end();
        return known ? it->first : name;
    };
    IntegralTableSpec spec = problem_.tableSpec.isPresent() ? problem_.tableSpec
                                                            : IntegralTableSpec{};
    std::vector<std::string> wanted;
    if (!spec.isPresent()) {
        spec.integrationVar = problem_.integrationVar;
        wanted.push_back(problem_.integrationVar);
        for (const auto& s : problem_.states)
            if (!s.tableName.empty()) wanted.push_back(s.tableName);
        for (const auto& d : problem_.derivativeNames)
            if (!problem_.isInternal(d)) wanted.push_back(d);
    } else if (spec.columns.empty()) {
        wanted.push_back(problem_.integrationVar);
    } else {
        wanted = spec.columns;
    }
    std::vector<std::string> columns;
    {
        std::set<std::string, CaseInsensitiveLess> seen;
        for (size_t i = 0; i < wanted.size(); ++i) {
            bool known = false;
            std::string name = canonical(wanted[i], known);
            if (i == 0 && !known) known = true;   // the integration variable column is always filled
            if (!seen.insert(name).second) {
                if (problem_.tableSpec.isPresent())
                    result.diagnostics.push(DiagnosticSeverity::Warning, "I001",
                                            "$IntegralTable: '" + wanted[i] + "' is listed twice; "
                                            "the second column is ignored", "integral");
                continue;
            }
            if (!known)
                result.diagnostics.push(DiagnosticSeverity::Warning, "I001",
                                        "$IntegralTable: '" + wanted[i] + "' is not a variable of the model; "
                                        "its column stays empty", "integral");
            columns.push_back(name);
        }
        if (problem_.tableSpec.isPresent() && !columns.empty() &&
            toLowerCopy(columns[0]) != toLowerCopy(problem_.integrationVar))
            result.diagnostics.push(DiagnosticSeverity::Warning, "I001",
                                    "$IntegralTable: the first name '" + columns[0] + "' is not the integration "
                                    "variable '" + problem_.integrationVar + "' of the INTEGRAL() calls; its column "
                                    "holds the integration variable", "integral");
    }
    result.table = IntegralTable(problem_.integrationVar);
    result.table.setColumns(columns);

    const auto& state = march_->solver->getEvaluator().getAllVariables();   // follows the last point solved

    // Values of every tabulated column at (t, yCur): the algebraic subsystem is evaluated there so
    // states, derivatives and algebraic variables are consistent at this point. Throws when it cannot be
    // solved there: the variables would be those of another time. An output without a value there (0/0) is left out.
    struct EmptyCells { double firstT; std::string reason; bool others = false; };
    std::map<std::string, EmptyCells> emptyCells;
    auto evalRow = [&](double t, const Eigen::VectorXd& yCur) {
        (void)evaluateRHS(t, yCur, result.rowEvaluations);
        solveOutputs();
        // The integration variable and the states as the integrator holds them, the others from the state
        std::map<std::string, double> vals;
        for (const auto& col : result.table.columns()) {
            if (eesCompareFolded(col, problem_.integrationVar) == 0) {
                vals[col] = t;
                continue;
            }
            bool isState = false;
            for (int i = 0; i < static_cast<int>(problem_.states.size()) && !isState; ++i) {
                if (eesCompareFolded(col, problem_.states[i].name) == 0) {
                    vals[col] = yCur(i);
                    isState = true;
                }
            }
            if (isState) continue;
            if (const auto none = undefined_.find(col); none != undefined_.end()) {
                const auto [cells, first] = emptyCells.try_emplace(col, EmptyCells{t, inModelTerms(none->second)});
                if (!first) cells->second.others = true;
                continue;
            }
            auto it = state.find(col);
            if (it != state.end()) vals[col] = it->second;
        }
        return vals;
    };

    // ---- Initial point -----------------------------------------------------
    // First what depends neither on t nor on a state, the initial values of the states included, then the rest
    // at these values, with the first row: nothing is solved at a guess of the states.
    Eigen::VectorXd y = Eigen::VectorXd::Zero(static_cast<int>(problem_.states.size()));   // auxiliary states start at 0
    std::optional<std::map<std::string, double>> rowAtT;   // row at the start of the step, while known
    solved_.reset();
    warmStart_.clear();
    try {
        solveBlocks(*march_, initialBlocks_, "Initial algebraic solve failed");
        for (int i = 0; i < y.size(); ++i)
            if (!problem_.states[i].auxiliary) y(i) = state.at(problem_.states[i].baseVar);
        rowAtT = evalRow(t0, y);
    } catch (const std::exception& e) {
        return fail(e);
    }
    result.table.appendRow(t0, *rowAtT);

    // Output interval: `:n` of the directive (a number, or a variable holding a constant), else the
    // configuration key `integralOutputInterval`; 0 = a row at every step.
    double outInterval = solverOpts_.integralOutputInterval;
    std::string intervalSource = "integralOutputInterval";
    bool fromDirective = false;
    if (spec.hasOutputInterval) {
        outInterval = spec.outputInterval;
        intervalSource = "$IntegralTable: the output interval";
        fromDirective = true;
    } else if (!spec.outputIntervalVar.empty()) {
        auto it = state.find(spec.outputIntervalVar);
        if (it != state.end() && std::isfinite(it->second)) {
            outInterval = it->second;
            intervalSource = "$IntegralTable: the output interval '" + spec.outputIntervalVar + "'";
            fromDirective = true;
        } else {
            outInterval = 0.0;
            result.diagnostics.push(DiagnosticSeverity::Warning, "I001",
                                    "$IntegralTable: the output interval '" + spec.outputIntervalVar +
                                    "' is not a variable of the model with a finite value; "
                                    "a row is written at every step", "integral");
        }
    }
    if (!std::isfinite(outInterval) || outInterval < 0.0 || (fromDirective && outInterval == 0.0)) {
        result.errorMessage = intervalSource + " must be " + (fromDirective ? "positive" : "zero (every step) or positive") +
                              "; got " + std::to_string(outInterval);
        return result;
    }
    if (outInterval > 0.0 && span / outInterval > kMaxTableRows) {
        result.errorMessage = intervalSource + " " + std::to_string(outInterval) + " would write more than " +
                              std::to_string(static_cast<long long>(kMaxTableRows)) + " rows over [" +
                              std::to_string(t0) + ", " + std::to_string(tf) + "]";
        return result;
    }

    // ---- March -------------------------------------------------------------
    double t = t0;
    // Rows at t0 + k*outInterval, independent of the steps (EES): a row between two steps is
    // interpolated linearly between the rows of the steps around it (`bracket`, two rows).
    long long nextRow = 1;
    IntegralTable bracket(problem_.integrationVar);
    bracket.setColumns(columns);
    RHSFunction rhs = [&](double tt, const Eigen::VectorXd& yy) {
        return evaluateRHS(tt, yy, result.rhsEvaluations);
    };
    // Fixed-step methods take exactly `plannedSteps` steps. An adaptive method may reject steps: its
    // budget is 4 attempted (accepted + rejected) steps for each of its `plannedSteps`.
    const long long maxAttempts = adaptive ? 4LL * plannedSteps : plannedSteps;
    long long attempts = 0;

    try {
        while (t < tf - tolT && attempts < maxAttempts) {
            ++attempts;
            const double hMin = minStepAt(t);
            const bool atMinimum = std::min(h, tf - t) <= hMin;   // before the rounding that landing on tf adds
            double hTry = h;
            if (t + hTry >= tf - tolT) hTry = tf - t;  // land exactly on tf
            if (t + hTry == t) {
                std::ostringstream what;
                what << "The step " << hTry << " is below the resolution of " << problem_.integrationVar << atPoint(t)
                     << ": the integration cannot advance";
                throw std::runtime_error(what.str());
            }
            const double tPrev = t;
            const Eigen::VectorXd yPrev = y;
            if (!explicitFixedStep) saveWarmStart();

            StepResult sr = ig->step(t, y, rhs, hTry, intOpt);
            if (!sr.accepted) {
                ++result.rejectedSteps;
                double hn = sr.nextStep > 0.0 ? sr.nextStep : hTry * 0.5;
                h = std::min(hMax, std::max(hMin, hn));
                if (atMinimum) {   // the minimum step itself was tried
                    std::ostringstream what;
                    what << "Step size dropped below minimum (" << hMin << ")" << atPoint(t);
                    what << ": the last step was rejected because ";
                    if (sr.rejectReason.empty())
                        what << "its local error is " << sr.errorEstimate << " times the tolerance (integralRelTol, integralAbsTol)";
                    else
                        what << sr.rejectReason;
                    // An implicit iteration that fails however short the step: a right-hand side that jumps with a
                    // state has no implicit solution on the switch (e.g. the intake of examples/engine_weibe_cycle)
                    if (sr.rejectReason.rfind("the Newton", 0) == 0 && intOpt.method == IntegratorOptions::BDF)
                        what << ". With an implicit method this happens where the right-hand side jumps with a state "
                                "(an IF on a state variable): the implicit step may have no solution, however short. "
                                "RK4 steps across such a switch (RK45 too, with a large integralMaxSteps)";
                    throw std::runtime_error(what.str());
                }
                continue;
            }

            y = sr.yNew;
            t += sr.stepTaken;
            if (t >= tf - tolT) t = tf;   // what is left of the interval is rounding
            ++result.totalSteps;
            result.acceptedStepSizes.push_back(sr.stepTaken);
            if (adaptive) {
                double hn = sr.nextStep > 0.0 ? sr.nextStep : hTry;
                h = std::min(hMax, std::max(minStepAt(t), hn));
            }

            // Rows of this step: at every step (no interval), else the output times it reached
            // (a time on the step's end is that row; the final point is always a row).
            const bool isLast = (t >= tf);
            bool onStep = isLast || outInterval <= 0.0;
            std::vector<double> between;   // output times strictly inside (tPrev, t)
            while (outInterval > 0.0) {
                const double tOut = t0 + static_cast<double>(nextRow) * outInterval;
                if (tOut >= tf - tolT || tOut > t + tolT) break;
                if (tOut >= t - tolT) onStep = true;
                else between.push_back(tOut);
                ++nextRow;
            }
            if (between.empty() && !onStep) {
                rowAtT.reset();   // no row at this step: the next step evaluates its own start
            } else if (between.empty()) {
                rowAtT = evalRow(t, y);
                result.table.appendRow(t, *rowAtT);
            } else if (Eigen::VectorXd yOut; ig->denseOutput(between.front(), yOut)) {
                // The method's interpolant gives the states at each output time: the row is solved there
                for (double tOut : between) {
                    ig->denseOutput(tOut, yOut);
                    result.table.appendRow(tOut, evalRow(tOut, yOut));
                }
                if (onStep) {
                    rowAtT = evalRow(t, y);
                    result.table.appendRow(t, *rowAtT);
                } else {
                    rowAtT.reset();
                }
            } else {
                const auto rowPrev = rowAtT ? *rowAtT : evalRow(tPrev, yPrev);
                rowAtT = evalRow(t, y);
                bracket.clear();
                bracket.appendRow(tPrev, rowPrev);
                bracket.appendRow(t, *rowAtT);
                for (double tOut : between) {
                    std::map<std::string, double> vals;
                    for (const auto& col : columns) vals[col] = bracket.interpolate(col, tOut);
                    result.table.appendRow(tOut, vals);
                }
                if (onStep) result.table.appendRow(t, *rowAtT);
            }
        }
    } catch (const std::exception& e) {
        fail(e);
        // An explicit method beyond its stability limit makes the states grow until an algebraic solve fails
        if (dynamic_cast<const RhsEvaluationError*>(&e) && explicitFixedStep) {
            std::ostringstream hint;
            hint << "\nThe step h = " << h << " may be too large for " << methodToString(intOpt.method)
                 << ": an explicit method with a fixed step is unstable above a limit set by the fastest dynamics of the "
                    "model, and the states then diverge. Reduce the step of INTEGRAL() (or integralFixedStep), or use "
                    "RK45 (adaptive step) or EulerImplicit";
            result.errorMessage += hint.str();
        }
    }
    result.jacobianEvaluations = ig->jacobianEvaluations();
    for (const auto& [name, cells] : emptyCells) {
        std::ostringstream text;
        text << name << " has no value" << atPoint(cells.firstT) << (cells.others ? " and at other rows" : "")
             << ", its cell is empty in the integral table: " << cells.reason;
        result.diagnostics.push(DiagnosticSeverity::Warning, "I003", text.str(), "integral");
    }
    if (!result.errorMessage.empty()) return result;   // the table holds the rows before the failure
    if (t < tf) {
        // Never report a truncated trajectory as a success.
        result.success = false;
        result.errorMessage =
            "The integration stopped at " + problem_.integrationVar + " = " + std::to_string(t) +
            " before reaching the upper limit " + std::to_string(tf) + ": the budget of " +
            std::to_string(maxAttempts) + " attempted steps (4 x " + std::to_string(plannedSteps) +
            ": integralMaxSteps, or the number of steps that the step of INTEGRAL() gives when it is larger) is "
            "exhausted. Increase integralMaxSteps, or loosen integralRelTol / integralAbsTol";
        return result;
    }
    if (!undefined_.empty()) {   // the last row is the solution of the model
        const auto cause = std::find_if(undefined_.begin(), undefined_.end(), [&](const auto& u) {   // not one that reads another
            return u.second.rfind(u.first, 0) == 0;
        });
        result.errorMessage = "The model has no solution" + atPoint(t) + ": " +
                              inModelTerms((cause == undefined_.end() ? undefined_.begin() : cause)->second);
        result.status = SolverStatus::EvaluationError;
        return result;
    }
    result.success = true;
    // Expose the final-step algebraic state (states + derivatives + algebraic
    // variables at t = tf) for downstream code (solution check, debug, .sol).
    // The internal variables of the INTEGRAL extraction (auxiliary states, integrand
    // definitions) are not part of the model: they are not reported.
    // (the last row evaluation solved the system at the upper limit: the state holds that point)
    result.algebraicResult.success = true;
    result.status = result.algebraicResult.status = SolverStatus::Success;
    result.algebraicResult.variables = march_->solver->getEvaluator().getAllVariables();
    result.algebraicResult.stringVariables = march_->solver->getEvaluator().getAllStringVariables();
    for (const auto& name : problem_.internalNames)
        result.algebraicResult.variables.erase(name);
    return result;
}

}  // namespace coolsolve
