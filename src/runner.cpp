#include "coolsolve/runner.h"
#include "coolsolve/physical_bounds.h"
#include "coolsolve/latex_report.h"
#include "coolsolve/variable_inference.h"
#include "coolsolve/evaluator.h" // For getProfilingStatsString
#include "coolsolve/lookup_table.h"
#include "coolsolve/solver_common.h"   // residualWeight: the weights of the convergence test
#include "coolsolve/integral/integral_problem.h"  // hasIntegral
#include <algorithm>
#include <cmath>
#include <fstream>
#include <sstream>
#include <filesystem>
#include <iomanip>
#include <iostream>
#include <chrono>

namespace fs = std::filesystem;

namespace coolsolve {

namespace {
/// Build integrator options from the algebraic `SolverOptions`' `integral*`
/// fields. `integralMethod` is parsed case-insensitively (falls back to RK4).
IntegratorOptions makeIntegratorOptions(const SolverOptions& options) {
    IntegratorOptions opt;
    if (!parseIntegralMethod(options.integralMethod, opt.method))
        opt.method = IntegratorOptions::RK4;
    opt.fixedStep = options.integralFixedStep;
    opt.maxSteps  = options.integralMaxSteps;
    opt.relTol    = options.integralRelTol;
    opt.absTol    = options.integralAbsTol;
    opt.minStep   = options.integralMinStep;
    opt.maxStep   = options.integralMaxStep;
    opt.richardson= options.integralRichardson;
    return opt;
}
}  // namespace

void addIncludedLookupTables(LookupTableStore& store, const ParseResult& parse, DiagnosticCollector* diags) {
    if (parse.includes.empty()) return;
    std::map<std::string, std::string, CaseInsensitiveLess> origin;   // table name -> who provides it
    for (const auto& name : store.names()) origin.emplace(name, "the model");
    for (const auto& inc : parse.includes) {
        const std::string from = inc.source.describe();
        for (const auto& [name, csv] : inc.source.tables) {
            const auto [it, isNew] = origin.emplace(name, from);
            if (!isNew) {
                if (diags && it->second != from)
                    diags->push(DiagnosticSeverity::Warning, "L002",
                                "Lookup table '" + name + "' of " + from + " is not loaded: " + it->second +
                                " has a table of that name", "lookup_table", inc.line, 0);
                continue;
            }
            try {
                store.add(LookupTable::fromCSV(name, csv));
            } catch (const std::exception& e) {
                if (diags)
                    diags->push(DiagnosticSeverity::Warning, "L001",
                                "Failed to parse lookup table '" + name + "' of " + from + ": " + e.what(),
                                "lookup_table", inc.line, 0);
            }
        }
    }
}

CoolSolveRunner::CoolSolveRunner(const std::string& inputFile)
    : inputFile_(inputFile) {}

bool CoolSolveRunner::run(const SolverOptions& options, bool enableTracing) {
    solverOptions_ = options;
    resetCoolPropUnitHints();

    auto pipeline_start = std::chrono::high_resolution_clock::now();
    
    // 1. Parse
    auto t1 = std::chrono::high_resolution_clock::now();
    EESParser parser;
    if (includeResolver_) parser.setIncludeResolver(includeResolver_);
    parseResult_ = parser.parseFile(inputFile_);
    auto t2 = std::chrono::high_resolution_clock::now();
    timing_.parse_time_ms = std::chrono::duration<double, std::milli>(t2 - t1).count();
    
    auto parseFailed = [&]() {
        // Build a descriptive error message from parse errors
        std::ostringstream errMsg;
        errMsg << "Parse failed:";
        for (const auto& err : parseResult_.errors) {
            errMsg << "\n  Line " << err.line << ": " << err.message;
        }
        solveResult_.success = false;
        solveResult_.status = SolverStatus::ParseFailed;
        solveResult_.errorMessage = errMsg.str();
        solveResult_.detailedError = errMsg.str();
        diagnostics_.merge(parseResult_.diagnostics);
        return false;
    };
    if (!parseResult_.success) return parseFailed();

    // 2. Build IR
    try {
        t1 = std::chrono::high_resolution_clock::now();
        ir_ = std::make_unique<IR>(IR::fromAST(parseResult_.program));
        t2 = std::chrono::high_resolution_clock::now();
        timing_.ir_time_ms = std::chrono::duration<double, std::milli>(t2 - t1).count();
        // Pay the CoolProp first-call cost (loading its fluid library, about 0.45 s) up front so that the
        // later timings (variable inference first) are not distorted by it, and only for a model that
        // calls CoolProp: the others never load the library.
        if (callsPropertyFunctions(*ir_)) timing_.coolprop_warmup_time_ms = warmupCoolProp();
    } catch (const ModelError& e) {
        // A model the IR cannot build (a DUPLICATE bound that is not an integer in one of the copies of a
        // nested loop) is reported like a parse error: every caller then shows the message.
        parseResult_.success = false;
        parseResult_.errors.push_back({e.line, 0, e.what(), ""});
        return parseFailed();
    } catch (...) {
        return false;
    }

    // 3. Infer & Initialize Variables
    try {
        t1 = std::chrono::high_resolution_clock::now();
        inferVariables(*ir_);
        initializeVariables(*ir_);
        t2 = std::chrono::high_resolution_clock::now();
        timing_.infer_time_ms = std::chrono::duration<double, std::milli>(t2 - t1).count();
    } catch (...) {
        // Warning?
    }

    // 4. Structural Analysis
    try {
        t1 = std::chrono::high_resolution_clock::now();
        analysisResult_ = StructuralAnalyzer::analyze(*ir_);
        t2 = std::chrono::high_resolution_clock::now();
        timing_.analysis_time_ms = std::chrono::duration<double, std::milli>(t2 - t1).count();
    } catch (...) {
        return false;
    }

    // Detect an equation-based dynamic (INTEGRAL) model. Such models are
    // intentionally non-square algebraically (the integration variable and the
    // states are free), so `analysisResult_` may report success=false; the
    // IntegralSolver builds its own reduced (square) analysis internally.
    integralModel_ = hasIntegral(*ir_);
    if (!integralModel_ && !analysisResult_.success) return false;

    // 5. Solve
    try {
        // Load initials if present BEFORE constructing the solver.
        fs::path initialsPath = fs::path(inputFile_);
        initialsPath.replace_extension(".initials");
        if (fs::exists(initialsPath)) {
            ir_->loadInitialsFromFile(initialsPath.string());
        }

        // Load lookup tables: use a pre-supplied store (server mode) or
        // auto-load the companion CSV named <modelStem>.csv (CLI mode).
        fs::path inputDir = fs::path(inputFile_).parent_path();
        if (!lookupTableStorePreloaded_) {
            lookupTableStore_ = loadLookupTableForModel(inputFile_, &diagnostics_);
        }
        addIncludedLookupTables(lookupTableStore_, parseResult_, &diagnostics_);

        t1 = std::chrono::high_resolution_clock::now();
        SolverOptions solveOptions = options;
        solveOptions.startClock();   // timeoutSeconds: the budget of the whole solve, from here

        if (integralModel_) {
            // ----- Dynamic (INTEGRAL) path -----
            IntegralSolver isolver(parseResult_.program, *ir_, analysisResult_, solveOptions,
                                   &lookupTableStore_);
            integralResult_ = isolver.solve(makeIntegratorOptions(solveOptions));
            // Map the integral result onto solveResult_ so the existing
            // debug/JSON/.sol downstream code keeps working unchanged.
            solveResult_.success = integralResult_.success;
            solveResult_.status = integralResult_.success ? SolverStatus::Success : integralResult_.status;
            solveResult_.errorMessage = integralResult_.errorMessage;
            solveResult_.detailedError = integralResult_.errorMessage;
            solveResult_.variables = integralResult_.algebraicResult.variables;
            solveResult_.stringVariables = integralResult_.algebraicResult.stringVariables;
            solveResult_.totalIterations = integralResult_.totalSteps;
            solveResult_.diagnostics = integralResult_.diagnostics;
        } else {
            // ----- Algebraic path (unchanged) -----
            Solver solver(*ir_, analysisResult_, options.coolpropConfig);
            solver.setLookupTableStore(&lookupTableStore_);
            solveResult_ = solver.solve(solveOptions, enableTracing);
        }
        if (solveResult_.success)
            checkResult_ = verifySolution(*ir_, solveResult_, options.coolpropConfig, &lookupTableStore_, integralModel_);

        t2 = std::chrono::high_resolution_clock::now();
        timing_.solve_time_ms = std::chrono::duration<double, std::milli>(t2 - t1).count();
    } catch (...) {
        return false;
    }

    auto pipeline_end = std::chrono::high_resolution_clock::now();
    timing_.total_time_ms = std::chrono::duration<double, std::milli>(pipeline_end - pipeline_start).count();
    
    // Aggregate diagnostics from all phases
    diagnostics_.merge(parseResult_.diagnostics);
    diagnostics_.merge(analysisResult_.diagnostics);
    diagnostics_.merge(solveResult_.diagnostics);
    for (const auto& br : solveResult_.blockResults) {
        diagnostics_.merge(br.diagnostics);
    }
    
    return solveResult_.success;
}

SolutionCheckResult verifySolution(const IR& ir, SolveResult& result, const CoolPropConfig& config,
                                   const LookupTableStore* tables, bool dynamic) {
    SolutionCheckResult check = checkSolution(ir, result.variables, result.stringVariables, config, 1e-3, tables);
    if (check.allSatisfied) {
        if (dynamic) return check;
        // A root of every equation can still be no solution of the problem
        const PhysicalBounds bounds(ir);
        for (const auto& [name, value] : result.variables)
            if (const std::string what = bounds.violation(name, value); !what.empty())
                result.diagnostics.push(DiagnosticSeverity::Warning, "W003",
                    what + " — every equation is met, but the root is not physical: change the guess values, or use Try Harder", "solver");
        return check;
    }
    result.diagnostics.merge(check.diagnostics);
    result.success = false;
    if (!check.fatalError.empty()) {   // a CALL ERROR of the model at its solution
        result.status = SolverStatus::EvaluationError;
        result.errorMessage = check.fatalError;
    } else {
        // The cause: a property call that fails at the solution, else the equation that is the farthest from being met
        result.status = SolverStatus::CheckFailed;
        std::ostringstream message;
        message << "Solution verification failed: ";
        const auto& items = check.diagnostics.items();
        const auto error = std::find_if(items.begin(), items.end(), [](const Diagnostic& d) { return d.severity == DiagnosticSeverity::Error; });
        if (error != items.end()) {
            message << error->message;
        } else {
            message << check.violatedCount << " of " << check.totalEquations << " equations not met by the values found";
            const auto worst = std::max_element(check.checks.begin(), check.checks.end(),
                [](const EquationCheckResult& l, const EquationCheckResult& r) { return !l.satisfied < !r.satisfied || (l.satisfied == r.satisfied && l.relativeError < r.relativeError); });
            if (worst != check.checks.end()) message << ": " << worst->originalText << " (left " << worst->lhsValue << ", right " << worst->rhsValue << ")";
        }
        result.errorMessage = message.str();
    }
    result.detailedError = result.errorMessage;
    return check;
}

int CoolSolveRunner::loadInitials(const std::string& initialsPath) {
    if (ir_) {
        return ir_->loadInitialsFromFile(initialsPath);
    }
    return 0;
}

// Helper to write string to file
static void writeFile(const fs::path& path, const std::string& content) {
    std::ofstream file(path);
    if (file.is_open()) {
        file << content;
    }
}

void CoolSolveRunner::setEndOfSolveState(SystemEvaluator& eval) const {
    if (solveResult_.variables.empty()) {   // not solved (parse or analysis failure)
        eval.initializeFromGuesses();
        return;
    }
    for (const auto& [n, v] : solveResult_.variables) eval.setVariableValue(n, v);
    for (const auto& [n, v] : solveResult_.stringVariables) eval.setStringVariableValue(n, v);
    if (solveResult_.success || solveResult_.blockResults.empty() || solveResult_.blockResults.back().success) return;
    // the block that failed: the last iterate of its solver, when its trace holds one of the size of the block
    const size_t failed = solveResult_.blockResults.back().id;
    if (failed >= analysisResult_.blocks.size() || failed >= solveResult_.blockTraces.size()) return;
    const auto& vars = analysisResult_.blocks[failed].variables;
    const auto& iterations = solveResult_.blockTraces[failed].iterations;
    if (iterations.empty() || iterations.back().x.size() != vars.size()) return;
    for (size_t j = 0; j < vars.size(); ++j) eval.setVariableValue(vars[j], iterations.back().x[j]);
}

std::string CoolSolveRunner::finalResidualsReport(size_t blockIdx) const {
    const auto& block = analysisResult_.blocks[blockIdx];
    const auto& equations = ir_->getEquations();
    const SolverTrace* trace = blockIdx < solveResult_.blockTraces.size() ? &solveResult_.blockTraces[blockIdx] : nullptr;
    const bool lastIterate = trace && !trace->iterations.empty() && trace->iterations.back().x.size() == block.variables.size();
    const double tolerance = solverOptions_.tolerance;

    std::ostringstream md;
    md << "# Final residuals of the block that did not converge\n\n";
    md << "Every equation of block " << blockIdx << " (" << block.equationIds.size() << " equations), evaluated ";
    if (lastIterate)
        md << "at the last iterate of its solver (iteration " << trace->iterations.back().iter << " of "
           << (trace->solverType.empty() ? std::string("the solver") : trace->solverType) << ")";
    else
        md << "at the values the variables held when the solve stopped (the trace of the block holds no iterate of its size)";
    md << ", the blocks before it at their solution. The convergence test of the solvers weights each residual F by the "
          "scale S of its equation (the magnitudes of its terms; `residualWeight` in `solver_common.h`): the block "
          "converges when every rho = |F| / w is below the tolerance (" << std::scientific << std::setprecision(1)
       << tolerance << "). The equations are listed worst first: those that are not met are where to look (a unit, a "
          "sign, an equation that its variable cannot satisfy, a starting point too far).\n\n";
    if (!solveResult_.blockResults.empty()) {
        const auto& br = solveResult_.blockResults.back();
        md << "**Status:** " << statusToString(br.status);
        if (!br.solverAttempts.empty()) {
            md << " (";
            for (size_t i = 0; i < br.solverAttempts.size(); ++i)
                md << (i ? " -> " : "") << strategyToString(br.solverAttempts[i].strategy) << " "
                   << statusToString(br.solverAttempts[i].status);
            md << ")";
        }
        md << "\n\n";
    }

    SystemEvaluator eval(*ir_, analysisResult_, solverOptions_.coolpropConfig);
    eval.setLookupTableStore(&lookupTableStore_);
    setEndOfSolveState(eval);
    EvaluationResult result;
    try {
        result = eval.evaluateBlock(blockIdx, true);
    } catch (const std::exception& e) {
        md << "The block cannot be evaluated at that point: `" << markdownTableCell(e.what()) << "`\n";
        return md.str();
    }
    const size_t n = result.residuals.size();
    if (n != block.equationIds.size()) {
        md << "The evaluation gives " << n << " residuals for " << block.equationIds.size() << " equations: nothing to list.\n";
        return md.str();
    }
    const bool scaled = result.scale.size() == n;
    const double blockScale = scaled ? blockResidualScale(result.scale) : 0.0;
    std::vector<double> rho(n);
    size_t unmet = 0;
    for (size_t i = 0; i < n; ++i) {
        // the weighted residual of the convergence tests (weightedResidual, solver_common.h)
        rho[i] = scaled ? weightedResidual(result.residuals[i], result.scale[i], blockScale) : std::abs(result.residuals[i]);
        if (!(rho[i] < tolerance)) ++unmet;   // NaN counts as not met
    }
    std::vector<size_t> order(n);
    for (size_t i = 0; i < n; ++i) order[i] = i;
    // worst first; a non-finite residual before every finite one; ties in the order of the block (deterministic)
    std::stable_sort(order.begin(), order.end(), [&](size_t a, size_t b) {
        const bool fa = std::isfinite(rho[a]), fb = std::isfinite(rho[b]);
        if (fa != fb) return !fa;
        return fa && rho[a] > rho[b];
    });

    md << "**Equations not met:** " << unmet << " of " << n << "; largest rho " << std::scientific << std::setprecision(3)
       << (n ? rho[order[0]] : 0.0) << ".\n\n";
    constexpr size_t kMaxRows = 100;
    const size_t rows = std::min(n, std::min(kMaxRows, std::max<size_t>(unmet, 10)));
    md << "## Equations, worst first\n\n";
    md << "| # | Eq | Line | Equation | Variable | Residual F | Scale S | rho | Met |\n";
    md << "|---|---|---|---|---|---|---|---|---|\n";
    for (size_t k = 0; k < rows; ++k) {
        const size_t i = order[k];
        const int eqId = block.equationIds[i];
        const EquationInfo* eq = eqId >= 0 && eqId < static_cast<int>(equations.size()) ? &equations[eqId] : nullptr;
        md << "| " << k + 1 << " | " << eqId << " | " << (eq ? std::to_string(eq->sourceLine) : "?") << " | `"
           << (eq ? markdownTableCell(eq->originalText) : std::string("?")) << "` | `"
           << (eq ? markdownTableCell(eq->outputVariable) : std::string("?")) << "` | " << std::scientific
           << std::setprecision(6) << result.residuals[i] << " | ";
        if (scaled) md << result.scale[i]; else md << "-";
        md << " | " << std::setprecision(3) << rho[i] << " | " << (rho[i] < tolerance ? "yes" : "**no**") << " |\n";
    }
    if (rows < n)
        md << "\n" << n - rows << " more equation" << (n - rows == 1 ? "" : "s") << " not listed ("
           << (unmet > rows ? unmet - rows : 0) << " of them not met).\n";

    md << "\n## Variables of the block\n\n";
    md << "Their values at that point, the change of the last iteration of the solver and the guess: a variable still at its "
          "guess after many iterations, or one far from the range it should have, is a lead.\n\n";
    md << "| Variable | Value | Last change | Guess |\n|---|---|---|---|\n";
    const bool change = lastIterate && trace->iterations.size() >= 2 &&
                        trace->iterations[trace->iterations.size() - 2].x.size() == block.variables.size();
    const size_t vrows = std::min(block.variables.size(), kMaxRows);
    for (size_t j = 0; j < vrows; ++j) {
        const std::string& name = block.variables[j];
        md << "| `" << markdownTableCell(name) << "` | " << std::scientific << std::setprecision(6) << eval.getVariableValue(name)
           << " | ";
        if (change)
            md << trace->iterations.back().x[j] - trace->iterations[trace->iterations.size() - 2].x[j];
        else
            md << "-";
        md << " | ";
        const VariableInfo* info = ir_->getVariable(name);
        if (info && info->guessValue) md << *info->guessValue; else md << "-";
        md << " |\n";
    }
    if (vrows < block.variables.size())
        md << "\n" << block.variables.size() - vrows << " more variables not listed.\n";
    return md.str();
}

void CoolSolveRunner::generateDebugOutput(const std::string& debugDirStr, const std::string& sourceCode) {
    fs::path debugDir(debugDirStr);
    try {
        fs::create_directories(debugDir);
    } catch (const std::exception& e) {
        std::cerr << "Error: Could not create debug directory '" << debugDirStr << "': " << e.what() << "\n";
        return;
    }
    
    // 1. Copy original source code
    writeFile(debugDir / "original.eescode", sourceCode);

    // 1b. Copy coolsolve.conf from source folder if present
    fs::path configInSource = fs::path(inputFile_).parent_path() / "coolsolve.conf";
    if (fs::exists(configInSource)) {
        try {
            fs::copy_file(configInSource, debugDir / "coolsolve.conf", fs::copy_options::overwrite_existing);
        } catch (const std::exception&) { /* ignore copy errors */ }
    }

    // 2. Generate model statistics
    std::ostringstream stats;
    stats << "# CoolSolve Analysis Report\n\n";
    stats << "**Input file:** " << inputFile_ << "\n\n";
    
    auto now = std::chrono::system_clock::now();
    auto time = std::chrono::system_clock::to_time_t(now);
    stats << "**Generated:** " << std::ctime(&time) << "\n";
    
    stats << "## Model Statistics\n\n";
    stats << "| Metric | Value |\n";
    stats << "|--------|-------|\n";
    stats << "| Total lines | " << parseResult_.totalLines << " |\n";
    stats << "| Equations | " << parseResult_.equationCount << " |\n";
    stats << "| Comments | " << parseResult_.commentCount << " |\n";
    stats << "| Variables | " << ir_->getAlgebraicVariableCount() << " |\n";
    stats << "| System square | " << (ir_->isSquare() ? "Yes" : "No") << " |\n";
    stats << "| Total blocks | " << analysisResult_.totalBlocks << " |\n";
    stats << "| Largest block | " << analysisResult_.largestBlockSize << " |\n";
    // Symbolic reduction stats
    {
        int blocksReduced = 0, varsEliminated = 0, maxReduced = 0;
        for (const auto& br : solveResult_.blockResults) {
            if (br.symbolicReductionApplied) {
                ++blocksReduced;
                varsEliminated += (br.originalSize - br.reducedSize);
                maxReduced = std::max(maxReduced, br.reducedSize);
            } else {
                maxReduced = std::max(maxReduced, br.originalSize);
            }
        }
        if (blocksReduced > 0) {
            stats << "| Blocks reduced (symbolic) | " << blocksReduced << " |\n";
            stats << "| Variables eliminated | " << varsEliminated << " |\n";
            stats << "| Largest block after reduction | " << maxReduced << " |\n";
        }
    }
    stats << "| Explicit equations | " << analysisResult_.explicitEquationCount << " |\n";
    if (!solveResult_.blockTraces.empty()) {
        int explicitSolveCount = 0;
        for (const auto& tr : solveResult_.blockTraces) {
            if (tr.solverType == "Explicit") ++explicitSolveCount;
        }
        stats << "| Blocks solved by direct evaluation | " << explicitSolveCount << " |\n";
    }
    
    if (solveResult_.status != SolverStatus::InvalidInput) { // If solver ran
        stats << "| Solver Status | " << (solveResult_.success ? "SUCCESS" : "FAILED") << " |\n";
        stats << "| Solver Method | Newton-Raphson |\n";
        stats << "| Total Iterations | " << solveResult_.totalIterations << " |\n";
    }
    
    if (!analysisResult_.errorMessage.empty()) {
        stats << "\n## Warnings\n\n";
        stats << "- " << analysisResult_.errorMessage << "\n";
    }

    // Compile-time $IF / $IFNOT directives: which branch was kept (CS-GAP-IF-DIRECTIVE)
    if (!parseResult_.conditionalDirectives.empty()) {
        auto lines = [](int first, int last) {
            if (first > last) return std::string("no lines");
            return first == last ? "line " + std::to_string(first)
                                 : "lines " + std::to_string(first) + "-" + std::to_string(last);
        };
        stats << "\n## Conditional directives\n\n";
        stats << "The `$IF` / `$IFNOT` directives are resolved while parsing, as EES does when it compiles the "
                 "equations: the lines of the branch that is not selected are removed from the model "
                 "(they are not parsed, so they appear in no other file of this folder).\n\n";
        stats << "| Line | Directive | Branch |\n";
        stats << "|------|-----------|--------|\n";
        for (const auto& d : parseResult_.conditionalDirectives) {
            const int thenEnd = (d.elseLine > 0 ? d.elseLine : d.endLine) - 1;
            stats << "| " << d.line << " | `" << d.text << "` | ";
            if (!d.evaluated) {
                stats << "not evaluated (inside a removed branch)";
            } else {
                const std::string thenText = "THEN branch " + std::string(d.thenKept ? "kept" : "removed") +
                                             " (" + lines(d.line + 1, thenEnd) + ")";
                if (d.elseLine > 0) {
                    stats << thenText << ", ELSE branch " << (d.thenKept ? "removed" : "kept")
                          << " (" << lines(d.elseLine + 1, d.endLine - 1) << ")";
                } else {
                    stats << thenText << ", no $ELSE";
                }
            }
            stats << " |\n";
        }
    }
    
    // Files read by $INCLUDE (CS-FEAT-IMPORT): their routines are part of the model, their main program is not
    if (!parseResult_.includes.empty()) {
        stats << "\n## Included files\n\n";
        stats << "The functions and procedures of these files are imported by `$INCLUDE` (a file of the model "
                 "folder takes precedence over a library model of the same name); their main program is ignored.\n\n";
        stats << "| Line | Included by | `$INCLUDE` | File | Routines |\n";
        stats << "|------|-------------|------------|------|----------|\n";
        for (const auto& inc : parseResult_.includes) {
            stats << "| " << inc.line << " | " << markdownTableCell(inc.includedBy.empty() ? "the model" : inc.includedBy)
                  << " | `" << markdownTableCell(inc.source.name) << "` | " << markdownTableCell(inc.source.describe());
            if (inc.source.fromLibrary) stats << " (`" << markdownTableCell(inc.source.libraryFolder + "/" + inc.source.fileName) << "`)";
            stats << " | ";
            for (size_t i = 0; i < inc.routines.size(); ++i) stats << (i ? ", " : "") << markdownTableCell(inc.routines[i]);
            if (inc.routines.empty()) stats << "none";
            stats << " |\n";
        }
    }

    // The attempts of Try Harder on the blocks that Solve did not solve
    for (const auto& br : solveResult_.blockResults) {
        if (br.ladder.empty()) continue;
        stats << "\n## Try Harder: block " << br.id << " (" << br.originalSize << " variables)\n\n";
        stats << "| Attempt | Result | Time (ms) | Note |\n";
        stats << "|---------|--------|-----------|------|\n";
        for (const LadderStep& step : br.ladder)
            stats << "| " << markdownTableCell(step.label) << " | " << statusToString(step.status) << " | " << std::llround(step.milliseconds)
                  << " | " << markdownTableCell(step.note.substr(0, step.note.find('\n'))) << " |\n";
    }

    // Block summary
    stats << "\n## Block Summary\n\n";
    stats << "| Block | Size | Type | Variables |\n";
    stats << "|-------|------|------|----------|\n";
    for (const auto& block : analysisResult_.blocks) {
        stats << "| " << block.id;
        stats << " | " << block.size();
        stats << " | " << (block.isExplicit() ? "Explicit" : "Algebraic loop");
        stats << " | ";
        for (size_t i = 0; i < block.variables.size() && i < 3; ++i) {
            if (i > 0) stats << ", ";
            stats << markdownTableCell(block.variables[i]);
        }
        if (block.variables.size() > 3) stats << ", ...";
        stats << " |\n";
    }
    
    writeFile(debugDir / "report.md", stats.str());

    // 2b. Solver Errors
    if (!solveResult_.success && solveResult_.status != SolverStatus::InvalidInput) {
        std::ostringstream errs;
        errs << "# Solver Errors\n\n";
        errs << "**Status:** " << coolsolve::statusToString(solveResult_.status) << "\n\n";
        errs << "**Error Message:** " << solveResult_.errorMessage << "\n\n";
        if (!solveResult_.detailedError.empty()) {
            errs << "## Detailed Error\n\n";
            errs << "```\n" << solveResult_.detailedError << "\n```\n";
        }
        writeFile(debugDir / "solver_errors.md", errs.str());
    }
    
    // 3. Variable mapping table
    std::ostringstream varTable;
    varTable << "# Variable Mapping Table\n\n";
    varTable << "| # | Variable Name | LaTeX | Solution | Index | Units | Inferred |\n";
    varTable << "|---|---------------|-------|----------|-------|-------|----------|\n";
    int varNum = 1;
    for (const auto& [name, info] : ir_->getVariables()) {
        varTable << "| " << varNum++;
        varTable << " | `" << markdownTableCell(name) << "`";
        varTable << " | $" << info.latexLabel << "$";
        
        std::string valStr = "-";
        if (solveResult_.variables.find(name) != solveResult_.variables.end()) {
             std::stringstream ss;
             ss << solveResult_.variables.at(name);
             valStr = ss.str();
        } else if (info.solutionValue) {
             std::stringstream ss;
             ss << *info.solutionValue << " (initial)";
             valStr = ss.str();
        } else if (info.guessValue) {
             std::stringstream ss;
             ss << *info.guessValue << " (guess)";
             valStr = ss.str();
        }
        
        varTable << " | " << valStr;
        varTable << " | " << info.index;
        varTable << " | " << info.units;
        varTable << " | " << info.inferredProperty << " (" << info.inferredFluid << ")";
        varTable << " |\n";
    }
    writeFile(debugDir / "variables.md", varTable.str());
    
    // 4. Variables CSV
    writeFile(debugDir / "variables.csv", ir_->variableTableToCSV());
    
    // 5. Equations
    std::ostringstream eqList;
    eqList << "# Equations by Block\n\n";
    std::map<int, std::vector<const coolsolve::EquationInfo*>> blockEquations;
    for (const auto& eq : ir_->getEquations()) {
        blockEquations[eq.blockId].push_back(&eq);
    }
    for (const auto& [blockId, eqs] : blockEquations) {
        eqList << "## Block " << blockId;
        if (eqs.size() == 1) eqList << " (Explicit)\n\n";
        else eqList << " (Algebraic loop, size " << eqs.size() << ")\n\n";
        for (const auto* eq : eqs) {
            eqList << "- **Eq " << eq->id << "** (line " << eq->sourceLine << "): ";
            eqList << "`" << eq->originalText << "`";
            if (!eq->outputVariable.empty()) eqList << " → `" << eq->outputVariable << "`";
            eqList << "\n";
        }
        eqList << "\n";
    }
    writeFile(debugDir / "equations.md", eqList.str());
    
    // 6. JSON
    writeFile(debugDir / "analysis.json", coolsolve::generateAnalysisJSON(*ir_, analysisResult_));
    
    // 7. Residuals (Markdown) & Evaluator
    std::ostringstream csRes;
    csRes << "# CoolSolve Residuals Report\n\n";
    if (solveResult_.success)
        csRes << "Every equation evaluated at the solution.\n\n";
    else if (!solveResult_.variables.empty())
        csRes << "Every equation evaluated where the solve stopped: the blocks solved at their solution, the block that "
                 "failed at the last iterate of its solver (see [solver_final_residuals.md](solver_final_residuals.md)), "
                 "the blocks after it at their guesses.\n\n";
    else
        csRes << "Every equation evaluated at the guesses (the model was not solved).\n\n";
    csRes << "| Block | Equation | LHS | RHS | Residual |\n";
    csRes << "|-------|----------|-----|-----|----------|\n";
    
    // Create evaluator for reporting, with the CoolProp configuration of the solve
    coolsolve::SystemEvaluator csEval(*ir_, analysisResult_, solverOptions_.coolpropConfig);
    csEval.setLookupTableStore(&lookupTableStore_);
    setEndOfSolveState(csEval);
    
    std::map<int, std::vector<const coolsolve::EquationInfo*>> blockEqs;
    for (const auto& eq : ir_->getEquations()) blockEqs[eq.blockId].push_back(&eq);
    
    for (const auto& [blockId, eqs] : blockEqs) {
        bool evalSuccess = false;
        coolsolve::EvaluationResult evalResult;
        try {
            evalResult = csEval.evaluateBlock(blockId);
            evalSuccess = true;
        } catch (...) { evalSuccess = false; }
        
        for (size_t i = 0; i < eqs.size(); ++i) {
            const auto* eq = eqs[i];
            csRes << "| " << blockId << " | `" << markdownTableCell(eq->originalText) << "`";
            if (evalSuccess && i < evalResult.residuals.size()) {
                try {
                    coolsolve::ExpressionEvaluator exprEval(ir_->getVariableCount());
                    exprEval.setLookupTableStore(&lookupTableStore_);
                    for (const auto& [name, val] : csEval.getAllVariables()) {
                        exprEval.setVariable(name, coolsolve::ADValue::constant(val, ir_->getVariableCount()));
                    }
                    for (const auto& [name, val] : csEval.getAllStringVariables()) {
                        exprEval.setStringVariable(name, val);
                    }
                    auto lhsVal = exprEval.evaluate(eq->lhs);
                    auto rhsVal = exprEval.evaluate(eq->rhs);
                    csRes << " | " << std::scientific << std::setprecision(4) << lhsVal.value;
                    csRes << " | " << rhsVal.value;
                    csRes << " | " << (lhsVal.value - rhsVal.value);
                } catch (...) {
                    csRes << " | - | - | " << evalResult.residuals[i];
                }
            } else {
                csRes << " | - | - | -";
            }
            csRes << " |\n";
        }
    }
    writeFile(debugDir / "coolsolve_residuals.md", csRes.str());
    
    // 9. LaTeX — write both the minimal equations-only .tex and the comprehensive report
    writeFile(debugDir / "equations.tex", ir_->toLatex());

    // Generate and cache the comprehensive LaTeX report (debug mode always enables it)
    {
        std::string stem = fs::path(inputFile_).stem().string();
        generateLatexReportContent(stem);
        if (!latexReportContent_.empty()) {
            writeFile(debugDir / "report.tex", latexReportContent_);
        }
    }
    
    // 10. Incidence
    std::ostringstream incidence;
    incidence << "# Incidence Matrix\n\n";
    const auto& incMatrix = ir_->getIncidenceMatrix();
    for (size_t i = 0; i < incMatrix.size(); ++i) {
        incidence << "**Eq " << i << "**: ";
        bool first = true;
        for (const auto& var : incMatrix[i]) {
            if (!first) incidence << ", ";
            incidence << "`" << var << "`";
            first = false;
        }
        incidence << "\n";
    }
    writeFile(debugDir / "incidence.md", incidence.str());
    
    // 11. Evaluator Report
    writeFile(debugDir / "evaluator.md", coolsolve::generateEvaluatorReport(csEval));

    // 12. Profiling Report
    std::ostringstream prof;
    prof << "# Profiling Report\n\n";
    prof << "## Pipeline Timing\n\n";
    prof << "| Stage | Time (ms) |\n|---|---|\n";
    if (timing_.coolprop_warmup_time_ms > 0.0) {
        prof << "| CoolProp warmup (first PropsSI) | " << timing_.coolprop_warmup_time_ms << " |\n";
    }
    prof << "| Parse | " << timing_.parse_time_ms << " |\n";
    prof << "| IR Build | " << timing_.ir_time_ms << " |\n";
    prof << "| Variable Inference | " << timing_.infer_time_ms << " |\n";
    prof << "| Structural Analysis | " << timing_.analysis_time_ms << " |\n";
    prof << "| Solver | " << timing_.solve_time_ms << " |\n";
    double end_to_end_ms = timing_.total_time_ms + timing_.coolprop_warmup_time_ms;
    prof << "| **Total** | **" << end_to_end_ms << "** |\n";
    
    prof << "\n## CoolProp Statistics\n\n";
    prof << "```\n" << coolsolve::getProfilingStatsString() << "\n```\n";
    writeFile(debugDir / "profiling.md", prof.str());

    // 13. Solver Trace
    if (!solveResult_.blockTraces.empty()) {
        std::ostringstream trace;
        trace << "# Solver Trace\n\n";
        for (size_t i = 0; i < solveResult_.blockTraces.size(); ++i) {
            const auto& tr = solveResult_.blockTraces[i];
            if (tr.solverType == "Explicit") {
                trace << "## Block " << i << " (Explicit solve)\n\n";
                trace << "Solved by direct evaluation (no Newton iterations).\n\n";
                continue;
            }
            if (tr.iterations.empty()) continue;
            trace << "## Block " << i;
            if (!tr.solverType.empty()) {
                trace << " (Solver: " << tr.solverType << ")";
            }
            trace << "\n\n";
            trace << "```\n" << tr.toString() << "\n```\n\n";
        }
        writeFile(debugDir / "solver_trace.md", trace.str());
    }

    // 13a. Tearing info (tear sets for each block, for debugging when enableTearing is used)
    {
        std::ostringstream tearOut;
        tearOut << "# Tearing (Feedback Vertex Set)\n\n";
        tearOut << "When `enableTearing = true`, blocks of size >= tearingMinBlockSize are solved by\n";
        tearOut << "selecting a tear set (variables to iterate with Newton) and solving the acyclic part sequentially.\n\n";
        int blocksWithTear = 0;
        for (size_t bi = 0; bi < analysisResult_.blocks.size(); ++bi) {
            const auto& block = analysisResult_.blocks[bi];
            if (block.size() < 2) continue;
            BlockTearSetResult tr = computeBlockTearSet(block, *ir_);
            if (tr.tearVarNames.empty()) continue;
            blocksWithTear++;
            tearOut << "## Block " << bi << " (size " << block.size() << ")\n\n";
            tearOut << "**Tear variables (" << tr.tearVarNames.size() << "):** ";
            for (size_t i = 0; i < tr.tearVarNames.size(); ++i) {
                if (i > 0) tearOut << ", ";
                tearOut << tr.tearVarNames[i];
            }
            tearOut << "\n\n**Acyclic equation order (global IDs):** ";
            for (size_t i = 0; i < tr.topoOrderNonTearEqIds.size(); ++i) {
                if (i > 0) tearOut << ", ";
                tearOut << tr.topoOrderNonTearEqIds[i];
            }
            tearOut << "\n\n";
        }
        if (blocksWithTear > 0) {
            writeFile(debugDir / "tearing.md", tearOut.str());
        }
    }

    // 13b. Singular Jacobian diagnostics (when applicable)
    for (size_t i = 0; i < solveResult_.blockTraces.size(); ++i) {
        const auto& tr = solveResult_.blockTraces[i];
        if (tr.finalStatus != SolverStatus::SingularJacobian) continue;
        if (tr.singularJacobianF.empty() && tr.singularJacobianJ.empty()) continue;

        std::ostringstream diag;
        diag << "# Singular Jacobian Diagnostics\n\n";
        diag << "**Block:** " << i << "\n\n";
        diag << "**First equation of the block:** ";
        const auto& block = analysisResult_.blocks[i];
        for (int eqId : block.equationIds) {
            if (eqId >= 0 && eqId < static_cast<int>(ir_->getEquations().size())) {
                diag << ir_->getEquations()[eqId].originalText;
                break;
            }
        }
        diag << "\n\n";
        diag << "**Variables:** ";
        for (size_t j = 0; j < block.variables.size(); ++j) {
            if (j > 0) diag << ", ";
            diag << block.variables[j];
        }
        diag << "\n\n";

        diag << "## Residual vector F\n\n";
        diag << "| Index | Value |\n|---|---|\n";
        for (size_t j = 0; j < tr.singularJacobianF.size(); ++j) {
            diag << "| " << j << " | " << std::scientific << std::setprecision(6)
                 << tr.singularJacobianF[j] << " |\n";
        }

        // Rows and columns that make the Jacobian singular for structural or
        // numerical reasons: non-finite entries (NaN/Inf, e.g. a derivative
        // through ln(x) with x < 0) and rows/columns that are entirely zero.
        // Rows follow the block's equation order, columns its variable order.
        diag << "\n## Non-finite entries, zero rows and zero columns\n\n";
        {
            const auto& J = tr.singularJacobianJ;
            // With symbolic reduction the Jacobian is that of the reduced block:
            // its rows and columns are then not the block's, so give no names.
            const bool namesMatch = J.size() == block.equationIds.size() &&
                                    (J.empty() || J[0].size() == block.variables.size());
            if (!namesMatch)
                diag << "The Jacobian belongs to a reduced block (" << J.size() << " rows, block of "
                     << block.equationIds.size() << " equations): rows and columns are given by index only.\n\n";
            auto eqText = [&](size_t r) -> std::string {
                if (namesMatch && r < block.equationIds.size()) {
                    const int eqId = block.equationIds[r];
                    if (eqId >= 0 && eqId < static_cast<int>(ir_->getEquations().size()))
                        return ir_->getEquations()[eqId].originalText;
                }
                return "?";
            };
            auto varName = [&](size_t c) -> std::string {
                return namesMatch && c < block.variables.size() ? block.variables[c] : std::string("?");
            };
            bool any = false;
            for (size_t r = 0; r < J.size(); ++r) {
                size_t nNonFinite = 0;
                std::string firstVar;
                bool allZero = true;
                for (size_t c = 0; c < J[r].size(); ++c) {
                    if (!std::isfinite(J[r][c])) {
                        if (nNonFinite == 0) firstVar = varName(c);
                        ++nNonFinite;
                    }
                    if (J[r][c] != 0.0) allZero = false;
                }
                if (nNonFinite > 0) {
                    diag << "- row " << r << ": " << nNonFinite << " non-finite entr"
                         << (nNonFinite == 1 ? "y" : "ies") << " (first: column of `" << firstVar
                         << "`) | equation: `" << eqText(r) << "`\n";
                    any = true;
                } else if (allZero) {
                    diag << "- row " << r << ": all zero | equation: `" << eqText(r) << "`\n";
                    any = true;
                }
            }
            if (!J.empty()) {
                for (size_t c = 0; c < J[0].size(); ++c) {
                    bool allZero = true;
                    for (size_t r = 0; r < J.size(); ++r)
                        if (J[r][c] != 0.0) allZero = false;
                    if (allZero) {
                        diag << "- column " << c << ": all zero | variable: `" << varName(c) << "`\n";
                        any = true;
                    }
                }
            }
            if (!any) diag << "None: the matrix is finite and has no empty row or column (numerical rank deficiency).\n";
        }

        diag << "\n## Jacobian matrix J\n\n";
        diag << "| Row | Col | Value |\n|---|---|---|\n";
        for (size_t r = 0; r < tr.singularJacobianJ.size(); ++r) {
            for (size_t c = 0; c < tr.singularJacobianJ[r].size(); ++c) {
                diag << "| " << r << " | " << c << " | " << std::scientific << std::setprecision(6)
                     << tr.singularJacobianJ[r][c] << " |\n";
            }
        }
        diag << "\n**Interpretation:** A zero or near-zero Jacobian diagonal entry `J[i][i]` "
             << "indicates that equation `i` does not depend on variable `i` (or the derivative is "
             << "numerically zero), causing singularity.\n";
        writeFile(debugDir / "solver_singular_diagnostics.md", diag.str());
        break;  // Only first failing block
    }

    // 13c. Per-equation residuals of the block that did not converge, at the last iterate of its solver
    if (!solveResult_.success && !solveResult_.blockResults.empty() && !solveResult_.blockResults.back().success &&
        solveResult_.blockResults.back().id < analysisResult_.blocks.size())
        writeFile(debugDir / "solver_final_residuals.md", finalResidualsReport(solveResult_.blockResults.back().id));

    // 13b. Integral model summary (equation-based dynamic / INTEGRAL models).
    if (integralModel_) {
        std::ostringstream md;
        md << "# Integral Solver Report\n\n";
        const auto& ip = integralResult_.problem;
        md << "## Problem\n\n";
        md << "- Integration variable: `" << ip.integrationVar << "`\n";
        md << "- Interval: [" << ip.lowerLimit << ", " << ip.upperLimit << "]";
        if (ip.fixedStep > 0.0) md << " (fixed step " << ip.fixedStep << ")";
        if (!ip.limitsConstant || !ip.stepConstant)
            md << " (limits resolved from the model at the initial point)";
        md << "\n- State variables (" << ip.states.size() << "): ";
        for (size_t i = 0; i < ip.states.size(); ++i) {
            if (i) md << ", ";
            if (ip.states[i].auxiliary)   // INTEGRAL call inside a larger expression
                md << "integral of `" << ip.states[i].integrandVar << "`" << " (auxiliary state"
                   << (ip.states[i].tableName.empty() ? "" : ", in the equation of `" + ip.states[i].tableName + "`") << ")";
            else
                md << "`" << ip.states[i].name << "` (derivative `" << ip.states[i].integrandVar << "`)";
        }
        md << "\n- Algebraic variables: " << ip.algebraicVars.size() << "\n\n";

        md << "## Solve\n\n";
        md << "- Method: " << (integralResult_.method.empty() ? "-" : integralResult_.method) << "\n";
        md << "- Status: " << (integralResult_.success ? "SUCCESS" : "FAILED");
        if (!integralResult_.errorMessage.empty())
            md << " (" << integralResult_.errorMessage << ")";
        md << "\n- Accepted steps: " << integralResult_.totalSteps << "\n";
        md << "- Rejected steps: " << integralResult_.rejectedSteps << "\n";
        md << "- Algebraic solves: " << integralResult_.rhsEvaluations << " for the integrator (rejected steps included, "
           << integralResult_.jacobianEvaluations << " of them for Jacobians), " << integralResult_.rowEvaluations
           << " for the rows of the table; a point that both need is solved once\n";
        if (!integralResult_.acceptedStepSizes.empty()) {
            double mn = integralResult_.acceptedStepSizes.front();
            double mx = mn, sum = 0.0;
            for (double h : integralResult_.acceptedStepSizes) {
                mn = std::min(mn, h); mx = std::max(mx, h); sum += h;
            }
            double avg = sum / static_cast<double>(integralResult_.acceptedStepSizes.size());
            md << "- Step size — min/avg/max: " << mn << " / " << avg << " / " << mx << "\n";
        }
        md << "\n## Trajectory preview\n\n";
        const auto& tbl = integralResult_.table;
        md << "Columns: ";
        for (size_t i = 0; i < tbl.columns().size(); ++i) {
            if (i) md << ", ";
            md << "`" << tbl.columns()[i] << "`";
        }
        md << "  (" << tbl.numRows() << " rows)\n\n";
        md << "```\n" << tbl.toCSV() << "```\n";

        if (!ip.diagnostics.empty()) {
            md << "\n## Diagnostics\n\n";
            for (const auto& d : ip.diagnostics) md << "- " << d << "\n";
        }
        writeFile(debugDir / "integral.md", md.str());
        // Also drop a copy of the CSV alongside the debug folder.
        integralResult_.table.writeCSV((debugDir / "integral_table.csv").string());
    }
    
    // 14. Index
    std::ostringstream index;
    index << "# CoolSolve Debug Output\n\n";
    index << "Analysis of: `" << inputFile_ << "`\n\n";
    index << "## Contents\n\n";
    index << "| File | Description |\n|---|---|\n";
    if (fs::exists(debugDir / "coolsolve.conf")) {
        index << "| [coolsolve.conf](coolsolve.conf) | Solver config used for this run |\n";
    }
    index << "| [report.md](report.md) | Model statistics, block summary, the branch kept by each `$IF` directive and the files read by `$INCLUDE` |\n";
    index << "| [variables.md](variables.md) | Variable mapping table |\n";
    index << "| [coolsolve_residuals.md](coolsolve_residuals.md) | Detailed equation values and residuals |\n";
    index << "| [evaluator.md](evaluator.md) | Evaluator structure and test |\n";
    index << "| [equations.md](equations.md) | Equations grouped by block |\n";
    index << "| [incidence.md](incidence.md) | Variable-equation incidence matrix |\n";
    index << "| [equations.tex](equations.tex) | LaTeX formatted equations |\n";
    if (fs::exists(debugDir / "report.tex")) {
        index << "| [report.tex](report.tex) | Comprehensive LaTeX report |\n";
    }
    index << "| [profiling.md](profiling.md) | Performance profiling and stats |\n";
    if (!solveResult_.blockTraces.empty()) {
        index << "| [solver_trace.md](solver_trace.md) | Detailed solver iteration trace |\n";
    }
    if (fs::exists(debugDir / "tearing.md")) {
        index << "| [tearing.md](tearing.md) | Tear sets per block (when enableTearing is used) |\n";
    }
    if (!solveResult_.success && fs::exists(debugDir / "solver_final_residuals.md")) {
        index << "| [solver_final_residuals.md](solver_final_residuals.md) | Residual of every equation of the block that did "
                 "not converge, at the last iterate of its solver, weighted as the convergence test, worst first |\n";
    }
    if (!solveResult_.success && fs::exists(debugDir / "solver_singular_diagnostics.md")) {
        index << "| [solver_singular_diagnostics.md](solver_singular_diagnostics.md) | Jacobian diagnostics when singular |\n";
    }
    if (solveResult_.success) {
        index << "| [solution_check.md](solution_check.md) | Post-solve equation verification |\n";
    }
    if (integralModel_) {
        index << "| [integral.md](integral.md) | Integral solver report (dynamic/INTEGRAL models) |\n";
        index << "| [integral_table.csv](integral_table.csv) | Full trajectory as CSV |\n";
    }
    
    // Write diagnostics.md with all CoolProp warnings (detailed log for debugging)
    {
        int totalC001 = 0;
        std::map<std::string, int> c001Counts;
        for (const auto& d : diagnostics_.items()) {
            if (d.code == "C001") {
                c001Counts[d.message]++;
                totalC001++;
            }
        }
        if (totalC001 > 0) {
            std::ostringstream diagOut;
            diagOut << "# CoolProp Diagnostics\n\n";
            diagOut << "Total CoolProp warnings: " << totalC001 << " (" << c001Counts.size() << " unique)\n\n";
            diagOut << "## Unique Warnings\n\n";
            diagOut << "| Count | Message |\n";
            diagOut << "|-------|---------|\n";
            for (const auto& [msg, count] : c001Counts) {
                diagOut << "| " << count << " | " << msg << " |\n";
            }
            writeFile(debugDir / "diagnostics.md", diagOut.str());
            index << "| [diagnostics.md](diagnostics.md) | CoolProp warnings during solving |\n";
        }
    }
    
    writeFile(debugDir / "README.md", index.str());
}

std::string CoolSolveRunner::generateLatexReportContent(const std::string& modelName) const {
    if (!ir_ || !analysisResult_.success) return {};
    latexReportContent_ = coolsolve::generateLatexReport(
        *ir_, analysisResult_, solveResult_, timing_, modelName, inputFile_);
    return latexReportContent_;
}

} // namespace coolsolve
