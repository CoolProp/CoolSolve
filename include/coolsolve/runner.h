#pragma once

#include "coolsolve/parser.h"
#include "coolsolve/ir.h"
#include "coolsolve/structural_analysis.h"
#include "coolsolve/solution_checker.h"
#include "coolsolve/solver.h"
#include "coolsolve/lookup_table.h"
#include "coolsolve/diagnostic.h"
#include "coolsolve/integral/integral_solver.h"
#include <string>
#include <memory>

namespace coolsolve {

/**
 * @brief The last word on a converged solve: the original equations at the solution (checkSolution). A \p result that does
 * not meet them is no success (SolverStatus::CheckFailed, its message names the cause); values that are physically
 * impossible give the warning W003. The runner calls it; so must any caller of the Solver that shows or reuses its values.
 * @param dynamic  an INTEGRAL model: its warnings come from the integrator
 */
SolutionCheckResult verifySolution(const IR& ir, SolveResult& result, const CoolPropConfig& config,
                                   const LookupTableStore* tables, bool dynamic = false);

/**
 * Add to @p store the lookup tables of the files the model includes (`IncludeInfo::source.tables`), so
 * that their routines find them: a table of the model, or of an earlier `$INCLUDE`, keeps its name (a
 * warning L002 to @p diags names the one left out). Without `$INCLUDE`, nothing is done.
 */
void addIncludedLookupTables(LookupTableStore& store, const ParseResult& parse, DiagnosticCollector* diags);

class CoolSolveRunner {
public:
    CoolSolveRunner(const std::string& inputFile);
    
    // Run the full pipeline
    bool run(const SolverOptions& options = SolverOptions(), bool enableTracing = false);
    
    // Generate debug output
    void generateDebugOutput(const std::string& debugDir, const std::string& sourceCode);
    
    struct PipelineTiming {
        double coolprop_warmup_time_ms = 0.0;   ///< the first call of CoolProp in the process, part of the total
        double parse_time_ms = 0.0;
        double ir_time_ms = 0.0;
        double infer_time_ms = 0.0;
        double analysis_time_ms = 0.0;
        double solve_time_ms = 0.0;
        double total_time_ms = 0.0;
    };
    
    // Accessors
    const ParseResult& getParseResult() const { return parseResult_; }
    const IR& getIR() const { return *ir_; }
    IR& getIR() { return *ir_; } // Non-const accessor needed for loading initials
    const StructuralAnalysisResult& getAnalysisResult() const { return analysisResult_; }
    const SolveResult& getSolveResult() const { return solveResult_; }
    const PipelineTiming& getTiming() const { return timing_; }
    /// The check of the solution (every equation evaluated again): run() makes it once the solver has converged, and a
    /// solution that fails it is no success (SolverStatus::CheckFailed). Empty when the solver did not converge.
    const SolutionCheckResult& getCheckResult() const { return checkResult_; }

    /// True if the last run solved an equation-based dynamic (INTEGRAL) model.
    bool hasIntegralResult() const { return integralResult_.success || integralModel_; }
    /// Result of the last integral solve (trajectory table + diagnostics).
    const IntegralSolveResult& getIntegralResult() const { return integralResult_; }
    
    bool isParseSuccess() const { return parseResult_.success; }
    bool isIRSuccess() const { return ir_ != nullptr; }
    bool isAnalysisSuccess() const { return analysisResult_.success; }
    bool isSolveSuccess() const { return solveResult_.success; }

    // Helper to load initials (not solution)
    int loadInitials(const std::string& initialsPath);

    // LaTeX report generation.
    // Call after a successful solve.  Returns the LaTeX source; also stores
    // it internally so the server can serve it without regenerating.
    std::string generateLatexReportContent(const std::string& modelName) const;

    // Cached LaTeX source from the last generateLatexReportContent() call.
    const std::string& getLatexReportContent() const { return latexReportContent_; }

    // Whether a LaTeX report has been generated for the current solve.
    bool hasLatexReport() const { return !latexReportContent_.empty(); }

    // Aggregated diagnostics from all pipeline phases
    const DiagnosticCollector& getDiagnostics() const { return diagnostics_; }

    // Lookup table store loaded for the current run
    const LookupTableStore& getLookupTableStore() const { return lookupTableStore_; }

    /**
     * @brief Pre-supply a lookup table store before calling run().
     *
     * When set, run() skips disk-based CSV loading and uses this store
     * directly.  This is used by the GUI server, which manages its own
     * table store from the session's in-memory CSVs.  For CLI usage,
     * leave unset so that run() auto-loads the companion CSV file.
     */
    void setLookupTableStore(LookupTableStore store) {
        lookupTableStore_ = std::move(store);
        lookupTableStorePreloaded_ = true;
    }

    /**
     * @brief Where `$INCLUDE` finds its files (include_resolver.h).
     *
     * Unset (CLI), the folder of the input file and the embedded library. The GUI server sets the
     * project of its session, because it solves a copy of the model in a temporary folder.
     */
    void setIncludeResolver(std::shared_ptr<const IncludeResolver> resolver) {
        includeResolver_ = std::move(resolver);
    }

private:
    /// Sets \p eval to the state where the solve stopped: the solution after a success; after a failure the blocks
    /// solved at their solution, the block that failed at the last iterate of its solver (when its trace holds one of
    /// the size of the block), the later blocks at their guesses. Before any solve, the guesses.
    void setEndOfSolveState(SystemEvaluator& eval) const;
    /// The debug report `solver_final_residuals.md` of the block \p blockIdx that did not converge.
    std::string finalResidualsReport(size_t blockIdx) const;

    std::string inputFile_;
    SolverOptions solverOptions_;   ///< the options of the last run(): CoolProp configuration and tolerance of the debug reports
    ParseResult parseResult_;
    std::unique_ptr<IR> ir_;
    StructuralAnalysisResult analysisResult_;
    SolveResult solveResult_;
    SolutionCheckResult checkResult_;
    IntegralSolveResult integralResult_;
    bool integralModel_ = false;   ///< set when the parsed model contains INTEGRAL()
    PipelineTiming timing_;
    std::string profilingStats_;   ///< counters of the solve, taken before the debug report evaluates the model again
    mutable std::string latexReportContent_;  // cached LaTeX source
    DiagnosticCollector diagnostics_;
    LookupTableStore lookupTableStore_;
    bool lookupTableStorePreloaded_ = false;
    std::shared_ptr<const IncludeResolver> includeResolver_;
};

} // namespace coolsolve
