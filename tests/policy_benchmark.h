#pragma once
/**
 * Policy benchmark (docs/solver_roadmap.md §6, items M2 and M3).
 *
 * Measures what a user runs, *Solve* and *Try Harder*, through `CoolSolveRunner` (the CLI's path), with and
 * without the initial guesses shipped with a model. A run counts as solved only when its answer is verified:
 * solver success, finite values, every original equation met (`checkSolution`), and in this test the root of
 * the reference (an expected value, or the seeded *Solve* of the same model by the same build).
 */

#include "coolsolve/include_resolver.h"
#include <filesystem>
#include <functional>
#include <memory>
#include <string>
#include <vector>

namespace policybench {

/// A model to run. `folder` holds everything it needs (its `.initials`, `coolsolve.conf`, tables, includes).
struct Case {
    std::string label;                 ///< "scroll_compressor", "CSL-0012:variant"
    std::filesystem::path folder;
    std::string file;                  ///< "x.eescode", in `folder`
    /// Copies `folder` to a scratch folder; null: a plain copy of its regular files.
    std::function<void(const std::filesystem::path& from, const std::filesystem::path& to)> copy;
    /// The `$INCLUDE` resolver of the copied model; null: the default of the runner.
    std::function<std::shared_ptr<const coolsolve::IncludeResolver>(const std::filesystem::path& file)> resolver;
    std::string expectedVariable;      ///< the variable of the reference value; empty: none
    double expectedValue = 0.0;
    double expectedTolerancePercent = 1.0;
};

/// What to run, read from the environment (see readSettings()).
struct Settings {
    std::vector<std::string> policies = {"solve", "tryharder"};
    std::vector<std::string> seeds = {"with", "without"};
    int repeats = 1;                   ///< runs per cell; the time is their median
    double limitSeconds = 90.0;        ///< per run: the Stop button is pressed for it at that time
    bool keepConf = false;             ///< examples: use examples/coolsolve.conf instead of the shipped defaults
    std::string output;                ///< prefix of the reports (<output>.csv, <output>.md); empty: no report
};

/**
 * COOLSOLVE_BENCH_POLICIES (solve,tryharder), COOLSOLVE_BENCH_SEEDS (with,without), COOLSOLVE_BENCH_REPEATS,
 * COOLSOLVE_BENCH_LIMIT (seconds), COOLSOLVE_BENCH_CONF=1, COOLSOLVE_BENCH_OUT (prefix of the reports).
 */
Settings readSettings();

/// One cell: a model, a policy, with or without its guesses.
struct Cell {
    std::string label, policy, seed;
    bool control = false;              ///< the model ships no `.initials`: "without" is the same run as "with"
    /// verified | wrong-root | check-failed | non-finite | not-solved | timeout | structure
    std::string verdict;
    double medianMs = 0.0;             ///< the solve only (no parsing, no CoolProp warm-up), failed attempts included
    long blockEvaluations = 0, propertyCalls = 0;
    int iterations = 0;
    double expectedDeviationPercent = -1.0;   ///< against the expected value; -1: none
    std::string worstVariable;         ///< the variable farthest from the reference root
    double worstDeviation = 0.0;       ///< its relative deviation
    std::string detail;                ///< status and message of a failure
};

/// Runs every cell of `cases`, prints one line per cell and writes the reports.
std::vector<Cell> run(const std::vector<Case>& cases, const Settings& settings);

}  // namespace policybench
