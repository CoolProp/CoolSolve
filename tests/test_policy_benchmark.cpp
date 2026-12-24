/**
 * Policy benchmark: *Solve* and *Try Harder* as the user runs them (docs/solver_roadmap.md §6, M2).
 *
 *   ./coolsolve_tests "[policy-benchmark]"                                    every example
 *   COOLSOLVE_BENCH_MODELS=scroll_compressor,orc_co2 ./coolsolve_tests "[policy-benchmark]"
 *   COOLSOLVE_BENCH_MODELS=hard ./coolsolve_tests "[policy-benchmark]"        the hard set of §3.2
 *   ./coolsolve_tests "[library-heldout]"                                     the library (test_library_regression.cpp)
 *
 * Compare two builds with tools/compare_policy_benchmark.py on their CSV files. See policy_benchmark.h.
 */

#include "policy_benchmark.h"
#include "expected_solutions.h"
#include "coolsolve/evaluator.h"
#include "coolsolve/runner.h"
#include "coolsolve/solution_checker.h"
#include "coolsolve/version.h"
#include <catch2/catch_test_macros.hpp>
#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <condition_variable>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <mutex>
#include <random>
#include <regex>
#include <set>
#include <sstream>
#include <thread>

namespace fs = std::filesystem;

namespace policybench {
namespace {

std::vector<std::string> splitCommas(const std::string& text) {
    std::vector<std::string> out;
    std::stringstream ss(text);
    for (std::string item; std::getline(ss, item, ',');)
        if (!item.empty()) out.push_back(item);
    return out;
}

/// Presses the Stop button of a run after `seconds`; `fired` tells that it did.
class StopAfter {
public:
    explicit StopAfter(double seconds)
        : thread_([this, seconds] {
              std::unique_lock<std::mutex> lock(mutex_);
              if (!cv_.wait_for(lock, std::chrono::duration<double>(seconds), [this] { return done_; })) {
                  fired = true;
                  token = true;
              }
          }) {}
    ~StopAfter() {
        {
            std::lock_guard<std::mutex> lock(mutex_);
            done_ = true;
        }
        cv_.notify_all();
        thread_.join();
    }
    std::atomic<bool> token{false};
    std::atomic<bool> fired{false};

private:
    std::mutex mutex_;
    std::condition_variable cv_;
    bool done_ = false;
    std::thread thread_;
};

long counter(const std::string& stats, const std::string& name) {
    const std::regex re(name + R"(:\s*(\d+))");
    std::smatch m;
    return std::regex_search(stats, m, re) ? std::stol(m[1].str()) : 0;
}

std::string oneLine(std::string text) {
    for (char& c : text)
        if (c == '\n' || c == '\r' || c == ',' || c == '|' || c == '"') c = ' ';
    return text.size() > 160 ? text.substr(0, 157) + "..." : text;
}

using Values = std::map<std::string, double, coolsolve::CaseInsensitiveLess>;

struct RunOutcome {
    std::string verdict, detail;
    double ms = 0.0;
    long blockEvaluations = 0, propertyCalls = 0;
    int iterations = 0;
    Values values;
};

RunOutcome runOnce(const Case& c, const fs::path& file, const std::string& policy, const Settings& settings) {
    RunOutcome out;
    coolsolve::SolverOptions options;
    const fs::path conf = file.parent_path() / "coolsolve.conf";
    if (fs::exists(conf)) coolsolve::loadSolverOptionsFromFile(conf.string(), options);
    options.deepSearch = (policy == "tryharder");
    coolsolve::applyCoolPropConfig(options.coolpropConfig);

    coolsolve::CoolSolveRunner runner(file.string());
    if (c.resolver) runner.setIncludeResolver(c.resolver(file));
    coolsolve::resetProfilingStats();
    coolsolve::warmupCoolProp();   // paid here, so that no run carries it
    bool success = false, stopped = false;
    {
        StopAfter stop(settings.limitSeconds);
        options.cancelToken = &stop.token;
        try {
            success = runner.run(options, false);
        } catch (const std::exception& e) {
            out.detail = std::string("exception: ") + e.what();
        }
        stopped = stop.fired;
    }
    const std::string stats = coolsolve::getProfilingStatsString();
    out.blockEvaluations = counter(stats, "Block evaluations");
    out.propertyCalls = counter(stats, "AbstractState calls") + counter(stats, "PropsSI calls");
    out.ms = runner.getTiming().solve_time_ms;

    if (!runner.isParseSuccess() || !runner.isIRSuccess() ||
        (!runner.isAnalysisSuccess() && !runner.hasIntegralResult())) {
        out.verdict = "structure";
        return out;
    }
    const auto& solve = runner.getSolveResult();
    out.iterations = solve.totalIterations;
    for (const auto& [name, value] : solve.variables)
        if (!solve.isStringVariable(name)) out.values[name] = value;
    if (!success) {
        out.verdict = stopped ? "timeout" : "not-solved";
        if (out.detail.empty())
            out.detail = oneLine(coolsolve::statusToString(solve.status) + ": " + solve.errorMessage);
        return out;
    }
    for (const auto& [name, value] : out.values)
        if (!std::isfinite(value)) {
            out.verdict = "non-finite";
            out.detail = name;
            return out;
        }
    const auto check = coolsolve::checkSolution(runner.getIR(), solve.variables, solve.stringVariables,
                                                options.coolpropConfig, 1e-3, &runner.getLookupTableStore());
    if (!check.allSatisfied) {
        out.verdict = "check-failed";
        for (const auto& chk : check.checks)
            if (!chk.satisfied) {
                out.detail = oneLine(chk.originalText);
                break;
            }
        return out;
    }
    out.verdict = "verified";
    return out;
}

/// The variable of `values` farthest from `reference` (relative, with an absolute floor of 1e-6).
std::pair<std::string, double> worstDeviation(const Values& values, const Values& reference) {
    std::pair<std::string, double> worst{"", 0.0};
    for (const auto& [name, ref] : reference) {
        const auto it = values.find(name);
        if (it == values.end()) continue;
        const double scale = std::max({std::abs(ref), std::abs(it->second), 1e-3});
        const double deviation = std::abs(it->second - ref) / scale;
        if (deviation > worst.second) worst = {name, deviation};
    }
    return worst;
}

void copyFiles(const fs::path& from, const fs::path& to) {
    for (const auto& entry : fs::directory_iterator(from))
        if (entry.is_regular_file()) fs::copy_file(entry.path(), to / entry.path().filename());
}

/// The scratch copy of a case, removed with the object; without the `.initials` of the model when `seed` is "without".
struct Scratch {
    fs::path folder;
    Scratch(const Case& c, const std::string& seed) {
        folder = fs::temp_directory_path() / ("coolsolve_bench_" + std::to_string(std::random_device{}()));
        fs::create_directories(folder);
        if (c.copy) c.copy(c.folder, folder); else copyFiles(c.folder, folder);
        if (seed == "without") fs::remove((folder / c.file).replace_extension(".initials"));
    }
    ~Scratch() { std::error_code ec; fs::remove_all(folder, ec); }
};

void writeReports(const std::vector<Cell>& cells, const Settings& settings) {
    if (settings.output.empty()) return;
    std::ofstream csv(settings.output + ".csv");
    csv << "model,seed,policy,control,verdict,ms,iterations,block_evaluations,property_calls,expected_dev_percent,"
           "worst_variable,worst_deviation,detail\n" << std::setprecision(6);
    for (const auto& c : cells)
        csv << c.label << ',' << c.seed << ',' << c.policy << ',' << c.control << ',' << c.verdict << ',' << c.medianMs << ','
            << c.iterations << ',' << c.blockEvaluations << ',' << c.propertyCalls << ',' << c.expectedDeviationPercent << ','
            << c.worstVariable << ',' << c.worstDeviation << ',' << c.detail << '\n';

    const auto info = coolsolve::getVersionInfo();
    std::ofstream md(settings.output + ".md");
    md << "# Policy benchmark\n\nCoolSolve " << info.coolsolve << ", CoolProp " << info.coolprop << " ("
       << info.coolpropRevision.substr(0, 8) << "), limit " << settings.limitSeconds << " s per run, median of "
       << settings.repeats << " run(s). A run is *verified* when the solver succeeds, every value is finite, every "
       << "equation is met and the root is the reference one.\n\n";
    std::map<std::pair<std::string, std::string>, std::map<std::string, int>> counts;
    std::map<std::pair<std::string, std::string>, double> time;
    for (const auto& c : cells) {
        ++counts[{c.seed, c.policy}][c.verdict];
        time[{c.seed, c.policy}] += c.medianMs;
    }
    md << "| Guesses | Policy | Verified | Other verdicts | Total time (s) |\n|---|---|---|---|---|\n";
    for (const auto& [key, verdicts] : counts) {
        int total = 0;
        std::string others;
        for (const auto& [verdict, n] : verdicts) {
            total += n;
            if (verdict != "verified") others += (others.empty() ? "" : ", ") + std::to_string(n) + " " + verdict;
        }
        const auto it = verdicts.find("verified");
        md << "| " << key.first << " | " << key.second << " | " << (it == verdicts.end() ? 0 : it->second) << "/" << total
           << " | " << others << " | " << std::fixed << std::setprecision(1) << time[key] / 1000.0 << " |\n";
    }
    md << "\n| Model | Guesses | Policy | Verdict | Time (ms) | Block evaluations | Property calls | Detail |\n"
          "|---|---|---|---|---|---|---|---|\n";
    for (const auto& c : cells)
        md << "| " << c.label << " | " << c.seed << (c.control ? " (none shipped)" : "") << " | " << c.policy << " | "
           << c.verdict << " | " << std::fixed << std::setprecision(1) << c.medianMs << " | " << c.blockEvaluations << " | "
           << c.propertyCalls << " | " << c.detail << " |\n";
}

}  // namespace

Settings readSettings() {
    Settings s;
    auto env = [](const char* name) -> std::string {
        const char* v = std::getenv(name);
        return v ? v : "";
    };
    if (const auto v = env("COOLSOLVE_BENCH_POLICIES"); !v.empty()) s.policies = splitCommas(v);
    if (const auto v = env("COOLSOLVE_BENCH_SEEDS"); !v.empty()) s.seeds = splitCommas(v);
    if (const auto v = env("COOLSOLVE_BENCH_REPEATS"); !v.empty()) s.repeats = std::max(1, std::atoi(v.c_str()));
    if (const auto v = env("COOLSOLVE_BENCH_LIMIT"); !v.empty()) s.limitSeconds = std::atof(v.c_str());
    s.keepConf = env("COOLSOLVE_BENCH_CONF") == "1";
    s.output = env("COOLSOLVE_BENCH_OUT");
    return s;
}

std::vector<Cell> run(const std::vector<Case>& cases, const Settings& settings) {
    std::vector<Cell> cells;
    for (const auto& c : cases) {
        const bool control = !fs::exists((c.folder / c.file).replace_extension(".initials"));
        // The root of reference: the seeded Solve of this build, when it is verified and has the expected value
        Values reference;
        auto expectedDeviation = [&](const Values& values) {
            const auto it = c.expectedVariable.empty() ? values.end() : values.find(c.expectedVariable);
            return it == values.end() ? -1.0 : std::abs(it->second / c.expectedValue - 1.0) * 100.0;
        };
        {
            const Scratch scratch(c, "with");
            const auto r = runOnce(c, scratch.folder / c.file, "solve", settings);
            const double dev = expectedDeviation(r.values);
            if (r.verdict == "verified" && dev <= c.expectedTolerancePercent) reference = r.values;
        }
        for (const auto& seed : settings.seeds)
            for (const auto& policy : settings.policies) {
                const Scratch scratch(c, seed);
                Cell cell;
                cell.label = c.label;
                cell.seed = seed;
                cell.policy = policy;
                cell.control = control;
                std::vector<double> times;
                RunOutcome r;
                for (int k = 0; k < settings.repeats; ++k) {
                    r = runOnce(c, scratch.folder / c.file, policy, settings);
                    times.push_back(r.ms);
                    if (r.verdict == "timeout") break;
                }
                std::sort(times.begin(), times.end());
                cell.medianMs = times[times.size() / 2];
                cell.verdict = r.verdict;
                cell.detail = r.detail;
                cell.iterations = r.iterations;
                cell.blockEvaluations = r.blockEvaluations;
                cell.propertyCalls = r.propertyCalls;
                cell.expectedDeviationPercent = expectedDeviation(r.values);
                std::tie(cell.worstVariable, cell.worstDeviation) = worstDeviation(r.values, reference);
                if (cell.verdict == "verified" &&
                    (cell.expectedDeviationPercent > c.expectedTolerancePercent || cell.worstDeviation > 1e-2)) {
                    cell.verdict = "wrong-root";
                    std::ostringstream os;
                    os << cell.worstVariable << " off by " << std::setprecision(3) << cell.worstDeviation * 100.0 << " %";
                    cell.detail = os.str();
                }
                std::cout << std::left << std::setw(44) << cell.label << std::setw(9) << seed << std::setw(11) << policy
                          << std::setw(13) << cell.verdict << std::right << std::fixed << std::setprecision(1) << std::setw(10)
                          << cell.medianMs << " ms " << std::setw(8) << cell.blockEvaluations << " evals  " << cell.detail
                          << std::defaultfloat << std::endl;
                cells.push_back(cell);
            }
    }
    writeReports(cells, settings);
    return cells;
}

}  // namespace policybench

namespace {

/// The 13 examples that need their guesses (docs/solver_roadmap.md §3.2).
const std::vector<std::string> kHardSet = {
    "cooling_tower", "cooling_tower2", "orc_co2", "humidair2", "chemical_equilibrium_octane", "scroll_compressor",
    "piston_compressor", "refrigeration_compressor", "cooling_coil", "orc_extraction", "heat_pump_MSTh_SB_R10",
    "internal_combustion_engine_cpbar", "exchangers2"};

}  // namespace

TEST_CASE("Policy benchmark: Solve and Try Harder on the examples", "[.][policy-benchmark]") {
    fs::path dir = "../examples";
    if (const char* env = std::getenv("COOLSOLVE_EXAMPLES_DIR")) dir = env;
    if (!fs::exists(dir)) SKIP("Examples directory not found: " << dir.string());
    std::set<std::string> wanted;
    if (const char* env = std::getenv("COOLSOLVE_BENCH_MODELS"); env && *env)
        for (const auto& name : policybench::splitCommas(env)) {
            if (name == "hard") wanted.insert(kHardSet.begin(), kHardSet.end());
            else wanted.insert(name);
        }
    const auto settings = policybench::readSettings();

    std::vector<policybench::Case> cases;
    for (const auto& entry : fs::directory_iterator(dir)) {
        if (!entry.is_regular_file() || entry.path().extension() != ".eescode") continue;
        const std::string stem = entry.path().stem().string();
        if (!wanted.empty() && !wanted.count(stem)) continue;
        policybench::Case c;
        c.label = stem;
        c.folder = dir;
        c.file = entry.path().filename().string();
        if (!settings.keepConf)
            c.copy = [](const fs::path& from, const fs::path& to) {
                for (const auto& f : fs::directory_iterator(from))
                    if (f.is_regular_file() && f.path().filename() != "coolsolve.conf")
                        fs::copy_file(f.path(), to / f.path().filename());
            };
        if (const auto it = EXPECTED_SOLUTIONS.find(c.file); it != EXPECTED_SOLUTIONS.end()) {
            c.expectedVariable = it->second.variableName;
            c.expectedValue = it->second.expectedValue;
            c.expectedTolerancePercent = it->second.tolerancePercent;
        }
        cases.push_back(std::move(c));
    }
    std::sort(cases.begin(), cases.end(), [](const auto& a, const auto& b) { return a.label < b.label; });
    REQUIRE(!cases.empty());
    policybench::run(cases, settings);
}
