/**
 * The keys of coolsolve.conf (src/option_keys.cpp): how a file is read, the texts that describe the keys (examples/coolsolve.conf
 * and the editor of the GUI), and the effect of each key on a solve.
 * Run from the build directory; the sources are expected in the folder above.
 *
 * Run with: ./coolsolve_tests "[config]"
 */
#include "run_model.h"
#include "coolsolve/option_keys.h"
#include <catch2/generators/catch_generators.hpp>
#include <algorithm>
#include <cstdlib>
#include <iostream>
#include <regex>
#include <set>
#include <sstream>

using namespace coolsolve;
namespace fs = std::filesystem;

namespace {

fs::path sourceDir() {
    const char* examples = std::getenv("COOLSOLVE_EXAMPLES_DIR");
    return examples && *examples ? fs::path(examples).parent_path() : fs::path("..");
}

std::string readText(const fs::path& path) {
    std::ifstream file(path);
    REQUIRE(file.is_open());
    return {std::istreambuf_iterator<char>(file), {}};
}

/// What is written to `std::cout` while it lives.
struct Printed {
    Printed() : before_(std::cout.rdbuf(text_.rdbuf())) {}
    ~Printed() { std::cout.rdbuf(before_); }
    std::string text() const { return text_.str(); }
private:
    std::ostringstream text_;
    std::streambuf* before_;
};

/// Read \p conf, the text of a coolsolve.conf, into \p options; the warnings.
std::string load(const std::string& conf, SolverOptions& options) {
    const fs::path path = fs::temp_directory_path() / ("coolsolve_test_config_" + std::to_string(std::random_device{}()) + ".conf");
    std::ofstream(path) << conf;
    options.confWarnings.clear();
    const bool read = loadSolverOptionsFromFile(path.string(), options);
    fs::remove(path);
    REQUIRE(read);
    std::string warnings;
    for (const std::string& warning : options.confWarnings) warnings += warning + "\n";
    return warnings;
}

SolverOptions loaded(const std::string& conf) {
    SolverOptions options;
    load(conf, options);
    return options;
}

const OptionKey* findKey(const std::string& name) {
    for (const OptionKey& key : optionKeys())
        if (name == key.name) return &key;
    return nullptr;
}

/// A value of the type that is not \p v.
bool otherThan(bool v) { return !v; }
int otherThan(int v) { return v + 1; }
double otherThan(double v) { return v + 1.0; }
std::string otherThan(const std::string& v) { return v + "?"; }
std::vector<SolverStrategy> otherThan(const std::vector<SolverStrategy>&) { return {}; }
template <class Enum>
Enum otherThan(Enum v) { return static_cast<Enum>(static_cast<int>(v) == 0 ? 1 : 0); }

/// True when the line `name = text` sets the option of \p key, and to its default.
bool setsTheDefault(const OptionKey& key, const std::string& text) {
    return std::visit([&](auto member) {
        SolverOptions options, defaults;
        optionValue(options, member) = otherThan(optionValue(defaults, member));
        load(std::string(key.name) + " = " + text + "\n", options);
        return optionValue(options, member) == optionValue(defaults, member);
    }, key.member);
}

/// A key as a text describes it: the default it gives, in the part for a tier.
struct Described {
    std::string key, value;
    OptionTier tier;
};

/// The matches of \p pattern (key, default) in \p text, whose parts for the next tiers start at the marks \p parts.
std::vector<Described> describedKeys(const std::string& text, const std::regex& pattern, const std::vector<std::string>& parts) {
    std::vector<Described> found;
    for (std::sregex_iterator it(text.begin(), text.end(), pattern), end; it != end; ++it) {
        int tier = 0;
        for (const std::string& mark : parts) {
            REQUIRE(text.find(mark) != std::string::npos);
            tier += static_cast<size_t>(it->position()) > text.find(mark);
        }
        found.push_back({(*it)[1], (*it)[2], static_cast<OptionTier>(tier)});
    }
    return found;
}

/// Every key of the tiers up to \p last is described once, with its default and in the part for its tier, and no other key.
void checkDescriptions(const std::vector<Described>& described, OptionTier last) {
    std::multiset<std::string> names;
    for (const Described& d : described) {
        INFO(d.key << " = " << d.value);
        names.insert(d.key);
        const OptionKey* key = findKey(d.key);
        CHECK(key != nullptr);   // no key, or a retired one
        if (!key) continue;
        CHECK(static_cast<int>(d.tier) == static_cast<int>(key->tier));
        CHECK(setsTheDefault(*key, d.value));
    }
    for (const OptionKey& key : optionKeys()) {
        INFO(key.name);
        CHECK(names.count(key.name) == (key.tier <= last ? 1 : 0));
    }
}

}  // namespace

TEST_CASE("examples/coolsolve.conf describes every key, with its default", "[config]") {
    const std::string text = readText(sourceDir() / "examples" / "coolsolve.conf");
    // `# key = default` alone on its line; the settings of the examples themselves are not comments
    checkDescriptions(describedKeys(text, std::regex(R"((?:^|\n)# (\w+) = ([^\n]*))"), {"\n# Expert", "\n# Appendix for developers"}),
                      OptionTier::Developer);
    SolverOptions options;
    CHECK(load(text, options) == "");   // no retired key, no wrong value
    CHECK(options.enableTearing);
}

TEST_CASE("The editor of the GUI shows the User and Expert keys, with their defaults", "[config][gui]") {
    const std::string text = readText(sourceDir() / "gui" / "src" / "components" / "ConfigEditor.tsx");
    checkDescriptions(describedKeys(text, std::regex(R"(\{ key: '(\w+)'[^\n]* defaultVal: '([^']*)')"), {"const EXPERT_GROUP"}),
                      OptionTier::Expert);
}

TEST_CASE("Reading a coolsolve.conf", "[config]") {
    SolverOptions options;
    CHECK_FALSE(loadSolverOptionsFromFile("/nonexistent/coolsolve.conf", options));

    CHECK(load("# maxIterations = 7\n\n  tolerance=1e-6  \r\n[solver]\nmaxIterations = 1e3\nmaxIterations = 99 # the last one\n", options) == "");
    CHECK(options.maxIterations == 99);
    CHECK(options.tolerance == 1e-6);
    CHECK(loaded("maxIterations = 1e3").maxIterations == 1000);
    CHECK(loaded("timeoutSeconds = 1.5").timeoutSeconds == 1.5);

    for (const char* yes : {"true", "1", "Yes"}) CHECK(loaded(std::string("enableTearing = ") + yes).enableTearing);
    for (const char* no : {"false", "0", "no"}) CHECK_FALSE(loaded(std::string("enableScaling = ") + no).enableScaling);
    CHECK(loaded("solverPipeline = lm, tr,ptc").solverPipeline ==
          std::vector<SolverStrategy>{SolverStrategy::LevenbergMarquardt, SolverStrategy::TrustRegion, SolverStrategy::PseudoTransient});
    CHECK(loaded("multiStartMode = in deep search").multiStartMode == MultiStartMode::InDeepSearch);
    CHECK(loaded("multiStartMode = off").multiStartMode == MultiStartMode::Never);
    // the grid of a tabular backend, as CoolProp 8.1 reads it
    CHECK(loaded("coolpropBackend = BICUBIC&HEOS?{\"grid\":{\"Nx\":60,\"Ny\":60}}").coolpropConfig.backend ==
          R"(BICUBIC&HEOS?{"grid":{"Nx":60,"Ny":60}})");
}

TEST_CASE("A wrong value in coolsolve.conf leaves the option as it is, with a warning", "[config]") {
    const std::string line = GENERATE(as<std::string>{}, "tolerance = small", "maxIterations = 2.5", "maxIterations = 1e300",
        "enableTearing = perhaps", "integralMethod = heun", "timeoutSeconds = -1", "threads = -2", "multiStartMaxRestarts = -3", "kinsolLineSearchAlpha = 1", "kinsolPicardOmega = 0",
        "kinsolAndersonRelaxation = 1.5", "solverPipeline = Newtown", "pipelineMode = both", "multiStartMode = banana",
        "kinsolGlobalStrategy = banana");
    INFO(line);
    const OptionKey* key = findKey(line.substr(0, line.find(' ')));
    REQUIRE(key);
    std::visit([&](auto member) {
        SolverOptions options, defaults;
        CHECK(load(line, options).find("coolsolve.conf: '") == 0);
        CHECK(optionValue(options, member) == optionValue(defaults, member));
    }, key->member);
}

TEST_CASE("Retired keys are accepted with a warning, and the former name of threads without one", "[config]") {
    for (const char* line : {"relativeTolerance = 1e-9", "lsRelaxedTolerance = 0.01", "deepSearchPipelineMode = parallel", "trEta = 0.1",
                             "tearingInnerIterations = 8", "multiStartEnabled = true", "debugReductionPath = /tmp/reduction.md"}) {
        INFO(line);
        SolverOptions options;
        CHECK(load(line, options).find("is deprecated and ignored") != std::string::npos);
        CHECK_FALSE(options.isMultiStartActive());
        CHECK(options.debugReductionPath.empty());   // a file that the client of a server would choose
        CHECK_FALSE(findKey(std::string(line).substr(0, std::string(line).find(' '))));
    }
    SolverOptions options;
    CHECK(load("multiStartNumCores = 2", options) == "");
    CHECK(options.threads == 2);
}

TEST_CASE("The warnings on a coolsolve.conf come with the result of the solve", "[config]") {
    const auto run = runText("x = 1\n", [](SolverOptions& options) { load("multiStartEnabled = true\nsolverPipeline = Newton, Newtown\n", options); });
    REQUIRE(run.success);
    CHECK(run.diagnostic("O001").find("write multiStartMode") != std::string::npos);
    CHECK(run.runner->getDiagnostics().size() == 2);
}

TEST_CASE("Defaults of Try Harder", "[config][deepsearch]") {
    SolverOptions options;
    CHECK(options.deepSearchPipeline.front() == SolverStrategy::PseudoTransient);
    CHECK_FALSE(options.isMultiStartActive());
    options.deepSearch = true;   // never read from a file
    CHECK(options.isMultiStartActive());
}

namespace {

/// The course of a solve, to the last bit: how it ends, the iterations of each block, the values, the property calls and
/// the steps in time. Two solves that differ in nothing here are the same.
std::string courseOf(const std::string& model, const std::string& conf) {
    const Printed printed;
    resetProfilingStats();
    const auto run = runText(model, [&](SolverOptions& options) {
        load(conf, options);
        applyCoolPropConfig(options.coolpropConfig);
    }, "", true);
    applyCoolPropConfig(CoolPropConfig{});

    std::ostringstream course;
    course << std::hexfloat << statusToString(run.result().status) << " " << run.result().totalIterations;
    for (const auto& [name, value] : run.result().variables) course << "\n" << name << " = " << value;
    for (const SolverTrace& trace : run.result().blockTraces) {
        course << "\n" << trace.solverType << " " << trace.reducedBlockSize;
        for (const auto& it : trace.iterations) course << " " << it.residualNorm << " " << it.stepNorm;
        for (const LadderStep& step : trace.ladder) course << "\n" << step.label;
    }
    const IntegralSolveResult& integral = run.runner->getIntegralResult();
    course << "\n" << integral.method << " " << integral.totalSteps << " " << integral.rhsEvaluations << "\n" << integral.table.toCSV();
    std::istringstream profile(getProfilingStatsString());
    for (std::string line; std::getline(profile, line);)
        if (line.find("derivative calls") != std::string::npos || line.find("Cache hits") != std::string::npos) course << "\n" << line;
    if (printed.text().find("Block ") != std::string::npos) course << "\nprints the iterations";
    return course.str();
}

/// A block of two equations that Newton solves in a few iterations with full steps and with shorter ones.
const char* const kCurved = "x^3 + y = 9\nx*y = 2\n";
/// Its root is far from the guess (1, 1), and Newton's first step goes far beyond it.
const char* const kFar = "x*y = 1E4\nx - 0.1*y^1.5 = 30\n";
/// A loop of four equations, each solved for its own variable: tearing and Partitioned apply.
const char* const kLoop = "a = 1 + 0.3*sin(b)\nb = 2 + 0.2*c\nc = 1 + 0.5*cos(d)\nd = 0.1*a^2 + 0.3*c\n";
/// Singular at the guess (1, 1); one of the new starts is the solution.
const char* const kNoStart = "1/x + 1/y = 20\nx*y = 0.01\n";
const char* const kProperties = "h = enthalpy(Water, T=T, P=2E5)\nh = 3E5\nP_s = pressure(R134a, T=T/3, x=0)\n";
/// The reduction takes y, which is given, out of the block of x and y.
const char* const kGivenOutput = "PROCEDURE cube(x : y)\n  y := x^3 + x\nEND\nCALL cube(x : y)\ny = 9\n";
/// A block with a property, and variables of very different sizes.
const char* const kBalance = "h = enthalpy(Water, T=T, P=2E5)\nQ = 0.5*(h - 1E5)\nQ = 40*(150 - T)^1.1\n";
const char* const kDynamic = "y = 1 + INTEGRAL(rate, t, 0, 1)\nrate = -5*y\n";

struct Effect {
    const char *key, *value;
    const char* model;
    std::string with = "";   ///< the other lines of the file
};

}  // namespace

TEST_CASE("Every key of coolsolve.conf changes the solve", "[config][option-effects]") {
    const std::string tr = "solverPipeline = TrustRegion\n", lm = "solverPipeline = LevenbergMarquardt\n",
        partitioned = "solverPipeline = Partitioned\n", bisection = "solverPipeline = BisectionND\n", kinsol = "solverPipeline = Kinsol\n",
        picard = kinsol + "kinsolGlobalStrategy = picard\n", anderson = kinsol + "kinsolGlobalStrategy = fp\n",
        tearing = "enableTearing = true\n", rk45 = "integralMethod = RK45\n", always = "multiStartMode = always\nthreads = 1\n";
    const std::vector<Effect> effects = {
        {"tolerance", "1e-2", kCurved},
        {"maxIterations", "2", kCurved},
        {"coolpropBackend", "PR", kProperties},
        {"coolpropUseAbstractState", "false", kProperties},
        {"coolpropEnableAnalyticalDerivatives", "false", kProperties},
        {"coolpropEnableSuperancillaries", "false", kProperties},
        {"coolpropCacheEnabled", "false", kProperties},
        {"integralMethod", "BDF", kDynamic},
        {"integralFixedStep", "0.1", kDynamic},
        {"integralMaxSteps", "10", kDynamic},
        {"integralRelTol", "1e-3", kDynamic, rk45},
        {"integralAbsTol", "1e-3", kDynamic, rk45},
        {"integralMinStep", "0.05", kDynamic, rk45},
        {"integralMaxStep", "0.01", kDynamic, rk45},
        {"integralRichardson", "true", kDynamic},
        {"integralOutputInterval", "0.25", kDynamic},
        {"solverPipeline", "TrustRegion", kCurved},
        {"multiStartMode", "always", kNoStart},
        {"enableTearing", "true", kLoop},
        {"enableSymbolicReduction", "true", kGivenOutput},
        {"enableEquationScaling", "true", kCurved},
        {"enableScaling", "false", kBalance},
        {"verbose", "true", kCurved},
        {"stepTolerance", "10", kLoop, bisection},
        {"lsAlpha", "0.45", kCurved},
        {"lsRho", "0.1", kCurved},
        {"lsMaxIterations", "1", kCurved},
        {"lsMinStep", "0.9", kCurved},
        {"lsNonMonotoneMemory", "1", kFar},
        {"broydenRecomputeInterval", "3", kCurved},
        {"trInitialRadius", "0.1", kCurved, tr},
        {"trMaxRadius", "20", kFar, tr},
        {"trShrinkFactor", "0.1", kCurved, tr},
        {"trGrowFactor", "4", kFar, tr},
        {"trAdaptiveRadius", "false", kCurved, tr},
        {"trBroydenRecomputeInterval", "4", kCurved, tr},
        {"trBroydenRestartRejects", "1", kCurved, tr + "trBroydenRecomputeInterval = 20\n"},
        {"lmInitialLambda", "10", kCurved, lm},
        {"lmMinLambda", "1", kCurved, lm},
        {"lmMaxLambda", "1e-2", kCurved, lm},
        {"lmNielsenUpdate", "false", kCurved, lm},
        {"lmLambdaIncrease", "3", kCurved, lm + "lmNielsenUpdate = false\n"},
        {"lmLambdaDecrease", "0.5", kCurved, lm + "lmNielsenUpdate = false\n"},
        {"lmGeodesicAcceleration", "false", kCurved, lm},
        {"partitionedMaxIterations", "2", kLoop, partitioned + "maxIterations = 1\n"},
        {"partitionedRelaxation", "0.9", kLoop, partitioned},
        {"partitionedMinDiagonal", "10", kLoop, partitioned},
        {"partitionedMinBlockSize", "5", kLoop, partitioned},
        {"tearingMinBlockSize", "5", kLoop, tearing},
        {"tearingMaxIterations", "1", kLoop, tearing},
        {"bisectionNDMaxBlockSize", "1", kCurved, bisection},
        {"bisectionNDIterFactor", "4", kLoop, bisection + "maxIterations = 20\n"},
        {"kinsolGlobalStrategy", "picard", kLoop, kinsol},
        {"kinsolLineSearchAlpha", "0.45", kCurved, kinsol},
        {"kinsolLineSearchMaxIters", "1", kCurved, kinsol},
        {"kinsolPicardOmega", "0.5", kLoop, picard},
        {"kinsolAndersonDepth", "0", kLoop, anderson},
        {"kinsolAndersonRelaxation", "0.5", kLoop, anderson},
        {"multiStartMaxRestarts", "0", kNoStart, always},
    };
    std::set<std::string> tested = {
        "timeoutSeconds", "threads", "deepSearchPipeline", "pipelineMode",   // below
        "coolpropChebyshevDensitySolver", "coolpropIncompChebyshevCaloric",   // [coolprop-config]
        "enableLatexReport", "latexCompiler",   // read by the program and the server, after the solve
    };
    for (const Effect& effect : effects) {
        INFO(effect.key << " = " << effect.value);
        const std::string without = courseOf(effect.model, effect.with);
        CHECK(without == courseOf(effect.model, effect.with));   // the comparison means something
        CHECK(without != courseOf(effect.model, effect.with + effect.key + " = " + effect.value + "\n"));
        tested.insert(effect.key);
    }
    for (const OptionKey& key : optionKeys()) {
        INFO(key.name);
        CHECK(tested.count(key.name) == 1);
    }
}

/// Two equations without a solution, and a method that goes on for \p iterations before it gives up (half a second for a million).
const char* const kNoSolution = "x = y^2 + 1\ny = x^2 + 1\n";
std::string slowPartitioned(const std::string& iterations) {
    return "partitionedMinBlockSize = 2\npartitionedRelaxation = 1e-7\npartitionedMaxIterations = " + iterations + "\nmultiStartMode = never\n";
}

TEST_CASE("timeoutSeconds stops Solve, and the attempts of Try Harder", "[config][option-effects][deadline]") {
    const auto run = [](const std::string& methods, bool tryHarder) {
        return runText(kNoSolution, [&](SolverOptions& options) {
            load(slowPartitioned("1000000") + methods + "\ntimeoutSeconds = 0.05\n", options);
            options.deepSearch = tryHarder;
        }, "", true);
    };
    const auto solve = run("solverPipeline = Partitioned", false);
    CHECK(solve.result().status == SolverStatus::TimedOut);
    CHECK(solve.result().errorMessage.find("timeoutSeconds = 0.05") != std::string::npos);
    // an attempt may take a part of the time that is left
    const LadderStep last = run("deepSearchPipeline = Partitioned", true).result().blockTraces.front().ladder.back();
    CHECK(last.label == "Partitioned");
    CHECK(last.status == SolverStatus::TimedOut);
}

TEST_CASE("The parallel pipeline runs at most `threads` methods at a time", "[config][option-effects][parallel]") {
    // Partitioned with tiny steps takes a thousand times the iterations of Newton, but it is the first: alone on its thread
    // it gives the solution; with a second thread Newton wins, after BisectionND, which refuses the block at once.
    const std::string conf = "pipelineMode = parallel\nsolverPipeline = Partitioned, BisectionND, Newton\nbisectionNDMaxBlockSize = 2\n"
                             "partitionedRelaxation = 0.002\npartitionedMaxIterations = 100000\n";
    const auto winner = [&](const std::string& threads) {
        const auto run = runText(kLoop, [&](SolverOptions& options) { load(conf + "threads = " + threads + "\n", options); }, "", true);
        REQUIRE(run.success);
        return run.result().blockTraces.front().solverType;
    };
    CHECK(winner("1") == "Partitioned");
    CHECK(winner("2") == "Newton");
}

TEST_CASE("Try Harder makes its attempts on `threads` threads", "[config][option-effects][deepsearch]") {
    // The time of the attempts together, over that of the solve: below 1 when they come one after the other
    const auto overlap = [](const std::string& threads) {
        const auto run = runText(kNoSolution, [&](SolverOptions& options) {
            load(slowPartitioned("5000") + "deepSearchPipeline = Partitioned, Partitioned, Partitioned, Partitioned\nthreads = " + threads + "\n", options);
            options.deepSearch = true;
        }, "", true);
        double together = 0.0;
        for (const LadderStep& step : run.result().blockTraces.front().ladder) together += step.milliseconds;
        UNSCOPED_INFO(threads << ": " << together << " ms of " << run.runner->getTiming().solve_time_ms);
        return together / run.runner->getTiming().solve_time_ms;
    };
    CHECK(overlap("1") < 1.0);
    CHECK(overlap("4") > 1.2);
}

TEST_CASE("Try Harder uses the methods of deepSearchPipeline", "[config][option-effects][deepsearch]") {
    const auto attempts = [](const std::string& methods) {
        std::set<std::string> labels;
        const auto run = runText("(x-1)^2 + (y-1)^2 + 1 = 0\n(x-1)^2 + 2*(y-1)^2 + 2 = 0\n", [&](SolverOptions& options) {
            load("multiStartMode = never\ndeepSearchPipeline = " + methods + "\n", options);
            options.deepSearch = true;
        }, "", true);
        for (const LadderStep& step : run.result().blockTraces.front().ladder) labels.insert(step.label);
        return labels;
    };
    CHECK(attempts("TrustRegion").count("TrustRegion") == 1);
    CHECK(attempts("LevenbergMarquardt").count("TrustRegion") == 0);
}
