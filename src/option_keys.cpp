/**
 * @file option_keys.cpp
 * @brief The table of the keys of `coolsolve.conf`, and the reading of a file into SolverOptions.
 */
#include "coolsolve/option_keys.h"
#include "coolsolve/integral/integrator.h"
#include <algorithm>
#include <cctype>
#include <cmath>
#include <fstream>
#include <map>
#include <sstream>

namespace coolsolve {

namespace {

bool notNegative(const std::string& v) { return std::stod(v) >= 0.0; }
bool positive(const std::string& v) { return std::stod(v) > 0.0; }
bool insideUnit(const std::string& v) { return positive(v) && std::stod(v) < 1.0; }
bool upToOne(const std::string& v) { return positive(v) && std::stod(v) <= 1.0; }
bool integralMethod(const std::string& v) {
    IntegratorOptions::Method method;
    return parseIntegralMethod(v, method);
}

/// The keys of older files that no longer have an effect: what decides instead.
const std::map<std::string, std::string>& retiredKeys() {
    static const std::map<std::string, std::string> keys = {
        {"relativeTolerance", "a block is solved when its equations meet the tolerance, or at their rounding noise, however far "
                              "from the solution it started"},
        {"lsRelaxedTolerance", "a stalled iteration is a solution only at the rounding noise of the equations"},
        {"deepSearchPipelineMode", "Try Harder runs its attempts on the number of threads that `threads` gives"},
        {"tearingInnerIterations", "the equations that follow from the tear variables are solved in one pass"},
        {"multiStartEnabled", "write multiStartMode = always, deepsearch or never"},
        {"trEta", "the trust region accepts the steps that lower the residual (lsNonMonotoneMemory)"},
        {"enableSymbolicReduction", "the decomposition into blocks takes out what the model gives; enableTearing makes the blocks smaller"},
        {"debugReductionPath", "it named the report of the symbolic reduction, which no longer exists"},
        {"multiStartMaxRestarts", "Try Harder runs all its starts, within its time"},
    };
    return keys;
}

std::string trimmed(const std::string& s) {
    const auto start = s.find_first_not_of(" \t\r\n");
    return start == std::string::npos ? "" : s.substr(start, s.find_last_not_of(" \t\r\n") - start + 1);
}

std::string lowered(std::string s) {
    std::transform(s.begin(), s.end(), s.begin(), [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
    return s;
}

// parseValue: the value that `text` stands for; false, or an exception of std::stod, when it stands for none

bool parseValue(const std::string& text, double& out) {
    out = std::stod(text);
    return true;
}

bool parseValue(const std::string& text, int& out) {
    const double v = std::stod(text);   // 1e3 is 1000
    if (!(std::abs(v) < 2e9) || v != std::floor(v)) return false;
    out = static_cast<int>(v);
    return true;
}

bool parseValue(const std::string& text, bool& out) {
    const std::string s = lowered(text);
    out = s == "true" || s == "yes" || (s != "false" && s != "no" && std::stoi(s) != 0);
    return true;
}

bool parseValue(const std::string& text, std::string& out) {
    out = text;
    return true;
}

bool parseValue(const std::string& text, std::vector<SolverStrategy>& out, std::vector<std::string>& warnings) {
    out.clear();
    std::istringstream names(text);
    for (std::string name; std::getline(names, name, ',');) {
        SolverStrategy strategy;
        name = trimmed(name);
        if (parseStrategy(name, strategy)) out.push_back(strategy);
        else if (!name.empty()) warnings.push_back("coolsolve.conf: '" + name + "' is not a solver; left out of the list");
    }
    return !out.empty();
}

bool parseValue(const std::string& text, SolverPipelineMode& out) {
    const std::string s = lowered(text);
    out = s == "parallel" ? SolverPipelineMode::Parallel : SolverPipelineMode::Sequential;
    return s == "parallel" || s == "sequential";
}

bool parseValue(const std::string& text, MultiStartMode& out) { return parseMultiStartMode(text, out); }

bool parseValue(const std::string& text, KinsolGlobalStrategy& out) {
    const std::string s = lowered(text);
    if (s == "linesearch" || s == "line_search" || s == "ls" || s == "newton") out = KinsolGlobalStrategy::LineSearch;
    else if (s == "picard" || s == "richardson") out = KinsolGlobalStrategy::Picard;
    else if (s == "fp" || s == "fixedpoint" || s == "fixed_point" || s == "anderson") out = KinsolGlobalStrategy::FixedPoint;
    else return false;
    return true;
}

template <class T>
bool parseValue(const std::string& text, T& out, std::vector<std::string>&) { return parseValue(text, out); }

/// Set the option of \p key to the value written \p text; false, and the option as it was, when that is no value of the key.
bool setOption(SolverOptions& options, const OptionKey& key, const std::string& text) {
    try {
        return std::visit([&](auto member) {
            auto& option = optionValue(options, member);
            auto value = option;
            if (!parseValue(text, value, options.confWarnings) || (key.valid && !key.valid(text))) return false;
            option = value;
            return true;
        }, key.member);
    } catch (const std::exception&) {   // not a number
        return false;
    }
}

}  // namespace

const std::vector<OptionKey>& optionKeys() {
    using O = SolverOptions;
    using C = CoolPropConfig;
    constexpr OptionTier User = OptionTier::User, Expert = OptionTier::Expert, Developer = OptionTier::Developer;
    static const std::vector<OptionKey> keys = {
        {"tolerance", User, &O::tolerance},
        {"maxIterations", User, &O::maxIterations},
        {"timeoutSeconds", User, &O::timeoutSeconds, notNegative},
        {"threads", User, &O::threads, notNegative},
        {"coolpropBackend", User, &C::backend},
        {"coolpropUseAbstractState", User, &C::useAbstractState},
        {"coolpropEnableAnalyticalDerivatives", User, &C::enableAnalyticalDerivatives},
        {"coolpropEnableSuperancillaries", User, &C::enableSuperancillaries},
        {"coolpropChebyshevDensitySolver", User, &C::chebyshevDensitySolver},
        {"coolpropIncompChebyshevCaloric", User, &C::incompChebyshevCaloric},
        {"integralMethod", User, &O::integralMethod, integralMethod},
        {"integralFixedStep", User, &O::integralFixedStep},
        {"integralMaxSteps", User, &O::integralMaxSteps},
        {"integralRelTol", User, &O::integralRelTol},
        {"integralAbsTol", User, &O::integralAbsTol},
        {"integralMinStep", User, &O::integralMinStep},
        {"integralMaxStep", User, &O::integralMaxStep},
        {"integralRichardson", User, &O::integralRichardson},
        {"integralOutputInterval", User, &O::integralOutputInterval},
        {"enableLatexReport", User, &O::enableLatexReport},
        {"latexCompiler", User, &O::latexCompiler},

        {"solverPipeline", Expert, &O::solverPipeline},
        {"deepSearchPipeline", Expert, &O::deepSearchPipeline},
        {"multiStartMode", Expert, &O::multiStartMode},
        {"enableTearing", Expert, &O::enableTearing},
        {"enableEquationScaling", Expert, &O::enableEquationScaling},
        {"enableScaling", Expert, &O::enableScaling},

        {"verbose", Developer, &O::verbose},
        {"pipelineMode", Developer, &O::pipelineMode},
        {"stepTolerance", Developer, &O::stepTolerance},
        {"coolpropCacheEnabled", Developer, &C::cacheEnabled},
        {"lsAlpha", Developer, &O::lsAlpha},
        {"lsRho", Developer, &O::lsRho},
        {"lsMaxIterations", Developer, &O::lsMaxIterations},
        {"lsMinStep", Developer, &O::lsMinStep},
        {"lsNonMonotoneMemory", Developer, &O::lsNonMonotoneMemory},
        {"broydenRecomputeInterval", Developer, &O::broydenRecomputeInterval},
        {"trInitialRadius", Developer, &O::trInitialRadius},
        {"trMaxRadius", Developer, &O::trMaxRadius},
        {"trShrinkFactor", Developer, &O::trShrinkFactor},
        {"trGrowFactor", Developer, &O::trGrowFactor},
        {"trAdaptiveRadius", Developer, &O::trAdaptiveRadius},
        {"trBroydenRecomputeInterval", Developer, &O::trBroydenRecomputeInterval},
        {"trBroydenRestartRejects", Developer, &O::trBroydenRestartRejects},
        {"lmInitialLambda", Developer, &O::lmInitialLambda},
        {"lmMinLambda", Developer, &O::lmMinLambda},
        {"lmMaxLambda", Developer, &O::lmMaxLambda},
        {"lmNielsenUpdate", Developer, &O::lmNielsenUpdate},
        {"lmLambdaIncrease", Developer, &O::lmLambdaIncrease},
        {"lmLambdaDecrease", Developer, &O::lmLambdaDecrease},
        {"lmGeodesicAcceleration", Developer, &O::lmGeodesicAcceleration},
        {"partitionedMaxIterations", Developer, &O::partitionedMaxIterations},
        {"partitionedRelaxation", Developer, &O::partitionedRelaxation},
        {"partitionedMinDiagonal", Developer, &O::partitionedMinDiagonal},
        {"partitionedMinBlockSize", Developer, &O::partitionedMinBlockSize},
        {"tearingMinBlockSize", Developer, &O::tearingMinBlockSize},
        {"tearingMaxIterations", Developer, &O::tearingMaxIterations},
        {"bisectionNDMaxBlockSize", Developer, &O::bisectionNDMaxBlockSize},
        {"bisectionNDIterFactor", Developer, &O::bisectionNDIterFactor},
        {"kinsolGlobalStrategy", Developer, &O::kinsolGlobalStrategy},
        {"kinsolLineSearchAlpha", Developer, &O::kinsolLineSearchAlpha, insideUnit},
        {"kinsolLineSearchMaxIters", Developer, &O::kinsolLineSearchMaxIters},
        {"kinsolPicardOmega", Developer, &O::kinsolPicardOmega, positive},
        {"kinsolAndersonDepth", Developer, &O::kinsolAndersonDepth},
        {"kinsolAndersonRelaxation", Developer, &O::kinsolAndersonRelaxation, upToOne},
    };
    return keys;
}

bool loadSolverOptionsFromFile(const std::string& path, SolverOptions& options) {
    std::ifstream file(path);
    if (!file.is_open()) return false;
    for (std::string line; std::getline(file, line);) {
        const auto eq = line.find('=');
        std::string name = trimmed(line.substr(0, eq));
        if (eq == std::string::npos || name.empty() || name[0] == '#') continue;
        const std::string text = trimmed(line.substr(eq + 1));
        if (name == "multiStartNumCores") name = "threads";   // its name up to version 0.5

        const auto retired = retiredKeys().find(name);
        if (retired != retiredKeys().end()) {
            options.confWarnings.push_back("coolsolve.conf: " + name + " is deprecated and ignored: " + retired->second);
            continue;
        }
        const auto key = std::find_if(optionKeys().begin(), optionKeys().end(), [&](const OptionKey& k) { return name == k.name; });
        if (key != optionKeys().end() && !setOption(options, *key, text))
            options.confWarnings.push_back("coolsolve.conf: '" + text + "' is not a value of " + name + "; ignored");
    }
    return true;
}

}  // namespace coolsolve
