/**
 * *Try Harder* (src/solver_ladder.cpp), its starts spread over the thermodynamic states (src/solver_starts.cpp) and
 * pseudo-transient continuation (src/solver_ptc.cpp).
 *
 * Run with: ./coolsolve_tests "[ladder]"
 */
#include "expected_solutions.h"
#include "run_model.h"
#include "coolsolve/parser.h"
#include "coolsolve/solver_starts.h"
#include "coolsolve/variable_inference.h"
#include <catch2/generators/catch_generators.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <iterator>
#include <thread>

using namespace coolsolve;
using Catch::Matchers::WithinAbs;
using Catch::Matchers::WithinRel;

namespace {

void tryHarder(SolverOptions& options) { options.deepSearch = true; }

/// A pump fed from a condenser whose subcooling is unknown: its state, its work and the temperature after it are one block,
/// which Newton does not solve with every temperature at the same guess.
const char* const kPump = R"(
P_h = 2E6
P_l = 2E5
eta_p = 0.6
M = 1
T_3 = t_sat(R245fa, P=P_l) - DT_sc
h_3 = enthalpy(R245fa, T=T_3, P=P_l)
V_dot = M*volume(R245fa, T=T_3, P=P_l)
W = V_dot*(P_h - P_l)/eta_p
h_4 = h_3 + W/M
T_4 = temperature(R245fa, h=h_4, P=P_h)
T_4 - T_3 = 0.15*DT_sc^1.5
)";

/// A counter-flow heat exchanger between two streams of known inlets, closed by its logarithmic mean difference.
const char* const kExchanger = R"(
T_h_su = 90
T_c_su = 15
M_h = 0.5
M_c = 0.7
AU = 3000
p = 2E5
h_h_su = enthalpy(Water, T=T_h_su, P=p)
h_c_su = enthalpy(Water, T=T_c_su, P=p)
h_h_ex = enthalpy(Water, T=T_h_ex, P=p)
h_c_ex = enthalpy(Water, T=T_c_ex, P=p)
Q = M_h*(h_h_su - h_h_ex)
Q = M_c*(h_c_ex - h_c_su)
Q = AU*DTlm
DTlm = ((T_h_su - T_c_ex) - (T_h_ex - T_c_su))/ln((T_h_su - T_c_ex)/(T_h_ex - T_c_su))
)";

}  // namespace

TEST_CASE("Pseudo-transient continuation finds a root and no other point", "[ladder][ptc][solver]") {
    const auto ptcOnly = [](SolverOptions& o) { o.solverPipeline = {SolverStrategy::PseudoTransient}; };
    const auto run = runText("x^3 + y = 9\nx*y = 2\n", ptcOnly);
    REQUIRE(run.success);
    CHECK_THAT(std::pow(run["x"], 3) + run["y"], WithinAbs(9.0, 1e-7));
    CHECK_THAT(run["x"] * run["y"], WithinAbs(2.0, 1e-7));
    CHECK_FALSE(runText("(x-1)^2 + (y-1)^2 + 1 = 0\n(x-1)^2 + 2*(y-1)^2 + 2 = 0\n", ptcOnly).success);
}

TEST_CASE("Try Harder solves what Solve does not, says how, and always gives the same root", "[ladder][solver]") {
    REQUIRE_FALSE(runText(kPump).success);
    const int threads = GENERATE(1, 2, 8);
    const auto run = runText(kPump, [&](SolverOptions& o) { o.deepSearch = true; o.threads = threads; });
    REQUIRE(run.success);
    CHECK(run["DT_sc"] > 0.0);
    CHECK_THAT(run["T_4"] - run["T_3"], WithinRel(0.15 * std::pow(run["DT_sc"], 1.5), 1e-6));
    INFO(run.diagnostic("V006"));
    CHECK(run.diagnostic("V006").find("Try Harder solved block") != std::string::npos);

    // The attempt that wins is the first in the order of the ladder, on one thread as on several
    static std::string firstWinner;
    static double firstW = 0.0;
    std::string winner;
    for (const auto& block : run.result().blockResults)
        if (!block.ladder.empty()) {
            CHECK(block.ladder.back().status == SolverStatus::Success);
            winner = block.ladder.back().label;
        }
    if (firstWinner.empty()) { firstWinner = winner; firstW = run["W"]; }
    CHECK(winner == firstWinner);
    CHECK(run["W"] == firstW);
}

TEST_CASE("Try Harder leaves alone what Solve solves", "[ladder][solver]") {
    const std::string model = "x + y^2 = 5\nx*y = 2\nz = x + 1\n";
    const auto solve = runText(model);
    const auto harder = runText(model, tryHarder);
    REQUIRE(solve.success);
    REQUIRE(harder.success);
    CHECK(harder["x"] == solve["x"]);   // the same iterations, to the last bit
    CHECK(harder.result().totalIterations == solve.result().totalIterations);
    CHECK(harder.diagnostic("V006").empty());
}

TEST_CASE("Try Harder solves examples without their guess values, on the right root", "[ladder][examples][solver]") {
    // One model for each kind of hard start: spread states (cycle, humid air), a trivial root to refuse (tower), one state
    // for the whole block (compressor)
    const std::string model = GENERATE("orc_extraction", "humidair2", "cooling_tower", "scroll_compressor");
    const char* env = std::getenv("COOLSOLVE_EXAMPLES_DIR");
    std::ifstream file(std::filesystem::path(env ? env : "../examples") / (model + ".eescode"));
    if (!file) SKIP("the examples are not here");
    const std::string code{std::istreambuf_iterator<char>(file), {}};
    INFO(model);
    REQUIRE_FALSE(runText(code).success);
    const auto run = runText(code, tryHarder);
    REQUIRE(run.success);
    const ExpectedSolution& expected = EXPECTED_SOLUTIONS.at(model + ".eescode");
    CHECK_THAT(run[expected.variableName], WithinRel(expected.expectedValue, 0.01));
}

TEST_CASE("Try Harder keeps to its budget and stops with the solve", "[ladder][deadline][solver]") {
    const auto start = std::chrono::steady_clock::now();
    const auto run = runText("(x-1)^2 + (y-1)^2 + 1 = 0\n(x-1)^2 + 2*(y-1)^2 + 2 = 0\n",
                             [](SolverOptions& o) { o.deepSearch = true; o.timeoutSeconds = 2; });
    CHECK_FALSE(run.success);
    CHECK(std::chrono::steady_clock::now() - start < std::chrono::seconds(5));
}

TEST_CASE("The time limit and Stop also end an evaluation that lasts", "[ladder][deadline][solver]") {
    // One evaluation of the function takes hours
    const std::string endless = R"(
FUNCTION endless(x)
n := 0
REPEAT
  m := 0
  REPEAT
    m := m + 1 STATEMENT
  UNTIL (m > 99000)
  n := n + 1
UNTIL (n > 99000)
endless := x + n
END
)";
    const std::string statement = GENERATE(as<std::string>{}, "", "+ 0*enthalpy(Water, T=20+m/1000, P=1E5)");
    std::string function = endless;
    function.replace(function.find(" STATEMENT"), 10, statement);
    const std::string equations = GENERATE(as<std::string>{}, "y = endless(2)\n",                                  // explicit
                                           "x^3 + x = endless(x)\n",                                              // one unknown
                                           "x^3 + y = endless(y)\ny^3 + x = 5\n",                                 // a loop
                                           "y = 1 + integral(dydt, t, 0, 1, 0.1)\ndydt = endless(y)\n");       // a trajectory
    const bool tryHarder = GENERATE(false, true), byUser = GENERATE(false, true);
    INFO(equations << (tryHarder ? "Try Harder" : "Solve") << (byUser ? ", stopped" : ", time limit"));

    std::atomic<bool> cancel{false};
    const auto start = std::chrono::steady_clock::now();
    std::thread user([&] {
        if (!byUser) return;
        std::this_thread::sleep_for(std::chrono::milliseconds(100));
        cancel = true;
    });
    const auto run = runText(function + equations, [&](SolverOptions& o) {
        o.deepSearch = tryHarder;
        o.cancelToken = &cancel;
        if (!byUser) o.timeoutSeconds = 0.1;
    });
    user.join();
    CHECK_FALSE(run.success);
    CHECK(run.result().status == (byUser ? SolverStatus::Cancelled : SolverStatus::TimedOut));
    CHECK(run.result().errorMessage.find(kEvaluationInterrupted) == std::string::npos);
    CHECK(std::chrono::steady_clock::now() - start < std::chrono::seconds(10));
}

TEST_CASE("The spread starts give each state its own temperature, inside the known range", "[ladder][starts][solver]") {
    IR ir = IR::fromAST(EESParser().parse(kExchanger).program);
    inferVariables(ir);
    initializeVariables(ir);
    const auto analysis = StructuralAnalyzer::analyze(ir);
    REQUIRE(analysis.success);
    const auto* block = &analysis.blocks.front();
    for (const auto& b : analysis.blocks)
        if (b.size() > block->size()) block = &b;
    REQUIRE(block->size() > 1);
    SystemEvaluator evaluator(ir, analysis);
    evaluator.initializeFromGuesses();
    evaluator.setVariableValue("T_h_su", 90.0);
    evaluator.setVariableValue("T_c_su", 15.0);
    evaluator.setVariableValue("p", 2e5);
    const auto isKnown = [&](const std::string& name) {
        return std::find(block->variables.begin(), block->variables.end(), name) == block->variables.end();
    };
    const auto starts = spreadStarts(ir, block->equationIds, block->variables, evaluator.getAllVariables(), isKnown, 4);
    REQUIRE(starts.size() == 4);
    const auto position = [&](const std::string& name) {
        const auto it = std::find_if(block->variables.begin(), block->variables.end(),
                                     [&](const std::string& v) { return !CaseInsensitiveLess{}(v, name) && !CaseInsensitiveLess{}(name, v); });
        REQUIRE(it != block->variables.end());
        return it - block->variables.begin();
    };
    const auto& first = starts.front();
    const double hot = first.x[position("T_h_ex")], cold = first.x[position("T_c_ex")];
    CHECK(hot != cold);
    for (const double T : {hot, cold}) {
        CHECK(T >= 15.0);
        CHECK(T <= 90.0);
    }
    CHECK(first.fromState[position("T_h_ex")]);
    CHECK_FALSE(first.fromState[position("Q")]);
    // the enthalpy is that of the temperature
    CHECK_THAT(first.x[position("h_h_ex")], WithinRel(4186.0 * hot, 0.02));
}
