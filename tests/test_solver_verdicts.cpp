/**
 * False successes (docs/solver_roadmap.md §7, §12): models without a solution, or whose first stall is none, on which the
 * solver once reported a success. Whatever changes in the solver, none may come back.
 *
 * Run with: ./coolsolve_tests "[false-success]"
 */
#include "run_model.h"
#include "coolsolve/physical_bounds.h"
#include "coolsolve/parser.h"
#include <catch2/generators/catch_generators.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <cmath>

using namespace coolsolve;
using Catch::Matchers::WithinAbs;
using Catch::Matchers::WithinRel;

namespace {
void tryHarder(SolverOptions& options) { options.deepSearch = true; }
}  // namespace

TEST_CASE("False success: an equation without a real root fails, whatever its scale", "[false-success][solver]") {
    const bool harder = GENERATE(false, true);
    const std::string model = GENERATE("1 + 0.001*(x-1)^2 = 0.9995\n",                       // min |F| = 5E-4 at x = 1
                                       "1000 + (x-1)^2 = 999.5\n",
                                       "y = x\n1E-12*(y + x^2 + 1) = 0\n",                    // tiny coefficients
                                       "(x-1)^2 + (y-1)^2 + 1 = 0\n(x-1)^2 + 2*(y-1)^2 + 2 = 0\n");
    INFO(model << (harder ? "Try Harder" : "Solve"));
    const auto run = runText(model, harder ? tryHarder : std::function<void(SolverOptions&)>{});
    CHECK_FALSE(run.success);
    CHECK_FALSE(run.result().errorMessage.empty());
}

TEST_CASE("False success: a tiny equation is solved, not taken for noise", "[false-success][solver]") {
    const auto run = runText("y = x\n1E-12*(y + x^2 - 1) = 0\n");
    REQUIRE(run.success);
    CHECK_THAT(run["x"], WithinRel(0.5 * (std::sqrt(5.0) - 1.0), 1e-8));
}

TEST_CASE("False success: the status and the point of a result agree at the iteration limit", "[false-success][solver]") {
    const int limit = GENERATE(1, 2);
    const auto linear = runText("x + y = 4\nx - y = 2\n", [&](SolverOptions& o) { o.maxIterations = limit; });
    CHECK(linear.success);   // one step solves it: exhausted only if the last point is no root
    CHECK_THAT(linear["x"], WithinAbs(3.0, 1e-9));
    const auto far = runText("x^3 + y = 1E6\nx - y^3 = 2\n", [&](SolverOptions& o) { o.maxIterations = limit; });
    const bool root = std::abs(std::pow(far["x"], 3) + far["y"] - 1e6) < 1e-3 && std::abs(far["x"] - std::pow(far["y"], 3) - 2.0) < 1e-6;
    CHECK(far.success == root);
    CHECK((far.result().status == SolverStatus::Success) == far.success);
}

TEST_CASE("False success: a value that is not finite is an error at its source", "[false-success][solver]") {
    const auto run = runText("a = exp(1000)\nb = 2*a\n");
    CHECK_FALSE(run.success);
    INFO(run.result().errorMessage);
    CHECK(run.result().errorMessage.find("a") != std::string::npos);
    CHECK(run.result().status == SolverStatus::EvaluationError);
}

TEST_CASE("False success: a variable that no equation determines is an error, also beside a redundant equation", "[false-success][solver]") {
    // TO is a misspelt T_0, and C is given twice: three equations, three unknowns, and TO was 1, its default guess
    const auto run = runText("C = 1000\nC = 1000\nT = TO + 5\n");
    CHECK_FALSE(run.success);
    const std::string message = run.runner->getAnalysisResult().errorMessage;
    INFO(message);
    CHECK(message.find("no equation determines TO:") != std::string::npos);
    CHECK(message.find("C = 1000.000000 (line 1)") != std::string::npos);
    CHECK(message.find("C = 1000.000000 (line 2)") != std::string::npos);
    CHECK(message.find("TO + 5") == std::string::npos);   // not one of those that are too many

    const auto dynamic = runText("y = 1 + INTEGRAL(rate, t, 0, 1, 0.25)\nrate = -y\nz = 2*y\nz = 2*y\nw = u\n");
    CHECK_FALSE(dynamic.success);
    INFO(dynamic.result().errorMessage);
    CHECK(dynamic.result().errorMessage.find("no equation determines u:") != std::string::npos);
}

TEST_CASE("False success: no value of a trajectory is infinite, undefined or invented", "[false-success][integral]") {
    const std::string method = GENERATE("EulerExplicit", "EulerImplicit", "RK4", "RK45", "BDF");
    const auto march = [&](const std::string& model) {
        return runText(model, [&](SolverOptions& o) { o.integralMethod = method; });
    };
    const struct { std::string model, cause; } wrong[] = {
        {"y = 1 + INTEGRAL(exp(1000), t, 0, 1, 0.25)\n", "integrand of y is not a finite number"},
        {"den = 0\ny = 1/den + INTEGRAL(rate, t, 0, 1, 0.25)\nrate = 1\n", "initial value of y is not a finite number"},
        {"y = y0 + INTEGRAL(rate, t, 0, 1, 0.25)\nrate = 1\n", "not square"},   // nothing defines y0: it was 1
        // As many equations as unknowns, thanks to one given twice: TO, a misspelt T_0, was 1
        {"y = y0 + INTEGRAL(rate, t, 0, 1, 0.25)\nrate = 1\nrate = 1\n", "no equation determines y0:"},
        {"T_0 = 300\nC = 1000\nC = 1000\nT_x = TO + INTEGRAL(dTdt, time, 0, 10, 1)\ndTdt = 5000/C\n", "no equation determines TO:"},
        {"C = 1\nC = 1\ny = 1 + INTEGRAL(rate, t, 0, 1, 0.25)\nrate = 2*k\n", "no equation determines k:"},
        {"C = 1\nC = 1\ny = y0 + 2*INTEGRAL(rate, t, 0, 1, 0.25)\nrate = 1\n", "no equation determines y0:"},
        {"y = 1E308 + INTEGRAL(rate, t, 0, 1, 0.25)\nrate = 1.7E308\n", "y is not a finite number at t="}};
    for (const auto& c : wrong) {
        const auto run = march(c.model);
        INFO(method << "\n" << c.model << run.result().errorMessage);
        CHECK_FALSE(run.success);
        CHECK(run.result().errorMessage.find(c.cause) != std::string::npos);
        CHECK(run.result().errorMessage.find("__int") == std::string::npos);   // no internal name
    }

    // rate is infinite at y = 1, the default guess of a state: nothing is solved there. (y - 1)^2 = 299^2 + 2 t
    const auto valid = march("y_0 = abs(-300)\nt_end = 2*y_0/y_0\ny = y_0 + INTEGRAL(rate, t, 0, t_end, 0.25)\nrate = 1/(y - 1)\n");
    INFO(method << ": " << valid.result().errorMessage);
    REQUIRE(valid.success);
    CHECK_THAT(valid["y"], WithinAbs(1.0 + std::sqrt(299.0 * 299.0 + 4.0), 1e-7));
}

TEST_CASE("An output of a march without a value at a row leaves its cell empty", "[integral][solver]") {
    // eta = 0/0 at the first row, and eta_pc reads it. q_dot, a plain variable, is the integrand: it is solved at every stage
    const std::string method = GENERATE("EulerExplicit", "EulerImplicit", "RK4", "RK45", "BDF");
    const auto march = [&](const std::string& model) {
        return runText(model, [&](SolverOptions& o) { o.integralMethod = method; });
    };
    const std::string engine = "Q = INTEGRAL(q_dot, t, 0, 1, 0.25)\nW = INTEGRAL(0.4*q_dot, t, 0, 1, 0.25)\nq_dot = 1 + t\n";
    const auto run = march(engine + "eta = W/Q\neta_pc = 100*eta\n$IntegralTable t Q eta eta_pc\n");
    INFO(method << ": " << run.result().errorMessage);
    REQUIRE(run.success);
    if (method != "EulerExplicit" && method != "EulerImplicit") CHECK_THAT(run["Q"], WithinAbs(1.5, 1e-6));   // integralRelTol
    CHECK_THAT(run["eta_pc"], WithinAbs(40.0, 1e-9));
    CHECK(run.diagnostic("I003").find("eta has no value at t=0") != std::string::npos);
    const IntegralTable& table = run.runner->getIntegralResult().table;
    for (const char* name : {"eta", "eta_pc"}) {
        CHECK(std::isnan(table.column(name).front()));
        for (size_t row = 1; row < table.column(name).size(); ++row) CHECK_THAT(table.column(name)[row], WithinAbs(name == std::string("eta") ? 0.4 : 40.0, 1e-9));
    }

    // not at the last row, the solution of the model, nor in what an integrand reads
    const struct { std::string model, cause; } wrong[] = {{engine + "late = Q/(1 - t)\nlater = 2*late\n", "at t=1: late is not a finite number"},
                                                          {engine + "z = INTEGRAL(r, t, 0, 1, 0.25)\nr = W/Q\n", "at t=0"}};
    for (const auto& c : wrong) {
        const auto failed = march(c.model);
        INFO(failed.result().errorMessage);
        CHECK_FALSE(failed.success);
        CHECK(failed.result().errorMessage.find(c.cause) != std::string::npos);
    }
}

TEST_CASE("False success: a row of a trajectory that cannot be solved is not published", "[false-success][integral]") {
    // f has no value at t = 0.5, where no step of BDF ends: the row there held the z of t = 0.25
    const auto run = runText("FUNCTION f(t)\n f := t\n IF (t = 0.5) THEN CALL ERROR('no value')\nEND\n"
                             "y = 1 + INTEGRAL(rate, t, 0, 1)\nrate = -y\nz = f(t)\n$IntegralTable t:0.25 y z\n",
                             [](SolverOptions& o) { o.integralMethod = "BDF"; });
    CHECK_FALSE(run.success);
    INFO(run.result().errorMessage);
    CHECK(run.result().errorMessage.find("at t=0.5") != std::string::npos);
    CHECK(run.result().errorMessage.find("no value") != std::string::npos);
}

TEST_CASE("The runner refuses a solution that fails the check, and says why", "[false-success][solver]") {
    // 300 C is above the critical point: the solver works with a penalty value, the check meets CoolProp's error
    const auto run = runText("h = enthalpy(R134a, T=300, x=0)\n");
    CHECK_FALSE(run.success);
    CHECK(run.result().status == SolverStatus::CheckFailed);
    CHECK_FALSE(run.runner->getCheckResult().allSatisfied);
    INFO(run.result().errorMessage);
    CHECK(run.result().errorMessage.find("CoolProp evaluation failed in final solution") != std::string::npos);
}

TEST_CASE("Physical bounds follow from the equations of a model", "[physical-bounds][solver]") {
    const auto boundsOf = [](const std::string& code) {
        const auto parsed = EESParser().parse(code);
        REQUIRE(parsed.success);
        return PhysicalBounds(IR::fromAST(parsed.program));
    };
    SECTION("states of property calls") {
        const auto bounds = boundsOf("h = enthalpy(R134a, T=T_1, P=p_1)\nv = volume(R134a, T=T_1, P=p_1)\nT_1 = 20 + dT\np_1 = 1E5\ndT = 3\n");
        CHECK_FALSE(bounds.violation("T_1", -300.0).empty());
        CHECK(bounds.violation("T_1", -100.0).empty());
        CHECK_FALSE(bounds.violation("p_1", -1.0).empty());
        CHECK_FALSE(bounds.violation("v", -0.1).empty());
        CHECK(bounds.violation("h", -1E6).empty());    // the reference state is arbitrary
        CHECK(bounds.violation("dT", -500.0).empty());   // no property call takes it
    }
    SECTION("humid air") {
        const auto bounds = boundsOf("w_1 = humrat(AirH2O, T=T_1, P=1E5, R=phi)\nT_1 = 20\nphi = 0.5\nphi_2 = relhum(AirH2O, T=T_1, P=1E5, w=w_1)\n");
        CHECK_FALSE(bounds.violation("w_1", -0.001).empty());
        CHECK_FALSE(bounds.violation("phi", 1.2).empty());
        CHECK(bounds.violation("phi", 0.5).empty());
        CHECK(bounds.violation("phi_2", 1.2).empty());   // a model computes it to find whether water condenses
        CHECK(bounds.reflected("w_1", -0.002) > 0.0);
    }
    SECTION("fractions of a composition, not every variable of a sum") {
        const auto bounds = boundsOf("x_a + x_b + x_c = 1\nx_a = 0.2\nx_b = 0.3\n");
        CHECK_FALSE(bounds.violation("x_c", -0.1).empty());
        CHECK_FALSE(bounds.violation("x_c", 1.1).empty());
        CHECK(boundsOf("a + b = 5\na = 7\n").violation("b", -2.0).empty());
    }
}

TEST_CASE("Warning W003: a root that no physical state has", "[physical-bounds][solver]") {
    // x_a^2 = 0.04 has the roots 0.2 and -0.2; the guess leads to the negative one
    const std::string model = "x_a + x_b = 1\nx_a^2 + 0*x_b = 0.04\n";
    const auto negative = runText(model, {}, "x_a = -0.3\nx_b = 1.3\n");
    REQUIRE(negative.success);   // every equation is met: a warning, not an error
    CHECK_THAT(negative["x_a"], WithinAbs(-0.2, 1e-8));
    CHECK(negative.diagnostic("W003").find("x_a") != std::string::npos);

    const auto harder = runText(model, tryHarder, "x_a = -0.3\nx_b = 1.3\n");
    REQUIRE(harder.success);
    CHECK_THAT(harder["x_a"], WithinAbs(0.2, 1e-8));
    CHECK(harder.diagnostic("W003").empty());
    CHECK_FALSE(harder.diagnostic("V006").empty());
}

TEST_CASE("Try Harder does not recommend a root that is impossible, when it finds no other", "[physical-bounds][ladder][solver]") {
    const auto run = runText("x_a + x_b = 1\nx_a^3 = -0.008\n", tryHarder);
    REQUIRE(run.success);
    INFO(run.diagnostic("V006"));
    CHECK(run.diagnostic("V006").find("impossible value: x_a") != std::string::npos);
    CHECK(run.diagnostic("V006").find("Keep the solution") == std::string::npos);
}

TEST_CASE("A solution that the equations do not determine gives a warning with its variables and equations", "[solver][rank-loss]") {
    // three heat balances of a wall and the sum of its resistances: any area A solves them (examples/exchangers2.eescode)
    const std::string wall = "Q = 1000\nQ = A*50*(80 - T_w)\nQ = A*h_w*(T_w - 20)\nQ = A*U*(80 - 20)\n1/U = 1/50 + 1/h_w\n";
    const auto family = runText(wall, {}, "A = 1\nh_w = 100\nU = 30\nT_w = 40\n");
    REQUIRE(family.success);
    const std::string message = family.diagnostic("W004");
    INFO(message);
    for (const char* name : {"A", "h_w", "U", "T_w"}) CHECK(message.find(name) != std::string::npos);
    CHECK(message.find("1.000000 / U") != std::string::npos);
    // with the missing equation, or in a block that only looks badly scaled: nothing to say
    CHECK(runText(wall.substr(0, wall.rfind("1/U")) + "h_w = 100\n", {}, "A = 1\nU = 30\nT_w = 40\n").diagnostic("W004").empty());
    const auto scaled = runText("1E6*x + y = 3E6\nx - 1E-4*y = 2\n");
    REQUIRE(scaled.success);
    CHECK(scaled.diagnostic("W004").empty());
    // a string set by a CALL has a number that no equation determines
    const auto text = runText("PROCEDURE p(a : b, note$)\n  b = a^3\n  note$ = 'ok'\nEND\nCALL p(a : b, note$)\na + b = 10\n");
    REQUIRE(text.success);
    CHECK(text.diagnostic("W004").empty());
}
