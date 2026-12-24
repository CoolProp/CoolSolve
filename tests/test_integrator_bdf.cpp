/**
 * @file test_integrator_bdf.cpp
 * @brief The variable-order BDF integrator and the Newton iteration it shares with EulerImplicit
 *        (docs/solver_roadmap.md §6.1, step 6).
 *
 * - BDF against analytical solutions, its error following the tolerance, a stiff problem in few steps, its
 *   interpolant, a new history at another point, the rejection of a step whose iteration does not converge.
 * - The march of IntegralSolver with BDF: rows at an output interval solved at the interpolated states, the count
 *   of the algebraic solves, a point solved once.
 * - EulerImplicit: a weighted test, a Jacobian kept from step to step, the full Newton iteration across a kink.
 */
#include "integrator_test_util.h"
#include "coolsolve/integral/integral_solver.h"
#include "coolsolve/integral/integrator.h"
#include "coolsolve/ir.h"
#include "coolsolve/parser.h"
#include "coolsolve/structural_analysis.h"
#include "coolsolve/variable_inference.h"

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>

#include <cmath>
#include <stdexcept>

using namespace coolsolve;
using namespace coolsolve::test;
using Catch::Matchers::ContainsSubstring;
using Catch::Matchers::WithinAbs;
using Catch::Matchers::WithinRel;

namespace {

/// dy/dt = -y, counting the evaluations
RHSFunction decay(int* evaluations = nullptr) {
    return [evaluations](double, const Eigen::VectorXd& y) {
        if (evaluations) ++*evaluations;
        return Eigen::VectorXd(-y);
    };
}

Eigen::VectorXd one(double value) {
    Eigen::VectorXd y(1);
    y(0) = value;
    return y;
}

/// A model parsed, with its IR and analysis, kept alive with the solver built on it.
struct Model {
    Program program;
    std::unique_ptr<IR> ir;
    StructuralAnalysisResult analysis;
};

std::unique_ptr<Model> buildModel(const std::string& src) {
    auto m = std::make_unique<Model>();
    EESParser parser;
    auto pr = parser.parse(src);
    REQUIRE(pr.success);
    m->program = std::move(pr.program);
    m->ir = std::make_unique<IR>(IR::fromAST(m->program));
    inferVariables(*m->ir);
    initializeVariables(*m->ir);
    m->analysis = StructuralAnalyzer::analyze(*m->ir);
    return m;
}

}  // namespace

// ============================================================================
// BDF on analytical solutions
// ============================================================================

TEST_CASE("BDF: names, factory and parsing", "[integrator][bdf]") {
    auto ig = createIntegrator(IntegratorOptions::BDF);
    CHECK(std::string(ig->name()) == "BDF");
    CHECK(methodToString(IntegratorOptions::BDF) == "BDF");
    IntegratorOptions::Method m = IntegratorOptions::RK4;
    CHECK(parseIntegralMethod("bdf", m));
    CHECK(m == IntegratorOptions::BDF);
    m = IntegratorOptions::RK4;
    CHECK(parseIntegralMethod("NDF", m));
    CHECK(m == IntegratorOptions::BDF);
    CHECK_FALSE(parseIntegralMethod("bdf2", m));
}

TEST_CASE("BDF: dy/dt = -y, the error follows the tolerance", "[integrator][bdf]") {
    const double exact = std::exp(-4.0);
    double previousError = 1.0;
    int previousEvaluations = 0;
    for (double relTol : {1e-3, 1e-5, 1e-7, 1e-9}) {
        auto ig = createIntegrator(IntegratorOptions::BDF);
        IntegratorOptions opt;
        opt.relTol = relTol;
        opt.absTol = relTol * 1e-3;
        int evaluations = 0, taken = 0, rejected = 0;
        const double yEnd = marchAdaptive(*ig, 0.0, 4.0, one(1.0), decay(&evaluations), 0.5, opt, &taken, &rejected)(0);
        const double error = std::abs(yEnd - exact) / exact;
        INFO("relTol " << relTol << ": error " << error << ", " << taken << " steps, " << rejected << " rejected, "
                       << evaluations << " evaluations");
        CHECK(error < 50.0 * relTol);
        CHECK(error < previousError);
        CHECK(evaluations > previousEvaluations);
        previousError = error;
        previousEvaluations = evaluations;
    }
}

TEST_CASE("BDF: coupled harmonic oscillator, higher orders", "[integrator][bdf]") {
    RHSFunction f = [](double, const Eigen::VectorXd& y) {
        Eigen::VectorXd r(2);
        r(0) = y(1);
        r(1) = -y(0);
        return r;
    };
    auto ig = createIntegrator(IntegratorOptions::BDF);
    IntegratorOptions opt;
    opt.relTol = 1e-8;
    opt.absTol = 1e-11;
    Eigen::VectorXd y0(2);
    y0 << 0.0, 1.0;
    int taken = 0;
    const Eigen::VectorXd yEnd = marchAdaptive(*ig, 0.0, 2.0, y0, f, 0.1, opt, &taken);
    CHECK_THAT(yEnd(0), WithinAbs(std::sin(2.0), 1e-6));
    CHECK_THAT(yEnd(1), WithinAbs(std::cos(2.0), 1e-6));
    // An order-1 method needs about 1/sqrt(1e-8) = 1e4 steps for this accuracy: the order rises
    INFO(taken << " steps");
    CHECK(taken < 1000);
}

TEST_CASE("BDF: a stiff problem in few steps, where RK45 is held by stability", "[integrator][bdf]") {
    // y' = -1000 (y - cos t): the solution follows cos t after a transient of 1/1000; RK45 is limited to h ~ 3e-3
    RHSFunction f = [](double t, const Eigen::VectorXd& y) { return Eigen::VectorXd(-1000.0 * (y.array() - std::cos(t))); };
    IntegratorOptions opt;
    opt.relTol = 1e-6;
    opt.absTol = 1e-9;
    opt.maxSteps = 100000;
    int bdfSteps = 0, rkSteps = 0;
    auto bdf = createIntegrator(IntegratorOptions::BDF);
    const double yBdf = marchAdaptive(*bdf, 0.0, 5.0, one(0.0), f, 0.1, opt, &bdfSteps)(0);
    auto rk = createIntegrator(IntegratorOptions::RK45);
    const double yRk = marchAdaptive(*rk, 0.0, 5.0, one(0.0), f, 0.1, opt, &rkSteps)(0);
    // y(t) = cos t + 1e-3 sin t - (1 + ...) e^{-1000 t}, to 1e-6: the steady part
    const double exact = (1e6 * std::cos(5.0) + 1e3 * std::sin(5.0)) / (1e6 + 1.0);
    INFO("BDF " << bdfSteps << " steps, RK45 " << rkSteps << " steps");
    CHECK_THAT(yBdf, WithinAbs(exact, 1e-5));
    CHECK_THAT(yRk, WithinAbs(exact, 1e-5));
    CHECK(bdfSteps * 5 < rkSteps);
}

TEST_CASE("BDF: the interpolant of the last step", "[integrator][bdf]") {
    auto ig = createIntegrator(IntegratorOptions::BDF);
    IntegratorOptions opt;
    opt.relTol = 1e-8;
    opt.absTol = 1e-11;
    Eigen::VectorXd yq;
    CHECK_FALSE(ig->denseOutput(0.0, yq));   // no step yet

    const RHSFunction f = decay();
    double t = 0.0, h = 0.1;
    Eigen::VectorXd y = one(1.0);
    int checked = 0;
    while (t < 3.0) {
        const StepResult sr = ig->step(t, y, f, std::min(h, 3.0 - t), opt);
        h = sr.nextStep;
        if (!sr.accepted) continue;
        const double tPrev = t;
        t += sr.stepTaken;
        y = sr.yNew;
        REQUIRE(ig->denseOutput(t, yq));
        CHECK_THAT(yq(0), WithinRel(y(0), 1e-12));   // the interpolant passes through the new point
        const double tMid = 0.5 * (tPrev + t);
        REQUIRE(ig->denseOutput(tMid, yq));
        CHECK_THAT(yq(0), WithinRel(std::exp(-tMid), 1e-6));
        ++checked;
    }
    CHECK(checked > 5);
}

TEST_CASE("BDF: a point other than the end of the last step starts a new history", "[integrator][bdf]") {
    IntegratorOptions opt;
    auto used = createIntegrator(IntegratorOptions::BDF);
    StepResult sr;
    do sr = used->step(0.0, one(1.0), decay(), 0.1, opt);
    while (!sr.accepted);
    // Another point: the same step as a fresh integrator, bit for bit
    auto fresh = createIntegrator(IntegratorOptions::BDF);
    const StepResult a = used->step(5.0, one(2.0), decay(), 0.1, opt);
    const StepResult b = fresh->step(5.0, one(2.0), decay(), 0.1, opt);
    CHECK(a.accepted == b.accepted);
    CHECK(a.stepTaken == b.stepTaken);
    CHECK(a.yNew(0) == b.yNew(0));
}

TEST_CASE("BDF: the first step is chosen from f, within the step proposed", "[integrator][bdf]") {
    IntegratorOptions opt;
    opt.relTol = 1e-6;
    opt.absTol = 1e-9;
    auto ig = createIntegrator(IntegratorOptions::BDF);
    const StepResult sr = ig->step(0.0, one(1.0), decay(), 10.0, opt);
    CHECK(sr.accepted);
    CHECK(sr.stepTaken < 0.1);   // not the 10 proposed: an error of 1e-6 needs a short first step at order 1
    CHECK(sr.stepTaken > 0.0);
    auto small = createIntegrator(IntegratorOptions::BDF);
    CHECK(small->step(0.0, one(1.0), decay(), 1e-5, opt).stepTaken == 1e-5);   // never more than proposed
}

TEST_CASE("BDF: a step whose iteration fails is rejected and halved, with the reason", "[integrator][bdf]") {
    // The right-hand side cannot be evaluated above y = 1.5: a step that tries it is rejected
    RHSFunction f = [](double, const Eigen::VectorXd& y) {
        if (y(0) > 1.5) throw RhsEvaluationError("Algebraic solve failed at y > 1.5");
        return Eigen::VectorXd(Eigen::VectorXd::Constant(1, 1.0));
    };
    IntegratorOptions opt;
    auto ig = createIntegrator(IntegratorOptions::BDF);
    StepResult sr = ig->step(0.0, one(1.0), f, 1e-3, opt);
    REQUIRE(sr.accepted);
    sr = ig->step(sr.stepTaken, sr.yNew, f, 1.0, opt);   // to y = 2, beyond the limit
    CHECK_FALSE(sr.accepted);
    CHECK(sr.nextStep == 0.5);
    CHECK_THAT(sr.rejectReason, ContainsSubstring("Algebraic solve failed at y > 1.5"));
}

TEST_CASE("BDF and EulerImplicit: the Newton test is weighted, a large state converges at once", "[integrator][bdf]") {
    // y ~ 1e6: an absolute test would take every iteration of every step
    IntegratorOptions opt;
    int evaluations = 0, steps = 0, rejected = 0;
    auto bdf = createIntegrator(IntegratorOptions::BDF);
    const double yBdf = marchAdaptive(*bdf, 0.0, 1.0, one(1.0e6), decay(&evaluations), 0.01, opt, &steps, &rejected)(0);
    CHECK_THAT(yBdf, WithinRel(1.0e6 * std::exp(-1.0), 1e-5));
    INFO("BDF: " << evaluations << " evaluations for " << steps << " steps, " << rejected << " rejected");
    CHECK(evaluations <= 3 * (steps + rejected) + 5);

    evaluations = 0;
    auto euler = createIntegrator(IntegratorOptions::EulerImplicit);
    const double yEuler = marchFixed(*euler, 0.0, 1.0, one(1.0e6), decay(&evaluations), 100, opt)(0);
    CHECK_THAT(yEuler, WithinRel(1.0e6 * std::pow(1.0 / 1.01, 100), 1e-9));
    INFO("EulerImplicit: " << evaluations << " evaluations for 100 steps");
    CHECK(evaluations <= 3 * 100 + 1);   // one Jacobian, then a predictor and two iterations per step
}

// ============================================================================
// EulerImplicit on the Newton iteration of BDF
// ============================================================================

TEST_CASE("EulerImplicit: the Jacobian is kept from step to step", "[integrator][euler]") {
    int evaluations = 0;
    auto ig = createIntegrator(IntegratorOptions::EulerImplicit);
    IntegratorOptions opt;
    const Eigen::VectorXd y = marchFixed(*ig, 0.0, 1.0, one(1.0), decay(&evaluations), 100, opt);
    CHECK_THAT(y(0), WithinRel(std::pow(1.0 / 1.01, 100), 1e-9));
    // One Jacobian (1 column) at the first step, then a predictor and two iterations per step
    CHECK(evaluations <= 3 * 100 + 1);
}

TEST_CASE("EulerImplicit: across a kink of f, the full Newton iteration converges", "[integrator][euler]") {
    // f = g(t) - 50 max(y - 1, 0), g = 10 from t = 1: the predictor (y = 0.5, where f = 0) is below the kink, the
    // solution above it. With the slope of the predictor (0), the simplified iteration oscillates; at every iterate,
    // it converges.
    RHSFunction f = [](double t, const Eigen::VectorXd& y) {
        Eigen::VectorXd r(1);
        r(0) = (t >= 1.0 ? 10.0 : 0.0) - 50.0 * std::max(y(0) - 1.0, 0.0);
        return r;
    };
    auto ig = createIntegrator(IntegratorOptions::EulerImplicit);
    IntegratorOptions opt;
    const StepResult sr = ig->step(0.0, one(0.5), f, 1.0, opt);
    REQUIRE(sr.accepted);
    CHECK_THAT(sr.yNew(0), WithinRel(60.5 / 51.0, 1e-9));   // y = 0.5 + 10 - 50 (y - 1)
}

// ============================================================================
// The march of IntegralSolver with BDF
// ============================================================================

TEST_CASE("Integral march with BDF: rows solved at the interpolated states, evaluations counted", "[integral][bdf]") {
    // dy/dt = -k y with k = 0.5 from an algebraic block; w is an algebraic variable of the state
    auto m = buildModel(
        "y = 1 + integral(dydt, t, 0, 10)\n"
        "k^3 + k = 0.625\n"
        "dydt = -k*y\n"
        "w = 2*y + t\n"
        "$IntegralTable t:0.5 y dydt w\n");
    IntegralSolver solver(m->program, *m->ir, m->analysis, SolverOptions{});
    IntegratorOptions opt;
    opt.method = IntegratorOptions::BDF;
    opt.relTol = 1e-8;
    opt.absTol = 1e-11;
    const IntegralSolveResult r = solver.solve(opt);
    REQUIRE(r.success);
    CHECK(r.method == "BDF");
    CHECK(r.rhsEvaluations > r.totalSteps);
    REQUIRE(r.table.numRows() == 21);
    for (size_t i = 0; i < r.table.numRows(); ++i) {
        const double t = 0.5 * static_cast<double>(i);
        INFO("t = " << t);
        const double y = r.table.interpolate("y", t);
        CHECK_THAT(y, WithinRel(std::exp(-0.5 * t), 1e-6));
        // Every column of a row is that of the model solved at the interpolated state, not interpolated
        CHECK_THAT(r.table.interpolate("dydt", t), WithinRel(-0.5 * y, 1e-12));
        CHECK_THAT(r.table.interpolate("w", t), WithinRel(2.0 * y + t, 1e-12));
    }
    // Far fewer steps than rows of a fixed method at the same accuracy
    CHECK(r.totalSteps < 200);
    CHECK_THAT(r.algebraicResult.variables.at("y"), WithinRel(std::exp(-5.0), 1e-6));
}

TEST_CASE("Integral march: the algebraic solves are counted, and a point is solved once", "[integral][bdf]") {
    IntegratorOptions opt;
    const auto march = [&](const std::string& src, IntegratorOptions::Method method) {
        auto m = buildModel(src);
        opt.method = method;
        IntegralSolver solver(m->program, *m->ir, m->analysis, SolverOptions{});
        return solver.solve(opt);
    };
    // The row at the end of a step is the start of the next one: three solves for the other stages of RK4
    const std::string model = "y = 1 + integral(dydt, t, 0, 1, 0.25)\ndydt = -y\n";
    IntegralSolveResult r = march(model, IntegratorOptions::RK4);
    REQUIRE(r.success);
    CHECK(r.rhsEvaluations == 4 * 3);
    CHECK(r.rowEvaluations == 5);
    CHECK(r.jacobianEvaluations == 0);

    // RK45: the last stage of an accepted step is its row and the start of the next step: six solves (at most: the
    // last two stages of a very short step can be one point). After a rejection, the point solved last is another
    // one, and the start is solved again
    r = march("y = 1 + integral(dydt, t, 0, 1)\ndydt = -IF(t, 0.5, 1, 1, 50)*y\n", IntegratorOptions::RK45);
    REQUIRE(r.success);
    REQUIRE(r.rejectedSteps > 0);
    CHECK(r.rhsEvaluations <= 6 * (r.totalSteps + r.rejectedSteps) + r.rejectedSteps);
    CHECK(r.rhsEvaluations > 6 * (r.totalSteps + r.rejectedSteps));
    CHECK(r.rowEvaluations <= 2);   // the first point, and the last where t + h is the upper limit to rounding only
    CHECK_THAT(r.algebraicResult.variables.at("y"), WithinAbs(std::exp(-25.5), 1e-6));

    for (auto method : {IntegratorOptions::BDF, IntegratorOptions::EulerImplicit}) {
        INFO(methodToString(method));
        r = march(model, method);
        REQUIRE(r.success);
        CHECK(r.jacobianEvaluations > 0);
        CHECK(r.jacobianEvaluations < r.rhsEvaluations);
    }

    // A solve that fails is counted: the two stages at t = 0.5, one point as f does not depend on y, then t = 1
    r = march("FUNCTION f(t)\n  IF (t > 0.9) THEN CALL ERROR('no value')\n  f := 1\nEND\n"
              "y = integral(dydt, t, 0, 1, 1)\ndydt = f(t)\n", IntegratorOptions::RK4);
    CHECK_FALSE(r.success);
    CHECK(r.rhsEvaluations == 2);
    CHECK(r.rowEvaluations == 1);
}

TEST_CASE("Integral march with BDF: a row that cannot be solved is an error, with its time", "[integral][bdf]") {
    // f raises an error at t = 0.5 only, which no step of BDF reaches: the row there, at the interpolated state, does
    const std::string routine =
        "FUNCTION f(t)\n"
        "  f := t\n"
        "  IF (t = 0.5) THEN CALL ERROR('no value at t = XXXF1', t)\n"
        "END\n";
    auto m = buildModel(routine +
        "y = 1 + integral(dydt, t, 0, 1)\n"
        "dydt = -y\n"
        "z = f(t)\n"
        "$IntegralTable t:0.25 y z\n");
    IntegralSolver solver(m->program, *m->ir, m->analysis, SolverOptions{});
    IntegratorOptions opt;
    opt.method = IntegratorOptions::BDF;
    const IntegralSolveResult r = solver.solve(opt);
    CHECK_FALSE(r.success);
    CHECK_THAT(r.errorMessage, ContainsSubstring("at t=0.5"));
    CHECK_THAT(r.errorMessage, ContainsSubstring("no value at t = 0.5"));
    REQUIRE(r.table.numRows() == 2);   // t = 0 and 0.25: the row at 0.5 would hold the z of another time
    CHECK_THAT(r.table.column("z").back(), WithinRel(0.25, 1e-12));
}

TEST_CASE("Integral march with BDF: an exhausted budget is an error, not a truncated success", "[integral][bdf]") {
    auto m = buildModel("y = 1 + integral(dydt, t, 0, 10)\ndydt = -50*y\n");
    IntegralSolver solver(m->program, *m->ir, m->analysis, SolverOptions{});
    IntegratorOptions opt;
    opt.method = IntegratorOptions::BDF;
    opt.maxSteps = 2;
    const IntegralSolveResult r = solver.solve(opt);
    CHECK_FALSE(r.success);
    CHECK_THAT(r.errorMessage, ContainsSubstring("before reaching the upper limit"));

    // With a step in the model the budget is at least that of its steps (1000 here), whatever integralMaxSteps
    auto stepped = buildModel("y = 1 + integral(dydt, t, 0, 10, 0.01)\ndydt = -50*y\n");
    IntegralSolver steppedSolver(stepped->program, *stepped->ir, stepped->analysis, SolverOptions{});
    CHECK(steppedSolver.solve(opt).success);
}

TEST_CASE("Integral march with BDF and RK45: a state that starts at 0 on a jump of the right-hand side",
          "[integral][bdf]") {
    // dy/dt jumps by 0.2 % as y leaves 0 (the start of examples/ice_storage_tank): the error control lets the first
    // step pass only where absTol dominates the weight of y, many orders below 1e-9 of the interval
    auto m = buildModel("y = integral(dydt, t, 0, 50000)\ndydt = IF(y, 1.002E6, 1E6)\n");
    for (auto method : {IntegratorOptions::BDF, IntegratorOptions::RK45}) {
        INFO(methodToString(method));
        IntegralSolver solver(m->program, *m->ir, m->analysis, SolverOptions{});
        IntegratorOptions opt;
        opt.method = method;
        const IntegralSolveResult r = solver.solve(opt);
        REQUIRE(r.success);
        CHECK_THAT(r.algebraicResult.variables.at("y"), WithinRel(1.002e6 * 50000.0, 1e-5));
        CHECK(r.totalSteps + r.rejectedSteps < 300);
    }
}

TEST_CASE("Integral march with RK45 and BDF: the minimum step is tried before giving up", "[integral][bdf]") {
    const auto march = [](const std::string& model, IntegratorOptions::Method method, double minStep, double absTol) {
        auto m = buildModel(model);
        IntegralSolver solver(m->program, *m->ir, m->analysis, SolverOptions{});
        IntegratorOptions opt;
        opt.method = method;
        opt.minStep = minStep;
        opt.absTol = absTol;
        return solver.solve(opt);
    };
    // The first trial step, 0.2, is rejected; the steps at the minimum are accepted
    const std::string decays = "y = 1 + integral(dydt, t, 0, 1, 0.2)\ndydt = -2.5*y\n";
    const IntegralSolveResult rk = march(decays, IntegratorOptions::RK45, 0.1, 1e-9);
    INFO(rk.errorMessage);
    REQUIRE(rk.success);
    CHECK(rk.totalSteps == 10);
    CHECK(rk.rejectedSteps >= 1);
    CHECK_THAT(rk.algebraicResult.variables.at("y"), WithinAbs(0.08208508, 1e-8));

    // BDF shortens its step below 0.01 where the input switches on: 0.01 passes
    const std::string switched = "y = 1 + integral(dydt, t, 0, 1)\ndydt = IF(t, 0.5, 0, 100, 100)\n";
    const IntegralSolveResult bdf = march(switched, IntegratorOptions::BDF, 0.01, 0.3);
    INFO(bdf.errorMessage);
    REQUIRE(bdf.success);
    CHECK_THAT(bdf.algebraicResult.variables.at("y"), WithinAbs(51.0, 0.5));

    // A step rejected at the minimum itself ends the march, with the reason
    for (auto method : {IntegratorOptions::RK45, IntegratorOptions::BDF}) {
        INFO(methodToString(method));
        const IntegralSolveResult r = march(decays, method, 0.15, 1e-9);
        CHECK_FALSE(r.success);
        CHECK(r.rejectedSteps <= 2);
        CHECK_THAT(r.errorMessage, ContainsSubstring("Step size dropped below minimum (0.15) at t="));
        CHECK_THAT(r.errorMessage, ContainsSubstring("times the tolerance"));
    }

    // The last step, at the minimum, is longer than it by the rounding of 1 - 0.9: rejected, it is not tried again
    const std::string late = "y = 1 + integral(dydt, t, 0, 1)\ndydt = IF(t, 0.95, 0, 1000, 1000)\n";
    const IntegralSolveResult last = march(late, IntegratorOptions::RK45, 0.1, 1e-9);
    CHECK_FALSE(last.success);
    CHECK(last.rejectedSteps < 10);
    CHECK_THAT(last.errorMessage, ContainsSubstring("Step size dropped below minimum (0.1) at t=0.9:"));
}

TEST_CASE("Integral march: an error gives the time as the table does, in seconds over a year too", "[integral]") {
    const auto message = [](const std::string& model, IntegratorOptions::Method method) {
        auto m = buildModel(model);
        IntegralSolver solver(m->program, *m->ir, m->analysis, SolverOptions{});
        IntegratorOptions opt;
        opt.method = method;
        const IntegralSolveResult r = solver.solve(opt);
        CHECK_FALSE(r.success);
        return r.errorMessage;
    };
    CHECK_THAT(message("y = 1 + integral(rate, t, 0, 31536000, 123456)\nrate = 1E-7*sqrt(12345678 - t)\n", IntegratorOptions::EulerExplicit),
               ContainsSubstring("at t=12469056:"));
    // dydt jumps from 1 to -1 at y = 0.5: the implicit step has no solution
    CHECK_THAT(message("y = 0 + integral(dydt, t, 12345678, 12345688, 1)\ndydt = IF(y, 0.5, 1, 1, -1)\n", IntegratorOptions::EulerImplicit),
               ContainsSubstring("from t = 12345678 to 12345679 "));
}

TEST_CASE("Integral march: a step below the resolution of the integration variable is an error", "[integral]") {
    // The doubles around 1E12 are 1.2E-4 apart: t + 1E-5 is t
    auto m = buildModel("y = 1 + integral(dydt, t, 1E12, 1E12 + 1, 1E-5)\ndydt = -y\n");
    IntegralSolver solver(m->program, *m->ir, m->analysis, SolverOptions{});
    const IntegralSolveResult r = solver.solve(IntegratorOptions{});
    CHECK_FALSE(r.success);
    CHECK(r.totalSteps == 0);
    CHECK_THAT(r.errorMessage, ContainsSubstring("below the resolution of t"));
}

TEST_CASE("Integral march with RK45 and BDF: a trial point without a solution shortens the step",
          "[integral][bdf]") {
    IntegratorOptions opt;
    SECTION("no solution at a trial point: the next one starts from the last solution, not from the failed iterate") {
        // y = 1 - (1 - t)^2 and w = 1 - t. The first step of RK45 tries y > 1, where w^2 = 1 - y has no root; from
        // the iterate that is left there, the root found next was w < 0
        auto m = buildModel("y = 0 + integral(dydt, t, 0, 0.99, 0.9)\ndydt = 2*w\nw^2 = 1 - y\n");
        IntegralSolver solver(m->program, *m->ir, m->analysis, SolverOptions{});
        opt.method = IntegratorOptions::RK45;
        const IntegralSolveResult r = solver.solve(opt);
        INFO(r.errorMessage);
        REQUIRE(r.success);
        CHECK(r.rejectedSteps > 0);
        CHECK_THAT(r.algebraicResult.variables.at("w"), WithinAbs(0.01, 1e-4));
    }
    const auto march = [&](const std::string& model) {
        auto m = buildModel(model);
        IntegralSolver solver(m->program, *m->ir, m->analysis, SolverOptions{});
        return solver.solve(opt);
    };
    SECTION("a CALL ERROR that guards against values the trajectory never takes, only the trial points") {
        for (auto method : {IntegratorOptions::RK45, IntegratorOptions::BDF}) {
            opt.method = method;
            const IntegralSolveResult r = march(
                "FUNCTION flow(c)\n  IF (c < 0) THEN CALL ERROR('negative concentration')\n  flow := c\nEND\n"
                "c = 1 + integral(rate, t, 0, 1)\nrate = -50*flow(c)\n");
            INFO(methodToString(method) << ": " << r.errorMessage);
            REQUIRE(r.success);
            CHECK(r.rejectedSteps > 0);
            CHECK_THAT(r.algebraicResult.variables.at("c"), WithinAbs(0.0, 1e-8));
        }
    }
    SECTION("a CALL ERROR that the trajectory meets, at y = 1.5, ends the march there") {
        for (auto method : {IntegratorOptions::RK45, IntegratorOptions::BDF}) {
            opt.method = method;
            const IntegralSolveResult r = march(
                "FUNCTION f(y)\n  IF (y > 1.5) THEN CALL ERROR('y is too large')\n  f := 1\nEND\n"
                "y = 1 + integral(dydt, t, 0, 1)\ndydt = f(y)\n");
            INFO(methodToString(method));
            CHECK_FALSE(r.success);
            CHECK(r.rejectedSteps < 100);
            CHECK_THAT(r.errorMessage, ContainsSubstring("at t=0.5:"));
            CHECK_THAT(r.errorMessage, ContainsSubstring("CALL ERROR: y is too large"));
            CHECK_THAT(r.errorMessage, !ContainsSubstring("RK4 steps across"));   // the advice for a switch
        }
    }
    SECTION("a function that does not exist ends the march at once: no other point has a value") {
        for (auto method : {IntegratorOptions::RK45, IntegratorOptions::BDF}) {
            opt.method = method;
            const IntegralSolveResult r = march(
                "FUNCTION f(y)\n  f := 1\n  IF (y > 1.5) THEN f := nosuch(y)\nEND\n"
                "y = 1 + integral(dydt, t, 0, 1)\ndydt = f(y)\n");
            INFO(methodToString(method));
            CHECK_FALSE(r.success);
            CHECK(r.rejectedSteps == 0);
            CHECK_THAT(r.errorMessage, ContainsSubstring("nosuch"));
        }
    }
}
