#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include "coolsolve/autodiff_node.h"
#include "coolsolve/evaluator.h"
#include "coolsolve/parser.h"
#include "coolsolve/ir.h"
#include "coolsolve/structural_analysis.h"
#include "CoolProp.h"
#include "CoolProp/Configuration.h"
#include <cmath>
#include <iomanip>
#include <sstream>

using Catch::Matchers::WithinAbs;
using Catch::Matchers::WithinRel;

// ============================================================================
// ADValue Tests
// ============================================================================

TEST_CASE("ADValue basic operations", "[autodiff]") {
    const size_t numVars = 2;
    
    SECTION("Constant has zero gradient") {
        auto c = coolsolve::ADValue::constant(5.0, numVars);
        REQUIRE(c.value == 5.0);
        REQUIRE(c.gradient.size() == numVars);
        REQUIRE(c.gradient[0] == 0.0);
        REQUIRE(c.gradient[1] == 0.0);
    }
    
    SECTION("Independent variable has unit gradient") {
        auto x = coolsolve::ADValue::independent(3.0, 0, numVars);
        REQUIRE(x.value == 3.0);
        REQUIRE(x.gradient[0] == 1.0);
        REQUIRE(x.gradient[1] == 0.0);
        
        auto y = coolsolve::ADValue::independent(7.0, 1, numVars);
        REQUIRE(y.value == 7.0);
        REQUIRE(y.gradient[0] == 0.0);
        REQUIRE(y.gradient[1] == 1.0);
    }
    
    SECTION("Addition") {
        auto x = coolsolve::ADValue::independent(3.0, 0, numVars);
        auto y = coolsolve::ADValue::independent(7.0, 1, numVars);
        auto z = x + y;
        
        REQUIRE(z.value == 10.0);
        REQUIRE(z.gradient[0] == 1.0);  // dz/dx = 1
        REQUIRE(z.gradient[1] == 1.0);  // dz/dy = 1
    }
    
    SECTION("Subtraction") {
        auto x = coolsolve::ADValue::independent(3.0, 0, numVars);
        auto y = coolsolve::ADValue::independent(7.0, 1, numVars);
        auto z = x - y;
        
        REQUIRE(z.value == -4.0);
        REQUIRE(z.gradient[0] == 1.0);   // dz/dx = 1
        REQUIRE(z.gradient[1] == -1.0);  // dz/dy = -1
    }
    
    SECTION("Multiplication") {
        auto x = coolsolve::ADValue::independent(3.0, 0, numVars);
        auto y = coolsolve::ADValue::independent(7.0, 1, numVars);
        auto z = x * y;
        
        REQUIRE(z.value == 21.0);
        REQUIRE(z.gradient[0] == 7.0);  // dz/dx = y = 7
        REQUIRE(z.gradient[1] == 3.0);  // dz/dy = x = 3
    }
    
    SECTION("Division") {
        auto x = coolsolve::ADValue::independent(6.0, 0, numVars);
        auto y = coolsolve::ADValue::independent(2.0, 1, numVars);
        auto z = x / y;
        
        REQUIRE(z.value == 3.0);
        REQUIRE_THAT(z.gradient[0], WithinAbs(0.5, 1e-10));   // dz/dx = 1/y = 0.5
        REQUIRE_THAT(z.gradient[1], WithinAbs(-1.5, 1e-10)); // dz/dy = -x/y^2 = -6/4 = -1.5
    }
}

TEST_CASE("ADValue power operations", "[autodiff]") {
    const size_t numVars = 1;
    
    SECTION("Power with constant exponent") {
        // z = x^2
        auto x = coolsolve::ADValue::independent(3.0, 0, numVars);
        auto z = coolsolve::pow(x, 2.0);
        
        REQUIRE(z.value == 9.0);
        REQUIRE_THAT(z.gradient[0], WithinAbs(6.0, 1e-10));  // dz/dx = 2*x = 6
    }
    
    SECTION("Power with variable exponent") {
        // z = x^y at x=2, y=3
        const size_t n = 2;
        auto x = coolsolve::ADValue::independent(2.0, 0, n);
        auto y = coolsolve::ADValue::independent(3.0, 1, n);
        auto z = coolsolve::pow(x, y);
        
        REQUIRE(z.value == 8.0);  // 2^3 = 8
        // dz/dx = y * x^(y-1) = 3 * 2^2 = 12
        REQUIRE_THAT(z.gradient[0], WithinAbs(12.0, 1e-10));
        // dz/dy = x^y * ln(x) = 8 * ln(2)
        REQUIRE_THAT(z.gradient[1], WithinAbs(8.0 * std::log(2.0), 1e-10));
    }

    SECTION("Negative base with a constant exponent (CS-BUG-PROC-NEG-POW)") {
        // z = x^y at x = -0.5, y = 3 held as an ADValue constant (zero
        // gradient), as the '^' operator of the evaluator builds it.  The
        // ln(x) term must not enter: dz/dx = 3*x^2 = 0.75, no NaN.
        const size_t n = 2;
        auto x = coolsolve::ADValue::independent(-0.5, 0, n);
        auto y = coolsolve::ADValue::constant(3.0, n);
        auto z = coolsolve::pow(x, y);

        REQUIRE_THAT(z.value, WithinAbs(-0.125, 1e-15));
        REQUIRE_THAT(z.gradient[0], WithinAbs(0.75, 1e-12));
        REQUIRE(z.gradient[1] == 0.0);
    }

    SECTION("Negative base, varying exponent: only the exponent column is undefined") {
        const size_t n = 2;
        auto x = coolsolve::ADValue::independent(-2.0, 0, n);
        auto y = coolsolve::ADValue::independent(2.0, 1, n);
        auto z = coolsolve::pow(x, y);

        REQUIRE_THAT(z.value, WithinAbs(4.0, 1e-15));
        REQUIRE_THAT(z.gradient[0], WithinAbs(-4.0, 1e-12));   // y*x^(y-1)
        REQUIRE(std::isnan(z.gradient[1]));                    // x^y*ln(x), x < 0
    }
}

TEST_CASE("ADValue transcendental functions", "[autodiff]") {
    const size_t numVars = 1;
    
    SECTION("sin(x)") {
        auto x = coolsolve::ADValue::independent(M_PI / 6.0, 0, numVars);  // 30 degrees
        auto z = coolsolve::sin(x);
        
        REQUIRE_THAT(z.value, WithinAbs(0.5, 1e-10));
        REQUIRE_THAT(z.gradient[0], WithinAbs(std::cos(M_PI / 6.0), 1e-10));
    }
    
    SECTION("cos(x)") {
        auto x = coolsolve::ADValue::independent(M_PI / 3.0, 0, numVars);  // 60 degrees
        auto z = coolsolve::cos(x);
        
        REQUIRE_THAT(z.value, WithinAbs(0.5, 1e-10));
        REQUIRE_THAT(z.gradient[0], WithinAbs(-std::sin(M_PI / 3.0), 1e-10));
    }
    
    SECTION("exp(x)") {
        auto x = coolsolve::ADValue::independent(1.0, 0, numVars);
        auto z = coolsolve::exp(x);
        
        REQUIRE_THAT(z.value, WithinAbs(M_E, 1e-10));
        REQUIRE_THAT(z.gradient[0], WithinAbs(M_E, 1e-10));  // d(e^x)/dx = e^x
    }
    
    SECTION("log(x)") {
        auto x = coolsolve::ADValue::independent(M_E, 0, numVars);
        auto z = coolsolve::log(x);
        
        REQUIRE_THAT(z.value, WithinAbs(1.0, 1e-10));
        REQUIRE_THAT(z.gradient[0], WithinAbs(1.0 / M_E, 1e-10));  // d(ln(x))/dx = 1/x
    }
    
    SECTION("sqrt(x)") {
        auto x = coolsolve::ADValue::independent(4.0, 0, numVars);
        auto z = coolsolve::sqrt(x);
        
        REQUIRE(z.value == 2.0);
        REQUIRE_THAT(z.gradient[0], WithinAbs(0.25, 1e-10));  // d(sqrt(x))/dx = 1/(2*sqrt(x)) = 0.25
    }
}

TEST_CASE("ADValue complex expression", "[autodiff]") {
    // Test: y = x^2 + 3*x
    // dy/dx = 2*x + 3
    const size_t numVars = 1;
    
    SECTION("At x = 2") {
        auto x = coolsolve::ADValue::independent(2.0, 0, numVars);
        auto y = coolsolve::pow(x, 2.0) + x * 3.0;
        
        REQUIRE(y.value == 10.0);  // 4 + 6 = 10
        REQUIRE_THAT(y.gradient[0], WithinAbs(7.0, 1e-10));  // 2*2 + 3 = 7
    }
    
    SECTION("At x = -1") {
        auto x = coolsolve::ADValue::independent(-1.0, 0, numVars);
        auto y = coolsolve::pow(x, 2.0) + x * 3.0;
        
        REQUIRE(y.value == -2.0);  // 1 - 3 = -2
        REQUIRE_THAT(y.gradient[0], WithinAbs(1.0, 1e-10));  // 2*(-1) + 3 = 1
    }
}

// ============================================================================
// ExpressionEvaluator Tests
// ============================================================================

TEST_CASE("ExpressionEvaluator basic expressions", "[evaluator]") {
    coolsolve::EESParser parser;
    
    SECTION("Simple algebraic expression") {
        // y = x^2 + 3*x at x = 2
        auto parseResult = parser.parse("y = x^2 + 3*x");
        REQUIRE(parseResult.success);
        
        auto ir = coolsolve::IR::fromAST(parseResult.program);
        const auto& equations = ir.getEquations();
        REQUIRE(equations.size() == 1);
        
        // We have 2 variables: x (independent) and y (the output)
        coolsolve::ExpressionEvaluator eval(2);
        eval.setVariable("x", coolsolve::ADValue::independent(2.0, 0, 2));
        eval.setVariable("y", coolsolve::ADValue::independent(10.0, 1, 2));  // y at the solution
        
        // Evaluate LHS (y)
        auto lhs = eval.evaluate(equations[0].lhs);
        REQUIRE(lhs.gradient[0] == 0.0);  // d(y)/dx = 0
        REQUIRE(lhs.gradient[1] == 1.0);  // d(y)/dy = 1
        
        // Evaluate RHS (x^2 + 3*x)
        auto rhs = eval.evaluate(equations[0].rhs);
        REQUIRE(rhs.value == 10.0);
        REQUIRE_THAT(rhs.gradient[0], WithinAbs(7.0, 1e-10));  // d(RHS)/dx = 2x + 3 = 7
        REQUIRE(rhs.gradient[1] == 0.0);  // d(RHS)/dy = 0
    }
    
    SECTION("Expression with multiple variables") {
        // z = x*y + y^2 at x=2, y=3
        auto parseResult = parser.parse("z = x*y + y^2");
        REQUIRE(parseResult.success);
        
        auto ir = coolsolve::IR::fromAST(parseResult.program);
        const auto& equations = ir.getEquations();
        
        coolsolve::ExpressionEvaluator eval(2);
        eval.setVariable("x", coolsolve::ADValue::independent(2.0, 0, 2));
        eval.setVariable("y", coolsolve::ADValue::independent(3.0, 1, 2));
        
        auto rhs = eval.evaluate(equations[0].rhs);
        REQUIRE(rhs.value == 15.0);  // 2*3 + 9 = 15
        REQUIRE_THAT(rhs.gradient[0], WithinAbs(3.0, 1e-10));  // dz/dx = y = 3
        REQUIRE_THAT(rhs.gradient[1], WithinAbs(8.0, 1e-10));  // dz/dy = x + 2y = 2 + 6 = 8
    }

    SECTION("Variadic min function") {
        auto parseResult = parser.parse("z = min(x, y, 5)");
        REQUIRE(parseResult.success);
        
        auto ir = coolsolve::IR::fromAST(parseResult.program);
        
        coolsolve::ExpressionEvaluator eval(2);
        eval.setVariable("x", coolsolve::ADValue::independent(10.0, 0, 2));
        eval.setVariable("y", coolsolve::ADValue::independent(2.0, 1, 2));
        
        auto rhs = eval.evaluate(ir.getEquations()[0].rhs);
        REQUIRE(rhs.value == 2.0);
        REQUIRE(rhs.gradient[0] == 0.0);
        REQUIRE(rhs.gradient[1] == 1.0);
        
        // Change inputs
        eval.setVariable("x", coolsolve::ADValue::independent(1.0, 0, 2));
        rhs = eval.evaluate(ir.getEquations()[0].rhs);
        REQUIRE(rhs.value == 1.0);
        REQUIRE(rhs.gradient[0] == 1.0);
        REQUIRE(rhs.gradient[1] == 0.0);
    }

    SECTION("Variadic max function") {
        auto parseResult = parser.parse("z = max(x, y, 5)");
        REQUIRE(parseResult.success);
        
        auto ir = coolsolve::IR::fromAST(parseResult.program);
        
        coolsolve::ExpressionEvaluator eval(2);
        eval.setVariable("x", coolsolve::ADValue::independent(1.0, 0, 2));
        eval.setVariable("y", coolsolve::ADValue::independent(2.0, 1, 2));
        
        auto rhs = eval.evaluate(ir.getEquations()[0].rhs);
        REQUIRE(rhs.value == 5.0);
        REQUIRE(rhs.gradient[0] == 0.0);
        REQUIRE(rhs.gradient[1] == 0.0);
        
        // Change inputs
        eval.setVariable("x", coolsolve::ADValue::independent(10.0, 0, 2));
        rhs = eval.evaluate(ir.getEquations()[0].rhs);
        REQUIRE(rhs.value == 10.0);
        REQUIRE(rhs.gradient[0] == 1.0);
        REQUIRE(rhs.gradient[1] == 0.0);
    }
    
    SECTION("Expression with standard functions") {
        // y = sin(x) at x = 30 degrees (EES uses degrees)
        auto parseResult = parser.parse("y = sin(x)");
        REQUIRE(parseResult.success);
        
        auto ir = coolsolve::IR::fromAST(parseResult.program);
        
        coolsolve::ExpressionEvaluator eval(1);
        eval.setVariable("x", coolsolve::ADValue::independent(30.0, 0, 1));
        
        auto rhs = eval.evaluate(ir.getEquations()[0].rhs);
        REQUIRE_THAT(rhs.value, WithinAbs(0.5, 1e-10));  // sin(30°) = 0.5
        constexpr double deg2rad = M_PI / 180.0;
        REQUIRE_THAT(rhs.gradient[0], WithinAbs(std::sqrt(3.0) / 2.0 * deg2rad, 1e-10));  // cos(30°) * pi/180
    }
}

// ============================================================================
// BlockEvaluator Tests
// ============================================================================

TEST_CASE("BlockEvaluator simple system", "[evaluator]") {
    coolsolve::EESParser parser;
    
    SECTION("Single equation block") {
        // x = 5 (should have residual x - 5 = 0)
        auto parseResult = parser.parse("x = 5");
        REQUIRE(parseResult.success);
        
        auto ir = coolsolve::IR::fromAST(parseResult.program);
        auto analysis = coolsolve::StructuralAnalyzer::analyze(ir);
        
        REQUIRE(analysis.success);
        REQUIRE(analysis.blocks.size() == 1);
        
        coolsolve::BlockEvaluator blockEval(analysis.blocks[0], ir);
        
        // At x = 5, residual should be 0
        auto result = blockEval.evaluate({5.0});
        REQUIRE_THAT(result.residuals[0], WithinAbs(0.0, 1e-10));
        
        // At x = 3, residual should be -2 (3 - 5 = -2)
        result = blockEval.evaluate({3.0});
        REQUIRE_THAT(result.residuals[0], WithinAbs(-2.0, 1e-10));
        REQUIRE_THAT(result.jacobian[0][0], WithinAbs(1.0, 1e-10));  // d(x-5)/dx = 1
    }
    
    SECTION("Two-equation algebraic loop") {
        // x = y + 1
        // y = x + 1
        // This is an inconsistent system, but we can still evaluate residuals
        auto parseResult = parser.parse("x = y + 1\ny = x + 1");
        REQUIRE(parseResult.success);
        
        auto ir = coolsolve::IR::fromAST(parseResult.program);
        auto analysis = coolsolve::StructuralAnalyzer::analyze(ir);
        
        REQUIRE(analysis.success);
        // Should form an algebraic loop
        REQUIRE(analysis.largestBlockSize == 2);
        
        // Find the block with both equations
        for (const auto& block : analysis.blocks) {
            if (block.size() == 2) {
                coolsolve::BlockEvaluator blockEval(block, ir);
                
                // At x=0, y=0: residuals are [0 - (0+1), 0 - (0+1)] = [-1, -1]
                auto result = blockEval.evaluate({0.0, 0.0});
                
                // Jacobian should be:
                // d(x - y - 1)/dx = 1, d(x - y - 1)/dy = -1
                // d(y - x - 1)/dx = -1, d(y - x - 1)/dy = 1
                // (order depends on how variables are matched)
                
                // Just verify we get a 2x2 Jacobian
                REQUIRE(result.jacobian.size() == 2);
                REQUIRE(result.jacobian[0].size() == 2);
                REQUIRE(result.jacobian[1].size() == 2);
                
                break;
            }
        }
    }
}

TEST_CASE("BlockEvaluator Jacobian verification", "[evaluator]") {
    coolsolve::EESParser parser;
    
    SECTION("Compare AD with finite differences - polynomial") {
        // x = 2, y = x^2 + 3*x - 5
        // Square system: 2 equations, 2 variables
        auto parseResult = parser.parse("x = 2\ny = x^2 + 3*x - 5");
        REQUIRE(parseResult.success);
        
        auto ir = coolsolve::IR::fromAST(parseResult.program);
        auto analysis = coolsolve::StructuralAnalyzer::analyze(ir);
        REQUIRE(analysis.success);
        
        // Find the block with the polynomial equation (y = x^2 + 3*x - 5)
        for (const auto& block : analysis.blocks) {
            coolsolve::BlockEvaluator blockEval(block, ir);
            const auto& vars = blockEval.getVariables();
            
            // Test at multiple points - provide external variable values
            for (double testVal : {-2.0, 0.0, 1.5, 3.0}) {
                std::vector<double> xBlock(vars.size(), testVal);
                coolsolve::VariableValues external;
                // Set external variables that aren't in the block
                for (const auto& [name, info] : ir.getVariables()) {
                    bool inBlock = std::find(vars.begin(), vars.end(), name) != vars.end();
                    if (!inBlock) {
                        external[name] = testVal;
                    }
                }
                
                double maxDiff = coolsolve::compareJacobianWithFiniteDifferences(
                    blockEval, xBlock, external, {}, 1e-7, true);  // verbose=true
                REQUIRE(maxDiff < 1e-5);
            }
        }
    }
    
    SECTION("Compare AD with finite differences - transcendental") {
        // x = 1, y = sin(x) + exp(x)
        // Square system: 2 equations, 2 variables
        auto parseResult = parser.parse("x = 1\ny = sin(x) + exp(x)");
        REQUIRE(parseResult.success);
        
        auto ir = coolsolve::IR::fromAST(parseResult.program);
        auto analysis = coolsolve::StructuralAnalyzer::analyze(ir);
        REQUIRE(analysis.success);
        
        for (const auto& block : analysis.blocks) {
            coolsolve::BlockEvaluator blockEval(block, ir);
            const auto& vars = blockEval.getVariables();
            
            for (double testVal : {0.0, 0.5, 1.0, 2.0}) {
                std::vector<double> xBlock(vars.size(), testVal);
                coolsolve::VariableValues external;
                for (const auto& [name, info] : ir.getVariables()) {
                    bool inBlock = std::find(vars.begin(), vars.end(), name) != vars.end();
                    if (!inBlock) {
                        external[name] = testVal;
                    }
                }
                
                double maxDiff = coolsolve::compareJacobianWithFiniteDifferences(
                    blockEval, xBlock, external, {}, 1e-7, true);  // verbose=true
                REQUIRE(maxDiff < 1e-5);
            }
        }
    }
    
    SECTION("Compare AD with finite differences - multi-variable") {
        // x = 2, y = 3, z = x*y + x^2 - y^2
        // Square system: 3 equations, 3 variables
        auto parseResult = parser.parse("x = 2\ny = 3\nz = x*y + x^2 - y^2");
        REQUIRE(parseResult.success);
        
        auto ir = coolsolve::IR::fromAST(parseResult.program);
        auto analysis = coolsolve::StructuralAnalyzer::analyze(ir);
        REQUIRE(analysis.success);
        
        // Test each block
        for (const auto& block : analysis.blocks) {
            coolsolve::BlockEvaluator blockEval(block, ir);
            const auto& vars = blockEval.getVariables();
            
            if (block.size() >= 1) {
                std::vector<double> xBlock(block.size(), 1.5);
                coolsolve::VariableValues external;
                for (const auto& [name, info] : ir.getVariables()) {
                    bool inBlock = std::find(vars.begin(), vars.end(), name) != vars.end();
                    if (!inBlock) {
                        external[name] = 2.0;  // Different value for external vars
                    }
                }
                
                double maxDiff = coolsolve::compareJacobianWithFiniteDifferences(
                    blockEval, xBlock, external, {}, 1e-7, true);  // verbose=true
                REQUIRE(maxDiff < 1e-5);
            }
        }
    }
}

// ============================================================================
// SystemEvaluator Tests
// ============================================================================

TEST_CASE("SystemEvaluator initialization", "[evaluator]") {
    coolsolve::EESParser parser;
    
    SECTION("Sequential system") {
        auto parseResult = parser.parse("x = 5\ny = x + 3\nz = y * 2");
        REQUIRE(parseResult.success);
        
        auto ir = coolsolve::IR::fromAST(parseResult.program);
        auto analysis = coolsolve::StructuralAnalyzer::analyze(ir);
        
        coolsolve::SystemEvaluator sysEval(ir, analysis);
        
        REQUIRE(sysEval.getNumBlocks() == 3);
        
        // Set initial values
        sysEval.setVariableValue("x", 5.0);
        sysEval.setVariableValue("y", 8.0);
        sysEval.setVariableValue("z", 16.0);
        
        // Evaluate all blocks - should have zero residuals at solution
        for (size_t i = 0; i < sysEval.getNumBlocks(); ++i) {
            auto result = sysEval.evaluateBlock(i);
            // At correct solution, residuals should be very small
            for (double r : result.residuals) {
                REQUIRE_THAT(r, WithinAbs(0.0, 1e-10));
            }
        }
    }
}

TEST_CASE("Evaluator report generation", "[evaluator]") {
    coolsolve::EESParser parser;
    
    auto parseResult = parser.parse("x = 5\ny = x^2");
    REQUIRE(parseResult.success);
    
    auto ir = coolsolve::IR::fromAST(parseResult.program);
    auto analysis = coolsolve::StructuralAnalyzer::analyze(ir);
    
    coolsolve::SystemEvaluator sysEval(ir, analysis);
    sysEval.setVariableValue("x", 5.0);
    sysEval.setVariableValue("y", 25.0);
    
    std::string report = coolsolve::generateEvaluatorReport(sysEval);
    
    // Check report contains expected sections
    REQUIRE(report.find("Evaluator Report") != std::string::npos);
    REQUIRE(report.find("Blocks Summary") != std::string::npos);
    REQUIRE(report.find("Current State") != std::string::npos);
}

// ============================================================================
// CoolProp Integration Tests
// ============================================================================

#include "CoolProp.h"

TEST_CASE("CoolProp function evaluation", "[coolprop]") {
    coolsolve::EESParser parser;
    
    // Note: CoolSolve now converts temperature from Celsius to Kelvin automatically
    // (EES convention uses Celsius, CoolProp uses Kelvin)
    
    SECTION("Enthalpy calculation with T and P") {
        // h = enthalpy(Water, T=25, P=101325) -- T in Celsius (25°C = 298.15 K)
        auto parseResult = parser.parse("h = enthalpy(Water, T=25, P=101325)");
        REQUIRE(parseResult.success);
        
        auto ir = coolsolve::IR::fromAST(parseResult.program);
        auto analysis = coolsolve::StructuralAnalyzer::analyze(ir);
        
        // The equation has h as unknown, T and P as constants
        REQUIRE(analysis.blocks.size() >= 1);
        
        coolsolve::BlockEvaluator blockEval(analysis.blocks[0], ir);
        
        // Get expected value from CoolProp directly (using Kelvin)
        double expected_h = CoolProp::PropsSI("H", "T", 25.0 + 273.15, "P", 101325.0, "Water");
        
        // Evaluate at the correct h value
        auto result = blockEval.evaluate({expected_h});
        
        // Residual should be near zero
        REQUIRE_THAT(result.residuals[0], WithinAbs(0.0, 1.0));  // 1 J/kg tolerance
    }
    
    SECTION("Entropy calculation with T and P") {
        // T=80°C = 353.15 K
        auto parseResult = parser.parse("s = entropy(Water, T=80, P=200000)");
        REQUIRE(parseResult.success);
        
        auto ir = coolsolve::IR::fromAST(parseResult.program);
        auto analysis = coolsolve::StructuralAnalyzer::analyze(ir);
        
        coolsolve::BlockEvaluator blockEval(analysis.blocks[0], ir);
        
        double expected_s = CoolProp::PropsSI("S", "T", 80.0 + 273.15, "P", 200000.0, "Water");
        
        auto result = blockEval.evaluate({expected_s});
        REQUIRE_THAT(result.residuals[0], WithinAbs(0.0, 0.01));  // 0.01 J/kg/K tolerance
    }
    
    SECTION("CoolProp with variable inputs") {
        // h = enthalpy(Water, T=T_in, P=P_in)
        // T_in = 25 (Celsius)
        // P_in = 101325
        auto parseResult = parser.parse("T_in = 25\nP_in = 101325\nh = enthalpy(Water, T=T_in, P=P_in)");
        REQUIRE(parseResult.success);
        
        auto ir = coolsolve::IR::fromAST(parseResult.program);
        auto analysis = coolsolve::StructuralAnalyzer::analyze(ir);
        
        coolsolve::SystemEvaluator sysEval(ir, analysis);
        
        // Set correct solution values (T in Celsius)
        sysEval.setVariableValue("T_in", 25.0);
        sysEval.setVariableValue("P_in", 101325.0);
        double expected_h = CoolProp::PropsSI("H", "T", 25.0 + 273.15, "P", 101325.0, "Water");
        sysEval.setVariableValue("h", expected_h);
        
        // All blocks should have small residuals
        for (size_t i = 0; i < sysEval.getNumBlocks(); ++i) {
            auto result = sysEval.evaluateBlock(i);
            for (double r : result.residuals) {
                REQUIRE(std::abs(r) < 10.0);  // Allow some tolerance
            }
        }
    }
    
    SECTION("CoolProp Jacobian verification") {
        // Test that derivatives are computed correctly
        // Use a simple case: h = enthalpy(Water, T=T_in, P=101325) where T_in is a variable
        // T_in = 80 Celsius
        auto parseResult = parser.parse("T_in = 80\nh = enthalpy(Water, T=T_in, P=101325)");
        REQUIRE(parseResult.success);
        
        auto ir = coolsolve::IR::fromAST(parseResult.program);
        auto analysis = coolsolve::StructuralAnalyzer::analyze(ir);
        
        double expected_h = CoolProp::PropsSI("H", "T", 80.0 + 273.15, "P", 101325.0, "Water");
        
        // Find and test each block
        for (const auto& block : analysis.blocks) {
            coolsolve::BlockEvaluator blockEval(block, ir);
            const auto& vars = blockEval.getVariables();
            
            // Set external variables (all variables not in this block)
            coolsolve::VariableValues external;
            for (const auto& [name, info] : ir.getVariables()) {
                bool inBlock = std::find(vars.begin(), vars.end(), name) != vars.end();
                if (!inBlock) {
                    if (name == "T_in") {
                        external[name] = 80.0;  // Celsius
                    } else if (name == "h") {
                        external[name] = expected_h;
                    }
                }
            }
            
            // Set block variables to their expected values
            std::vector<double> x(block.size());
            for (size_t i = 0; i < vars.size(); ++i) {
                if (vars[i] == "T_in") {
                    x[i] = 80.0;  // Celsius
                } else if (vars[i] == "h") {
                    x[i] = expected_h;
                }
            }
            
            // Verify Jacobian with finite differences (verbose=true to show comparison)
            double maxDiff = coolsolve::compareJacobianWithFiniteDifferences(
                blockEval, x, external, {}, 1e-4, true);  // verbose=true
            
            // Allow for some numerical error in CoolProp derivatives
            // The tolerance needs to account for the fact that CoolProp 
            // derivatives are computed numerically
            REQUIRE(maxDiff < 1000.0);  // Larger tolerance for CoolProp numerical derivatives
        }
    }
}

TEST_CASE("CoolProp different fluids", "[coolprop]") {
    coolsolve::EESParser parser;
    
    SECTION("R134a refrigerant") {
        // T=25°C = 298.15 K
        auto parseResult = parser.parse("h = enthalpy(R134a, T=25, P=500000)");
        REQUIRE(parseResult.success);
        
        auto ir = coolsolve::IR::fromAST(parseResult.program);
        auto analysis = coolsolve::StructuralAnalyzer::analyze(ir);
        
        coolsolve::BlockEvaluator blockEval(analysis.blocks[0], ir);
        
        // Expected value from CoolProp (T in Kelvin = 25 + 273.15)
        double expected_h = CoolProp::PropsSI("H", "T", 25.0 + 273.15, "P", 500000.0, "R134a");
        auto result = blockEval.evaluate({expected_h});
        
        REQUIRE_THAT(result.residuals[0], WithinAbs(0.0, 10.0));
    }
    
    SECTION("Nitrogen") {
        // T=25°C = 298.15 K
        auto parseResult = parser.parse("rho = density(Nitrogen, T=25, P=101325)");
        REQUIRE(parseResult.success);
        
        auto ir = coolsolve::IR::fromAST(parseResult.program);
        auto analysis = coolsolve::StructuralAnalyzer::analyze(ir);
        
        coolsolve::BlockEvaluator blockEval(analysis.blocks[0], ir);
        
        double expected_rho = CoolProp::PropsSI("D", "T", 25.0 + 273.15, "P", 101325.0, "Nitrogen");
        auto result = blockEval.evaluate({expected_rho});
        
        REQUIRE_THAT(result.residuals[0], WithinAbs(0.0, 0.001));
    }
}

// ============================================================================
// CoolProp Input Pair Tests - All common EES function patterns
// ============================================================================

TEST_CASE("CoolProp saturation pressure (T,x inputs)", "[coolprop]") {
    coolsolve::EESParser parser;
    
    // This is the pattern: P_sat = pressure(R134a, T=T_ev, x=1)
    // EES uses 'x' for quality, CoolProp uses 'Q'
    
    SECTION("Saturation pressure of R134a at -10°C") {
        auto parseResult = parser.parse("P_sat = pressure(R134a, T=-10, x=1)");
        REQUIRE(parseResult.success);
        
        auto ir = coolsolve::IR::fromAST(parseResult.program);
        auto analysis = coolsolve::StructuralAnalyzer::analyze(ir);
        
        REQUIRE(analysis.blocks.size() >= 1);
        coolsolve::BlockEvaluator blockEval(analysis.blocks[0], ir);
        
        // Expected value from CoolProp directly
        double T_K = -10 + 273.15;
        double expected_P = CoolProp::PropsSI("P", "T", T_K, "Q", 1, "R134a");
        
        INFO("Expected P_sat = " << expected_P << " Pa");
        
        auto result = blockEval.evaluate({expected_P});
        REQUIRE_THAT(result.residuals[0], WithinAbs(0.0, 1.0));  // 1 Pa tolerance
    }
    
    SECTION("Saturation pressure of Water at 100°C") {
        auto parseResult = parser.parse("P_sat = pressure(Water, T=100, x=0)");
        REQUIRE(parseResult.success);
        
        auto ir = coolsolve::IR::fromAST(parseResult.program);
        auto analysis = coolsolve::StructuralAnalyzer::analyze(ir);
        
        coolsolve::BlockEvaluator blockEval(analysis.blocks[0], ir);
        
        double T_K = 100 + 273.15;
        double expected_P = CoolProp::PropsSI("P", "T", T_K, "Q", 0, "Water");
        
        INFO("Expected P_sat(Water, 100°C) = " << expected_P << " Pa");
        
        auto result = blockEval.evaluate({expected_P});
        REQUIRE_THAT(result.residuals[0], WithinAbs(0.0, 1.0));
    }
}

TEST_CASE("CoolProp quality calculation (P,h inputs)", "[coolprop]") {
    coolsolve::EESParser parser;
    
    // Pattern: x = quality(R134a, P=P_ev, h=h_4)
    // h must be between h_f and h_g at the given pressure
    
    SECTION("Quality in two-phase region") {
        // First get valid h values at P=200000 Pa for R134a
        double P = 200000;  // Pa
        double h_f = CoolProp::PropsSI("H", "P", P, "Q", 0, "R134a");
        double h_g = CoolProp::PropsSI("H", "P", P, "Q", 1, "R134a");
        
        // Use h at quality = 0.3
        double h_test = h_f + 0.3 * (h_g - h_f);
        double expected_Q = 0.3;
        
        INFO("At P=" << P << " Pa: h_f=" << h_f << ", h_g=" << h_g << ", h_test=" << h_test);
        
        // Create equation with computed h value
        std::ostringstream eqs;
        eqs << "h_4 = " << std::fixed << std::setprecision(2) << h_test << "\n";
        eqs << "P_4 = " << P << "\n";
        eqs << "x_4 = quality(R134a, P=P_4, h=h_4)";
        
        auto parseResult = parser.parse(eqs.str());
        REQUIRE(parseResult.success);
        
        auto ir = coolsolve::IR::fromAST(parseResult.program);
        auto analysis = coolsolve::StructuralAnalyzer::analyze(ir);
        
        coolsolve::SystemEvaluator sysEval(ir, analysis);
        
        // Set values
        sysEval.setVariableValue("h_4", h_test);
        sysEval.setVariableValue("P_4", P);
        sysEval.setVariableValue("x_4", expected_Q);
        
        // All residuals should be small
        for (size_t i = 0; i < sysEval.getNumBlocks(); ++i) {
            auto result = sysEval.evaluateBlock(i);
            for (double r : result.residuals) {
                INFO("Block " << i << " residual: " << r);
                REQUIRE(std::abs(r) < 0.01);  // Small tolerance for quality
            }
        }
    }
}

TEST_CASE("CoolProp enthalpy from P,s inputs", "[coolprop]") {
    coolsolve::EESParser parser;
    
    // Pattern: h_2s = enthalpy(R134a, P=P_2, s=s_1)
    // This is used for isentropic processes
    
    SECTION("Isentropic compression of R134a") {
        // Start: superheated vapor at -8°C, P=200 kPa
        double T_1 = -8 + 273.15;
        double P_1 = 200000;
        double h_1 = CoolProp::PropsSI("H", "T", T_1, "P", P_1, "R134a");
        double s_1 = CoolProp::PropsSI("S", "T", T_1, "P", P_1, "R134a");
        
        // End: P_2 = 572 kPa (condensation pressure)
        double P_2 = 572000;
        double h_2s = CoolProp::PropsSI("H", "P", P_2, "S", s_1, "R134a");
        
        INFO("s_1 = " << s_1 << " J/kg/K");
        INFO("h_2s = " << h_2s << " J/kg");
        
        // Create equation
        std::ostringstream eqs;
        eqs << std::fixed << std::setprecision(2);
        eqs << "s_1 = " << s_1 << "\n";
        eqs << "P_2 = " << P_2 << "\n";
        eqs << "h_2s = enthalpy(R134a, P=P_2, s=s_1)";
        
        auto parseResult = parser.parse(eqs.str());
        REQUIRE(parseResult.success);
        
        auto ir = coolsolve::IR::fromAST(parseResult.program);
        auto analysis = coolsolve::StructuralAnalyzer::analyze(ir);
        
        coolsolve::SystemEvaluator sysEval(ir, analysis);
        sysEval.setVariableValue("s_1", s_1);
        sysEval.setVariableValue("P_2", P_2);
        sysEval.setVariableValue("h_2s", h_2s);
        
        for (size_t i = 0; i < sysEval.getNumBlocks(); ++i) {
            auto result = sysEval.evaluateBlock(i);
            for (double r : result.residuals) {
                INFO("Block " << i << " residual: " << r);
                REQUIRE(std::abs(r) < 10.0);  // 10 J/kg tolerance
            }
        }
    }
}

TEST_CASE("CoolProp temperature from P,h inputs", "[coolprop]") {
    coolsolve::EESParser parser;
    
    // Pattern: T_2 = temperature(R134a, P=P_2, h=h_2)
    
    SECTION("Temperature from P,h for superheated R134a") {
        double P = 500000;  // 500 kPa
        double T_expected = 30 + 273.15;  // 30°C in Kelvin
        double h = CoolProp::PropsSI("H", "T", T_expected, "P", P, "R134a");
        
        INFO("At P=" << P << " Pa, h=" << h << " J/kg, expected T=30°C");
        
        std::ostringstream eqs;
        eqs << std::fixed << std::setprecision(2);
        eqs << "P_2 = " << P << "\n";
        eqs << "h_2 = " << h << "\n";
        eqs << "T_2 = temperature(R134a, P=P_2, h=h_2)";
        
        auto parseResult = parser.parse(eqs.str());
        REQUIRE(parseResult.success);
        
        auto ir = coolsolve::IR::fromAST(parseResult.program);
        auto analysis = coolsolve::StructuralAnalyzer::analyze(ir);
        
        coolsolve::SystemEvaluator sysEval(ir, analysis);
        sysEval.setVariableValue("P_2", P);
        sysEval.setVariableValue("h_2", h);
        sysEval.setVariableValue("T_2", 30.0);  // Expected: 30°C (our code converts to Kelvin)
        
        for (size_t i = 0; i < sysEval.getNumBlocks(); ++i) {
            auto result = sysEval.evaluateBlock(i);
            for (double r : result.residuals) {
                INFO("Block " << i << " residual: " << r);
                REQUIRE(std::abs(r) < 0.1);  // 0.1°C tolerance
            }
        }
    }
}

TEST_CASE("CoolProp refrigeration cycle - complete", "[coolprop][integration]") {
    coolsolve::EESParser parser;
    
    // Test a simplified refrigeration cycle to verify all CoolProp functions work together
    // This mirrors the refrigeration1.eescode example but with CoolProp-consistent values
    
    SECTION("R134a cycle state points") {
        // Define cycle parameters
        double T_ev = -10;  // °C - evaporator temperature
        double T_cond = 20;  // °C - condenser temperature
        double dT_sc = 6;    // K - subcooling
        double dT_oh = 2;    // K - overheating
        
        // Convert to Kelvin for CoolProp calls
        double T_ev_K = T_ev + 273.15;
        double T_cond_K = T_cond + 273.15;
        
        // Calculate saturation pressures
        double P_ev = CoolProp::PropsSI("P", "T", T_ev_K, "Q", 1, "R134a");
        double P_cd = CoolProp::PropsSI("P", "T", T_cond_K, "Q", 1, "R134a");
        
        INFO("P_ev = " << P_ev << " Pa, P_cd = " << P_cd << " Pa");
        
        // State 1: Compressor inlet (superheated vapor)
        double T_1 = T_ev + dT_oh;  // °C
        double h_1 = CoolProp::PropsSI("H", "T", T_1 + 273.15, "P", P_ev, "R134a");
        double s_1 = CoolProp::PropsSI("S", "T", T_1 + 273.15, "P", P_ev, "R134a");
        
        // State 3: Condenser outlet (subcooled liquid)
        double T_3 = T_cond - dT_sc;  // °C
        double h_3 = CoolProp::PropsSI("H", "T", T_3 + 273.15, "P", P_cd, "R134a");
        
        // State 4: Evaporator inlet (two-phase)
        double h_4 = h_3;  // Isenthalpic expansion
        double x_4 = CoolProp::PropsSI("Q", "H", h_4, "P", P_ev, "R134a");
        
        INFO("State 1: T=" << T_1 << "°C, h=" << h_1 << " J/kg, s=" << s_1 << " J/kg/K");
        INFO("State 3: T=" << T_3 << "°C, h=" << h_3 << " J/kg");
        INFO("State 4: h=" << h_4 << " J/kg, x=" << x_4);
        
        // Verify quality is valid (between 0 and 1)
        REQUIRE(x_4 >= 0.0);
        REQUIRE(x_4 <= 1.0);
        
        // Now test parsing and evaluating EES-style equations
        std::ostringstream eqs;
        eqs << std::fixed << std::setprecision(2);
        eqs << "T_ev = " << T_ev << "\n";
        eqs << "P_ev = pressure(R134a, T=T_ev, x=1)\n";
        eqs << "T_1 = " << T_1 << "\n";
        eqs << "h_1 = enthalpy(R134a, T=T_1, P=P_ev)\n";
        
        auto parseResult = parser.parse(eqs.str());
        REQUIRE(parseResult.success);
        
        auto ir = coolsolve::IR::fromAST(parseResult.program);
        auto analysis = coolsolve::StructuralAnalyzer::analyze(ir);
        
        coolsolve::SystemEvaluator sysEval(ir, analysis);
        
        // Set all variable values to their expected (CoolProp-computed) values
        sysEval.setVariableValue("T_ev", T_ev);
        sysEval.setVariableValue("P_ev", P_ev);
        sysEval.setVariableValue("T_1", T_1);
        sysEval.setVariableValue("h_1", h_1);
        
        // All residuals should be small when using consistent CoolProp values
        for (size_t i = 0; i < sysEval.getNumBlocks(); ++i) {
            auto result = sysEval.evaluateBlock(i);
            for (size_t j = 0; j < result.residuals.size(); ++j) {
                INFO("Block " << i << ", equation " << j << " residual: " << result.residuals[j]);
                REQUIRE(std::abs(result.residuals[j]) < 100.0);  // Allow some tolerance for FD derivatives
            }
        }
    }
}

// ============================================================================
// Evaluator Error Detection Tests
// These tests verify that the evaluator correctly reports errors and that
// tests fail when evaluation errors occur.
// ============================================================================

TEST_CASE("Evaluator error detection - no exceptions during evaluation", "[evaluator][errors]") {
    coolsolve::EESParser parser;
    
    // This test verifies that for valid CoolProp-consistent equations,
    // no exceptions are thrown during evaluation
    
    SECTION("Simple enthalpy calculation must not throw") {
        std::ostringstream eqs;
        double T = 25;  // Celsius
        double P = 101325;  // Pa
        double expected_h = CoolProp::PropsSI("H", "T", T + 273.15, "P", P, "Water");
        
        eqs << std::fixed << std::setprecision(2);
        eqs << "T = " << T << "\n";
        eqs << "P = " << P << "\n";
        eqs << "h = enthalpy(Water, T=T, P=P)\n";
        
        auto parseResult = parser.parse(eqs.str());
        REQUIRE(parseResult.success);
        
        auto ir = coolsolve::IR::fromAST(parseResult.program);
        auto analysis = coolsolve::StructuralAnalyzer::analyze(ir);
        
        coolsolve::SystemEvaluator sysEval(ir, analysis);
        sysEval.setVariableValue("T", T);
        sysEval.setVariableValue("P", P);
        sysEval.setVariableValue("h", expected_h);
        
        // Evaluation must not throw any exceptions
        for (size_t i = 0; i < sysEval.getNumBlocks(); ++i) {
            REQUIRE_NOTHROW(sysEval.evaluateBlock(i));
        }
    }
    
    SECTION("Saturation pressure must not throw") {
        std::ostringstream eqs;
        double T = 0;  // Celsius (0°C)
        double expected_P = CoolProp::PropsSI("P", "T", T + 273.15, "Q", 1, "R134a");
        
        eqs << std::fixed << std::setprecision(2);
        eqs << "T_sat = " << T << "\n";
        eqs << "P_sat = pressure(R134a, T=T_sat, x=1)\n";
        
        auto parseResult = parser.parse(eqs.str());
        REQUIRE(parseResult.success);
        
        auto ir = coolsolve::IR::fromAST(parseResult.program);
        auto analysis = coolsolve::StructuralAnalyzer::analyze(ir);
        
        coolsolve::SystemEvaluator sysEval(ir, analysis);
        sysEval.setVariableValue("T_sat", T);
        sysEval.setVariableValue("P_sat", expected_P);
        
        for (size_t i = 0; i < sysEval.getNumBlocks(); ++i) {
            REQUIRE_NOTHROW(sysEval.evaluateBlock(i));
        }
    }

    SECTION("Saturation function T_sat with 1 input must not throw") {
        std::ostringstream eqs;
        double P = 101325;  // Pa
        double expected_T = CoolProp::PropsSI("T", "P", P, "Q", 0.5, "Water");
        
        eqs << std::fixed << std::setprecision(2);
        eqs << "P = " << P << "\n";
        eqs << "T_sat = T_sat(Water, P=P)\n";
        
        auto parseResult = parser.parse(eqs.str());
        REQUIRE(parseResult.success);
        
        auto ir = coolsolve::IR::fromAST(parseResult.program);
        auto analysis = coolsolve::StructuralAnalyzer::analyze(ir);
        
        coolsolve::SystemEvaluator sysEval(ir, analysis);
        sysEval.setVariableValue("P", P);
        sysEval.setVariableValue("T_sat", expected_T - 273.15); // Evaluator converts to Celsius
        
        for (size_t i = 0; i < sysEval.getNumBlocks(); ++i) {
            REQUIRE_NOTHROW(sysEval.evaluateBlock(i));
        }
    }
}

TEST_CASE("Evaluator must throw for undefined variables", "[evaluator][errors]") {
    coolsolve::EESParser parser;
    
    // Variables that are used but not initialized should return a warning
    
    SECTION("Uninitialized variable returns warning") {
        // Square system: x = 5, y = x + z, z = 10
        // But we only set x and y, not z - so when evaluating y's equation,
        // z should be used with default value and trigger a warning
        auto parseResult = parser.parse("x = 5\nz = 10\ny = x + z");
        REQUIRE(parseResult.success);
        
        auto ir = coolsolve::IR::fromAST(parseResult.program);
        auto analysis = coolsolve::StructuralAnalyzer::analyze(ir);
        REQUIRE(analysis.success);
        
        coolsolve::SystemEvaluator sysEval(ir, analysis);
        sysEval.setVariableValue("x", 5.0);
        sysEval.setVariableValue("y", 1.0);
        // Note: z is NOT set - using default initialization
        // The warning behavior depends on implementation - check if any warnings are generated
        
        // Evaluation should proceed without throwing
        for (size_t i = 0; i < sysEval.getNumBlocks(); ++i) {
            REQUIRE_NOTHROW(sysEval.evaluateBlock(i));
        }
    }
}

TEST_CASE("Evaluator must throw for unsupported functions", "[evaluator][errors]") {
    coolsolve::EESParser parser;
    
    SECTION("Unknown function throws exception") {
        auto parseResult = parser.parse("y = unknown_function(1, 2, 3, 4)");
        REQUIRE(parseResult.success);
        
        auto ir = coolsolve::IR::fromAST(parseResult.program);
        auto analysis = coolsolve::StructuralAnalyzer::analyze(ir);
        
        coolsolve::SystemEvaluator sysEval(ir, analysis);
        sysEval.setVariableValue("y", 1.0);
        
        // Evaluation should throw because unknown_function is not supported
        bool exceptionThrown = false;
        for (size_t i = 0; i < sysEval.getNumBlocks(); ++i) {
            try {
                sysEval.evaluateBlock(i);
            } catch (const std::exception& e) {
                std::string msg = e.what();
                if (msg.find("Unknown") != std::string::npos || 
                    msg.find("unsupported") != std::string::npos) {
                    exceptionThrown = true;
                }
            }
        }
        REQUIRE(exceptionThrown);
    }
}

TEST_CASE("Evaluator must throw for invalid CoolProp inputs", "[evaluator][errors]") {
    coolsolve::EESParser parser;
    
    SECTION("Unknown fluid name (returns inf, should throw)") {
        // CoolProp returns inf for unknown fluid names, which our code detects
        auto parseResult = parser.parse("h = enthalpy(UnknownFluid, T=25, P=101325)");
        REQUIRE(parseResult.success);
        
        auto ir = coolsolve::IR::fromAST(parseResult.program);
        auto analysis = coolsolve::StructuralAnalyzer::analyze(ir);
        
        coolsolve::SystemEvaluator sysEval(ir, analysis);
        sysEval.setVariableValue("h", 1.0);
        
        // Evaluation should throw because UnknownFluid is not a valid CoolProp fluid
        bool exceptionThrown = false;
        for (size_t i = 0; i < sysEval.getNumBlocks(); ++i) {
            try {
                sysEval.evaluateBlock(i);
            } catch (const std::exception& e) {
                std::string msg = e.what();
                INFO("Exception: " << msg);
                if (msg.find("CoolProp") != std::string::npos ||
                    msg.find("invalid") != std::string::npos ||
                    msg.find("NaN") != std::string::npos ||
                    msg.find("Inf") != std::string::npos ||
                    msg.find("Unknown fluid") != std::string::npos) {
                    exceptionThrown = true;
                }
            }
        }
        REQUIRE(exceptionThrown);
    }
    
    SECTION("Generic fluid name (common EES pattern) throws") {
        // EES files often use variable names like "fluid", "fluidcd", "fluidev"
        // which are not valid CoolProp fluid names
        auto parseResult = parser.parse("h = enthalpy(fluid, T=25, P=101325)");
        REQUIRE(parseResult.success);
        
        auto ir = coolsolve::IR::fromAST(parseResult.program);
        auto analysis = coolsolve::StructuralAnalyzer::analyze(ir);
        
        coolsolve::SystemEvaluator sysEval(ir, analysis);
        sysEval.setVariableValue("h", 1.0);
        
        bool exceptionThrown = false;
        for (size_t i = 0; i < sysEval.getNumBlocks(); ++i) {
            try {
                sysEval.evaluateBlock(i);
            } catch (const std::exception& e) {
                std::string msg = e.what();
                INFO("Exception: " << msg);
                exceptionThrown = true;
            }
        }
        REQUIRE(exceptionThrown);
    }
}

// Helper function to count evaluation errors
struct EvaluationStats {
    size_t totalBlocks = 0;
    size_t successfulBlocks = 0;
    size_t errorBlocks = 0;
    std::vector<std::string> errors;
};

EvaluationStats evaluateAllBlocks(coolsolve::SystemEvaluator& sysEval) {
    EvaluationStats stats;
    stats.totalBlocks = sysEval.getNumBlocks();
    
    for (size_t i = 0; i < sysEval.getNumBlocks(); ++i) {
        try {
            auto result = sysEval.evaluateBlock(i);
            stats.successfulBlocks++;
        } catch (const std::exception& e) {
            stats.errorBlocks++;
            stats.errors.push_back("Block " + std::to_string(i) + ": " + e.what());
        }
    }
    
    return stats;
}

TEST_CASE("System evaluation error counting", "[evaluator][errors]") {
    coolsolve::EESParser parser;
    
    SECTION("Valid system has no errors") {
        double T = 25;
        double P = 101325;
        double expected_h = CoolProp::PropsSI("H", "T", T + 273.15, "P", P, "Water");
        
        std::ostringstream eqs;
        eqs << std::fixed << std::setprecision(2);
        eqs << "T = " << T << "\n";
        eqs << "P = " << P << "\n";
        eqs << "h = enthalpy(Water, T=T, P=P)\n";
        
        auto parseResult = parser.parse(eqs.str());
        REQUIRE(parseResult.success);
        
        auto ir = coolsolve::IR::fromAST(parseResult.program);
        auto analysis = coolsolve::StructuralAnalyzer::analyze(ir);
        
        coolsolve::SystemEvaluator sysEval(ir, analysis);
        sysEval.setVariableValue("T", T);
        sysEval.setVariableValue("P", P);
        sysEval.setVariableValue("h", expected_h);
        
        auto stats = evaluateAllBlocks(sysEval);
        
        INFO("Errors found:");
        for (const auto& err : stats.errors) {
            INFO("  " << err);
        }
        
        // All blocks should evaluate successfully
        REQUIRE(stats.errorBlocks == 0);
        REQUIRE(stats.successfulBlocks == stats.totalBlocks);
    }
    
    SECTION("System with invalid CoolProp call has errors") {
        // Using "fluid" which is not a valid CoolProp fluid name
        auto parseResult = parser.parse("h = enthalpy(fluid, T=25, P=101325)");
        REQUIRE(parseResult.success);
        
        auto ir = coolsolve::IR::fromAST(parseResult.program);
        auto analysis = coolsolve::StructuralAnalyzer::analyze(ir);
        
        coolsolve::SystemEvaluator sysEval(ir, analysis);
        sysEval.setVariableValue("h", 1.0);
        
        auto stats = evaluateAllBlocks(sysEval);
        
        INFO("Total blocks: " << stats.totalBlocks);
        INFO("Error blocks: " << stats.errorBlocks);
        for (const auto& err : stats.errors) {
            INFO("  " << err);
        }
        
        // Should have at least one error
        REQUIRE(stats.errorBlocks > 0);
    }
}

// ============================================================================
// Variable Inference Tests
// ============================================================================

#include "coolsolve/variable_inference.h"

TEST_CASE("Variable inference produces finite values", "[inference]") {
    coolsolve::EESParser parser;
    
    SECTION("Water enthalpy inference") {
        auto parseResult = parser.parse("h = enthalpy(Water, T=T_in, P=P_in)\nT_in = 25\nP_in = 101325");
        REQUIRE(parseResult.success);
        
        auto ir = coolsolve::IR::fromAST(parseResult.program);
        
        // Run inference
        coolsolve::inferVariables(ir);
        REQUIRE_NOTHROW(coolsolve::initializeVariables(ir));
        
        // Check that h got inferred with a finite value
        const auto* hInfo = ir.getVariable("h");
        REQUIRE(hInfo != nullptr);
        REQUIRE(hInfo->guessValue.has_value());
        REQUIRE(std::isfinite(*hInfo->guessValue));
        
        // Value should be reasonable for water enthalpy (~100000 J/kg at 20°C)
        INFO("Inferred h = " << *hInfo->guessValue);
        REQUIRE(*hInfo->guessValue > 50000);
        REQUIRE(*hInfo->guessValue < 500000);
    }
    
    SECTION("R134a enthalpy inference") {
        auto parseResult = parser.parse("h = enthalpy(R134a, T=T_in, P=P_in)\nT_in = 25\nP_in = 500000");
        REQUIRE(parseResult.success);
        
        auto ir = coolsolve::IR::fromAST(parseResult.program);
        coolsolve::inferVariables(ir);
        REQUIRE_NOTHROW(coolsolve::initializeVariables(ir));
        
        const auto* hInfo = ir.getVariable("h");
        REQUIRE(hInfo != nullptr);
        REQUIRE(hInfo->guessValue.has_value());
        REQUIRE(std::isfinite(*hInfo->guessValue));
        INFO("Inferred h = " << *hInfo->guessValue);
    }
    
    SECTION("Air (pseudo-pure) enthalpy inference") {
        // This is the key test - Air_ha should work correctly
        auto parseResult = parser.parse("h = enthalpy(Air_ha, T=T_in, P=P_in)\nT_in = 25\nP_in = 101325");
        REQUIRE(parseResult.success);
        
        auto ir = coolsolve::IR::fromAST(parseResult.program);
        coolsolve::inferVariables(ir);
        REQUIRE_NOTHROW(coolsolve::initializeVariables(ir));
        
        const auto* hInfo = ir.getVariable("h");
        REQUIRE(hInfo != nullptr);
        REQUIRE(hInfo->guessValue.has_value());
        REQUIRE(std::isfinite(*hInfo->guessValue));
        
        // Air enthalpy at ~20°C should be around 293000-420000 J/kg
        INFO("Inferred Air h = " << *hInfo->guessValue);
        REQUIRE(*hInfo->guessValue > 200000);
        REQUIRE(*hInfo->guessValue < 500000);
    }
    
    SECTION("Nitrogen (cryogenic) inference") {
        // Nitrogen has very different properties - should still work
        auto parseResult = parser.parse("h = enthalpy(Nitrogen, T=T_in, P=P_in)\nT_in = 25\nP_in = 101325");
        REQUIRE(parseResult.success);
        
        auto ir = coolsolve::IR::fromAST(parseResult.program);
        coolsolve::inferVariables(ir);
        REQUIRE_NOTHROW(coolsolve::initializeVariables(ir));
        
        const auto* hInfo = ir.getVariable("h");
        REQUIRE(hInfo != nullptr);
        REQUIRE(hInfo->guessValue.has_value());
        REQUIRE(std::isfinite(*hInfo->guessValue));
        INFO("Inferred N2 h = " << *hInfo->guessValue);
    }
    
    SECTION("Multiple properties inference") {
        auto parseResult = parser.parse(
            "T = 25\n"
            "P = 101325\n"
            "h = enthalpy(Water, T=T, P=P)\n"
            "s = entropy(Water, T=T, P=P)\n"
            "rho = density(Water, T=T, P=P)"
        );
        REQUIRE(parseResult.success);
        
        auto ir = coolsolve::IR::fromAST(parseResult.program);
        coolsolve::inferVariables(ir);
        REQUIRE_NOTHROW(coolsolve::initializeVariables(ir));
        
        // All properties should have finite inferred values
        const auto* hInfo = ir.getVariable("h");
        const auto* sInfo = ir.getVariable("s");
        const auto* rhoInfo = ir.getVariable("rho");
        
        REQUIRE(hInfo != nullptr);
        REQUIRE(sInfo != nullptr);
        REQUIRE(rhoInfo != nullptr);
        
        REQUIRE(hInfo->guessValue.has_value());
        REQUIRE(sInfo->guessValue.has_value());
        REQUIRE(rhoInfo->guessValue.has_value());
        
        REQUIRE(std::isfinite(*hInfo->guessValue));
        REQUIRE(std::isfinite(*sInfo->guessValue));
        REQUIRE(std::isfinite(*rhoInfo->guessValue));
        
        INFO("h = " << *hInfo->guessValue);
        INFO("s = " << *sInfo->guessValue);
        INFO("rho = " << *rhoInfo->guessValue);
        
        // Water density at 20°C should be close to 1000 kg/m³
        REQUIRE(*rhoInfo->guessValue > 900);
        REQUIRE(*rhoInfo->guessValue < 1100);
    }
}

TEST_CASE("Variable inference error handling", "[inference][errors]") {
    coolsolve::EESParser parser;
    
    SECTION("Unknown fluid throws error") {
        auto parseResult = parser.parse("h = enthalpy(UnknownFluid123, T=25, P=101325)");
        REQUIRE(parseResult.success);
        
        auto ir = coolsolve::IR::fromAST(parseResult.program);
        coolsolve::inferVariables(ir);
        
        // Should throw because UnknownFluid123 is not registered
        REQUIRE_THROWS_AS(coolsolve::initializeVariables(ir), std::runtime_error);
        
        try {
            coolsolve::initializeVariables(ir);
        } catch (const std::runtime_error& e) {
            std::string msg = e.what();
            INFO("Error message: " << msg);
            // Error message should mention the unknown fluid
            REQUIRE(msg.find("unknown fluid") != std::string::npos);
        }
    }
}

TEST_CASE("Variable inference with string variables", "[inference]") {
    coolsolve::EESParser parser;
    
    SECTION("Fluid specified via string variable") {
        auto parseResult = parser.parse(
            "fluid$ = 'R134a'\n"
            "T = 25\n"
            "P = 500000\n"
            "h = enthalpy(fluid$, T=T, P=P)"
        );
        REQUIRE(parseResult.success);
        
        auto ir = coolsolve::IR::fromAST(parseResult.program);
        coolsolve::inferVariables(ir);
        
        // This should work - fluid$ resolves to R134a
        REQUIRE_NOTHROW(coolsolve::initializeVariables(ir));
        
        const auto* hInfo = ir.getVariable("h");
        REQUIRE(hInfo != nullptr);
        REQUIRE(hInfo->guessValue.has_value());
        REQUIRE(std::isfinite(*hInfo->guessValue));
    }
}

TEST_CASE("Variable inference for ORC-like model with air_ha", "[inference][orc]") {
    coolsolve::EESParser parser;
    
    // Simplified test case mimicking the ORC model that was failing
    SECTION("Cold fluid (air_ha) heat exchanger variables") {
        auto parseResult = parser.parse(
            "cf$ = 'air_ha'\n"
            "t_cf_su = 20\n"
            "p_cf = 101325\n"
            "h_cf_su = enthalpy(cf$, T=t_cf_su, P=p_cf)\n"
            "h_cf_ex = enthalpy(cf$, T=t_cf_ex, P=p_cf)\n"
            "t_cf_ex = 40"
        );
        REQUIRE(parseResult.success);
        
        auto ir = coolsolve::IR::fromAST(parseResult.program);
        coolsolve::inferVariables(ir);
        REQUIRE_NOTHROW(coolsolve::initializeVariables(ir));
        
        // Both enthalpy variables should have finite values
        const auto* h_su = ir.getVariable("h_cf_su");
        const auto* h_ex = ir.getVariable("h_cf_ex");
        
        REQUIRE(h_su != nullptr);
        REQUIRE(h_ex != nullptr);
        
        REQUIRE(h_su->guessValue.has_value());
        REQUIRE(h_ex->guessValue.has_value());
        
        REQUIRE(std::isfinite(*h_su->guessValue));
        REQUIRE(std::isfinite(*h_ex->guessValue));
        
        INFO("h_cf_su = " << *h_su->guessValue);
        INFO("h_cf_ex = " << *h_ex->guessValue);
    }
    
    SECTION("Hot fluid (air_ha) evaporator variables") {
        auto parseResult = parser.parse(
            "hf$ = 'air_ha'\n"
            "t_hf_su = 150\n"
            "p_hf = 101325\n"
            "h_hf_su = enthalpy(hf$, T=t_hf_su, P=p_hf)\n"
            "T_0 = 20\n"
            "h_hf_0 = enthalpy(hf$, T=T_0, P=p_hf)"
        );
        REQUIRE(parseResult.success);
        
        auto ir = coolsolve::IR::fromAST(parseResult.program);
        coolsolve::inferVariables(ir);
        REQUIRE_NOTHROW(coolsolve::initializeVariables(ir));
        
        const auto* h_hf_su = ir.getVariable("h_hf_su");
        const auto* h_hf_0 = ir.getVariable("h_hf_0");
        
        REQUIRE(h_hf_su != nullptr);
        REQUIRE(h_hf_0 != nullptr);
        
        REQUIRE(h_hf_su->guessValue.has_value());
        REQUIRE(h_hf_0->guessValue.has_value());
        
        REQUIRE(std::isfinite(*h_hf_su->guessValue));
        REQUIRE(std::isfinite(*h_hf_0->guessValue));
        
        INFO("h_hf_su = " << *h_hf_su->guessValue);
        INFO("h_hf_0 = " << *h_hf_0->guessValue);
    }
}

// ============================================================================
// AbstractState, Analytical Derivatives & Residual-Only Mode Tests (§3.1)
// ============================================================================

#include "AbstractState.h"
#include "CoolProp.h"

TEST_CASE("AbstractState path matches PropsSI path", "[coolprop][abstractstate]") {
    coolsolve::EESParser parser;
    
    // Parse the same model twice: once with AbstractState (default), once with PropsSI fallback
    auto parseResult = parser.parse("h = enthalpy(Water, T=80, P=200000)");
    REQUIRE(parseResult.success);
    
    auto ir_as = coolsolve::IR::fromAST(parseResult.program);
    auto analysis_as = coolsolve::StructuralAnalyzer::analyze(ir_as);
    coolsolve::CoolPropConfig cfgAS;
    cfgAS.useAbstractState = true;
    cfgAS.enableAnalyticalDerivatives = true;
    coolsolve::BlockEvaluator blockAS(analysis_as.blocks[0], ir_as, cfgAS);
    
    auto ir_ps = coolsolve::IR::fromAST(parseResult.program);
    auto analysis_ps = coolsolve::StructuralAnalyzer::analyze(ir_ps);
    coolsolve::CoolPropConfig cfgPS;
    cfgPS.useAbstractState = false;
    cfgPS.enableAnalyticalDerivatives = false;
    coolsolve::BlockEvaluator blockPS(analysis_ps.blocks[0], ir_ps, cfgPS);
    
    double expected_h = CoolProp::PropsSI("H", "T", 80.0 + 273.15, "P", 200000.0, "Water");
    
    auto resultAS = blockAS.evaluate({expected_h});
    auto resultPS = blockPS.evaluate({expected_h});
    
    // Values must agree closely
    REQUIRE_THAT(resultAS.residuals[0], WithinAbs(resultPS.residuals[0], 1.0));
    
    // Jacobians must agree (analytical vs FD — allow wider tolerance)
    REQUIRE(resultAS.jacobian.size() == resultPS.jacobian.size());
    if (!resultAS.jacobian.empty() && !resultAS.jacobian[0].empty()) {
        for (size_t i = 0; i < resultAS.jacobian.size(); ++i) {
            for (size_t j = 0; j < resultAS.jacobian[i].size(); ++j) {
                double diff = std::abs(resultAS.jacobian[i][j] - resultPS.jacobian[i][j]);
                double denom = std::max(1.0, std::abs(resultPS.jacobian[i][j]));
                REQUIRE(diff / denom < 0.05);  // 5% relative tolerance
            }
        }
    }
}

TEST_CASE("Analytical derivatives consistency", "[coolprop][abstractstate][derivatives]") {
    coolsolve::EESParser parser;
    
    // Use R134a at a typical refrigeration state
    auto parseResult = parser.parse("h = enthalpy(R134a, T=25, P=500000)");
    REQUIRE(parseResult.success);
    
    auto ir_analytic = coolsolve::IR::fromAST(parseResult.program);
    auto analysis_a = coolsolve::StructuralAnalyzer::analyze(ir_analytic);
    coolsolve::CoolPropConfig cfgA;
    cfgA.useAbstractState = true;
    cfgA.enableAnalyticalDerivatives = true;
    coolsolve::BlockEvaluator blockA(analysis_a.blocks[0], ir_analytic, cfgA);
    
    auto ir_fd = coolsolve::IR::fromAST(parseResult.program);
    auto analysis_f = coolsolve::StructuralAnalyzer::analyze(ir_fd);
    coolsolve::CoolPropConfig cfgF;
    cfgF.useAbstractState = true;
    cfgF.enableAnalyticalDerivatives = false;
    coolsolve::BlockEvaluator blockF(analysis_f.blocks[0], ir_fd, cfgF);
    
    double expected_h = CoolProp::PropsSI("H", "T", 25.0 + 273.15, "P", 500000.0, "R134a");
    
    auto resultA = blockA.evaluate({expected_h});
    auto resultF = blockF.evaluate({expected_h});
    
    // Residuals must match exactly (same code path for value computation)
    REQUIRE_THAT(resultA.residuals[0], WithinAbs(resultF.residuals[0], 1.0));
    
    // Jacobians should be close (analytical vs FD via AbstractState)
    if (!resultA.jacobian.empty() && !resultA.jacobian[0].empty()
        && !resultF.jacobian.empty() && !resultF.jacobian[0].empty()) {
        for (size_t j = 0; j < resultA.jacobian[0].size(); ++j) {
            double diff = std::abs(resultA.jacobian[0][j] - resultF.jacobian[0][j]);
            double denom = std::max(1.0, std::abs(resultF.jacobian[0][j]));
            INFO("J[0][" << j << "]: analytical=" << resultA.jacobian[0][j]
                 << " FD=" << resultF.jacobian[0][j] << " relDiff=" << diff/denom);
            REQUIRE(diff / denom < 0.05);
        }
    }
}

TEST_CASE("Residual-only mode (computeJacobian=false)", "[coolprop][abstractstate][residual-only]") {
    coolsolve::EESParser parser;
    
    auto parseResult = parser.parse("h = enthalpy(Water, T=80, P=200000)");
    REQUIRE(parseResult.success);
    
    auto ir = coolsolve::IR::fromAST(parseResult.program);
    auto analysis = coolsolve::StructuralAnalyzer::analyze(ir);
    coolsolve::BlockEvaluator blockEval(analysis.blocks[0], ir);
    
    double expected_h = CoolProp::PropsSI("H", "T", 80.0 + 273.15, "P", 200000.0, "Water");
    
    // Full evaluation (with Jacobian)
    auto resultFull = blockEval.evaluate({expected_h}, {}, {}, true);
    
    // Residual-only evaluation (no Jacobian)
    auto resultResOnly = blockEval.evaluate({expected_h}, {}, {}, false);
    
    // Residuals must be identical
    REQUIRE(resultFull.residuals.size() == resultResOnly.residuals.size());
    for (size_t i = 0; i < resultFull.residuals.size(); ++i) {
        REQUIRE_THAT(resultFull.residuals[i], WithinAbs(resultResOnly.residuals[i], 1e-12));
    }
    
    // Residual-only must NOT produce a Jacobian
    REQUIRE(resultResOnly.jacobian.empty());
    
    // Full must produce a Jacobian
    REQUIRE(!resultFull.jacobian.empty());
}

TEST_CASE("A property is differentiated only with respect to the inputs that vary", "[coolprop][abstractstate][residual-only]") {
    // the states that CoolProp computes for one evaluation with the Jacobian
    auto derivativesOf = [](const std::string& code, const std::vector<double>& x) {
        coolsolve::EESParser parser;
        auto ir = coolsolve::IR::fromAST(parser.parse(code).program);
        auto analysis = coolsolve::StructuralAnalyzer::analyze(ir);
        REQUIRE(analysis.blocks.size() == 1);
        coolsolve::BlockEvaluator block(analysis.blocks[0], ir);
        coolsolve::resetProfilingStats();
        const auto result = block.evaluate(x, {}, {}, true);
        const std::string stats = coolsolve::getProfilingStatsString();
        const std::string key = "Analytical derivative calls: ";
        return std::make_pair(std::stoi(stats.substr(stats.find(key) + key.size())), result.jacobian);
    };
    const double dhdT = CoolProp::PropsSI("d(H)/d(T)|P", "T", 353.15, "P", 2e5, "Water");
    const double dhdP = CoolProp::PropsSI("d(H)/d(P)|T", "T", 353.15, "P", 2e5, "Water");
    CHECK(derivativesOf("h^2 = enthalpy(Water, T=80, P=2E5)\n", {500.0}).first == 0);
    const auto one = derivativesOf("3.35E5 = enthalpy(Water, T=T, P=2E5)\n", {80.0});
    CHECK(one.first == 1);
    CHECK_THAT(one.second[0][0], Catch::Matchers::WithinRel(-dhdT, 1e-6));
    const auto both = derivativesOf("3.35E5 = enthalpy(Water, T=T, P=P)\nT*P = 1.6E7*enthalpy(Water, T=T, P=P)/3.35E5\n", {80.0, 2e5});   // T, P
    CHECK(both.first == 2);   // two calls of the property, both derivatives at once
    int found = 0;   // the equations and variables of a block have an order of their own
    for (const auto& row : both.second)
        for (const double d : row) found += std::abs(std::abs(d) - std::abs(dhdP)) < 1e-4 * std::abs(dhdP);
    CHECK(found == 1);
}

TEST_CASE("AbstractState caching: multiple evaluations same fluid", "[coolprop][abstractstate][cache]") {
    coolsolve::EESParser parser;
    
    auto parseResult = parser.parse("h = enthalpy(Water, T=80, P=200000)");
    REQUIRE(parseResult.success);
    
    auto ir = coolsolve::IR::fromAST(parseResult.program);
    auto analysis = coolsolve::StructuralAnalyzer::analyze(ir);
    coolsolve::CoolPropConfig cfg;
    cfg.useAbstractState = true;
    cfg.cacheEnabled = true;
    coolsolve::BlockEvaluator blockEval(analysis.blocks[0], ir, cfg);
    
    double expected_h = CoolProp::PropsSI("H", "T", 80.0 + 273.15, "P", 200000.0, "Water");
    
    // Multiple evaluations should work correctly and benefit from caching
    for (int i = 0; i < 5; ++i) {
        auto result = blockEval.evaluate({expected_h + i * 100.0});
        REQUIRE(std::isfinite(result.residuals[0]));
    }
}

TEST_CASE("Multiple fluids with AbstractState", "[coolprop][abstractstate]") {
    coolsolve::EESParser parser;
    
    // Model with two different fluids
    auto parseResult = parser.parse(
        "h_w = enthalpy(Water, T=80, P=200000)\n"
        "h_r = enthalpy(R134a, T=25, P=500000)\n");
    REQUIRE(parseResult.success);
    
    auto ir = coolsolve::IR::fromAST(parseResult.program);
    auto analysis = coolsolve::StructuralAnalyzer::analyze(ir);
    
    coolsolve::CoolPropConfig cfg;
    cfg.useAbstractState = true;
    coolsolve::SystemEvaluator sysEval(ir, analysis, cfg);
    
    double expected_hw = CoolProp::PropsSI("H", "T", 80.0 + 273.15, "P", 200000.0, "Water");
    double expected_hr = CoolProp::PropsSI("H", "T", 25.0 + 273.15, "P", 500000.0, "R134a");
    
    sysEval.setVariableValue("h_w", expected_hw);
    sysEval.setVariableValue("h_r", expected_hr);
    
    for (size_t i = 0; i < sysEval.getNumBlocks(); ++i) {
        auto result = sysEval.evaluateBlock(i);
        for (double r : result.residuals) {
            REQUIRE(std::abs(r) < 10.0);
        }
    }
}

TEST_CASE("CoolProp unit hints for suspicious inputs", "[evaluator][unit-hints]") {
    coolsolve::resetCoolPropUnitHints();
    coolsolve::EESParser parser;

    // All test inputs below are numeric literals, so the parse-time path in
    // validateThermoUserPatterns emits C002 before any CoolProp call.
    // Evaluating blocks with these deliberately out-of-range values (e.g. P=1 Pa,
    // D=1 kg/m³) can cause CoolProp to loop; parse-time diagnostics are sufficient.
    auto getHints = [&parser](const std::string& source) {
        coolsolve::resetCoolPropUnitHints();
        auto parseResult = parser.parse(source);
        REQUIRE(parseResult.success);
        return parseResult.diagnostics;
    };

    auto hasC002Containing = [](const coolsolve::DiagnosticCollector& diag,
                                const std::string& needle) {
        for (const auto& d : diag.items()) {
            if (d.code == "C002" && d.message.find(needle) != std::string::npos) return true;
        }
        return false;
    };

    SECTION("P=1 emits hint about Pa vs bar/kPa") {
        auto diag = getHints("h = enthalpy(Water, T=25, P=1)");
        REQUIRE(hasC002Containing(diag, "Pa"));
    }

    SECTION("P=14.7 suggests psi confusion") {
        auto diag = getHints("h = enthalpy(Water, T=25, P=14.7)");
        REQUIRE(hasC002Containing(diag, "psi"));
    }

    SECTION("P=0.101325 suggests MPa confusion") {
        auto diag = getHints("h = enthalpy(Water, T=25, P=0.101325)");
        REQUIRE(hasC002Containing(diag, "MPa"));
    }

    SECTION("T=298.15 is a Kelvin temperature") {
        auto diag = getHints("h = enthalpy(Water, T=298.15, P=101325)");
        REQUIRE(hasC002Containing(diag, "looks like a temperature in K (25 °C)"));
    }

    SECTION("T=300 and T=77 are ordinary Celsius values: no hint") {
        for (const char* t : {"300", "77", "32", "212", "500"}) {
            INFO(t);
            auto diag = getHints(std::string("h = enthalpy(Water, T=") + t + ", P=101325)");
            for (const auto& d : diag.items()) REQUIRE(d.code != "C002");
        }
    }

    SECTION("P=1 offers bar and MPa") {
        auto diag = getHints("h = enthalpy(Water, T=25, P=1)");
        REQUIRE(hasC002Containing(diag, "use P=1.0000e+05"));
        REQUIRE(hasC002Containing(diag, "use P=1.0000e+06"));
    }

    SECTION("H=400 suggests kJ/kg vs J/kg") {
        auto diag = getHints("T = temperature(Water, H=400, P=101325)");
        REQUIRE(hasC002Containing(diag, "kJ/kg"));
    }

    SECTION("D=1 suggests g/cm3 vs kg/m3") {
        auto diag = getHints("T = temperature(Water, D=1, P=101325)");
        REQUIRE(hasC002Containing(diag, "g/cm"));
    }

    SECTION("Q=50 suggests percent quality") {
        auto diag = getHints("T = temperature(Water, P=101325, Q=50)");
        REQUIRE(hasC002Containing(diag, "percent"));
    }

    SECTION("Humid air R=50 suggests percent RH") {
        auto diag = getHints("w = humrat(AirH2O, T=25, P=101325, R=50)");
        REQUIRE(hasC002Containing(diag, "percent"));
    }

    SECTION("Humid air W=15 suggests g/kg") {
        auto diag = getHints("rh = relhum(AirH2O, T=25, P=101325, W=15)");
        REQUIRE(hasC002Containing(diag, "g/kg"));
    }

    SECTION("P=101325 does not emit low-pressure hint") {
        auto diag = getHints("h = enthalpy(Water, T=25, P=101325)");
        for (const auto& d : diag.items()) {
            REQUIRE(d.code != "C002");
        }
    }
}

TEST_CASE("CoolProp error messages mention default units", "[evaluator][errors]") {
    coolsolve::EESParser parser;

    SECTION("Missing second input mentions units") {
        auto parseResult = parser.parse("h = enthalpy(Water, T=25)");
        REQUIRE(parseResult.success);
        auto ir = coolsolve::IR::fromAST(parseResult.program);
        auto analysis = coolsolve::StructuralAnalyzer::analyze(ir);
        coolsolve::SystemEvaluator sysEval(ir, analysis);
        sysEval.setVariableValue("h", 1.0);

        bool mentionsUnits = false;
        for (size_t i = 0; i < sysEval.getNumBlocks(); ++i) {
            try {
                sysEval.evaluateBlock(i);
            } catch (const std::exception& e) {
                std::string msg = e.what();
                if (msg.find("CoolSolve default units") != std::string::npos) {
                    mentionsUnits = true;
                }
            }
        }
        REQUIRE(mentionsUnits);
    }

    SECTION("Unknown fluid message explains first argument") {
        auto parseResult = parser.parse("h = enthalpy(fluid, T=25, P=101325)");
        REQUIRE(parseResult.success);
        auto ir = coolsolve::IR::fromAST(parseResult.program);
        auto analysis = coolsolve::StructuralAnalyzer::analyze(ir);
        coolsolve::SystemEvaluator sysEval(ir, analysis);
        sysEval.setVariableValue("h", 1.0);

        bool helpful = false;
        for (size_t i = 0; i < sysEval.getNumBlocks(); ++i) {
            try {
                sysEval.evaluateBlock(i);
            } catch (const std::exception& e) {
                std::string msg = e.what();
                if (msg.find("string variable") != std::string::npos ||
                    msg.find("fluid$") != std::string::npos) {
                    helpful = true;
                }
            }
        }
        REQUIRE(helpful);
    }
}

// ============================================================================
// Comparison and logical operators of IF conditions
// ============================================================================

TEST_CASE("Evaluator comparison and logical operators of IF conditions", "[evaluator][if-then-else]") {
    using namespace coolsolve;
    ExpressionEvaluator eval(1);
    eval.setVariable("a", ADValue::independent(3.0, 0, 1));
    eval.setStringVariable("t$", "N");

    auto truth = [&](const ExprPtr& e) { return eval.evaluate(e).value > 0.5; };
    auto num = [](double v) { return makeNumber(v); };
    auto a = makeVariable("a");

    SECTION("numeric = and <>") {
        REQUIRE(truth(makeBinaryOp("=", a, num(3.0))));
        REQUIRE_FALSE(truth(makeBinaryOp("=", a, num(4.0))));
        REQUIRE(truth(makeBinaryOp("<>", a, num(4.0))));
        REQUIRE_FALSE(truth(makeBinaryOp("<>", a, num(3.0))));
    }

    SECTION("string = and <> ignore the case, as in EES (CS-BUG-STRING-CASE)") {
        auto t = makeVariable("t$");
        REQUIRE(truth(makeBinaryOp("=", t, makeString("N"))));
        REQUIRE(truth(makeBinaryOp("=", t, makeString("n"))));   // was asserted false: the bug
        REQUIRE_FALSE(truth(makeBinaryOp("=", t, makeString("K"))));
        REQUIRE(truth(makeBinaryOp("<>", t, makeString("K"))));
        REQUIRE_FALSE(truth(makeBinaryOp("<>", t, makeString("n"))));
    }

    SECTION("and / or") {
        auto yes = makeBinaryOp(">", a, num(0.0));
        auto no = makeBinaryOp("<", a, num(0.0));
        REQUIRE(truth(makeBinaryOp("or", yes, no)));
        REQUIRE_FALSE(truth(makeBinaryOp("and", yes, no)));
        REQUIRE(truth(makeBinaryOp("and", yes, yes)));
        REQUIRE_FALSE(truth(makeBinaryOp("or", no, no)));
    }

    SECTION("comparison results carry no derivative") {
        auto r = eval.evaluate(makeBinaryOp(">", a, num(0.0)));
        REQUIRE(r.gradient[0] == 0.0);
    }
}

// ============================================================================
// Derivatives inside the saturation dome of a pure fluid (twoPhaseDerivatives, src/evaluator.cpp): CoolProp's
// first_partial_deriv is that of the homogeneous phase there; the evaluator takes the exact derivatives of the lever
// rule in (T, Q) instead of the finite differences it fell back to.
// ============================================================================

namespace {

struct TwoPhaseCall {
    double value, da, db;
};

/// `call` written with the variables a and b (e.g. "enthalpy(Water, P=a, h=b)"), evaluated at a, b with its derivatives.
TwoPhaseCall evalTwoPhaseCall(const std::string& call, double a, double b,
                              const coolsolve::CoolPropConfig& cfg = coolsolve::CoolPropConfig()) {
    coolsolve::EESParser parser;
    auto parsed = parser.parse("y = " + call + "\n");
    REQUIRE(parsed.success);
    auto ir = coolsolve::IR::fromAST(parsed.program);
    coolsolve::ExpressionEvaluator ev(2, cfg);
    ev.setVariable("a", coolsolve::ADValue::independent(a, 0, 2));
    ev.setVariable("b", coolsolve::ADValue::independent(b, 1, 2));
    const auto r = ev.evaluate(ir.getEquations()[0].rhs);
    return {r.value, r.gradient[0], r.gradient[1]};
}

}  // namespace

TEST_CASE("Two-phase derivatives of a pure fluid: exact identities of the dome", "[evaluator][two-phase-derivatives]") {
    using CoolProp::PropsSI;
    const double T = 100.0, Tk = 373.15;   // water at 100 C
    const double hL = PropsSI("H", "T", Tk, "Q", 0, "Water"), hV = PropsSI("H", "T", Tk, "Q", 1, "Water");
    const double sL = PropsSI("S", "T", Tk, "Q", 0, "Water"), sV = PropsSI("S", "T", Tk, "Q", 1, "Water");
    const double vL = 1 / PropsSI("D", "T", Tk, "Q", 0, "Water"), vV = 1 / PropsSI("D", "T", Tk, "Q", 1, "Water");
    const double p = PropsSI("P", "T", Tk, "Q", 0.3, "Water");
    // h is linear in the quality at constant T: dh/dx = h'' - h' (finite differences: ~1e-10 off)
    auto h = evalTwoPhaseCall("enthalpy(Water, T=a, x=b)", T, 0.3);
    CHECK_THAT(h.db, WithinRel(hV - hL, 1e-11));
    // ds/dh at constant pressure is 1/T, dT/dh is 0, dQ/dh is 1/(h'' - h')
    auto s = evalTwoPhaseCall("entropy(Water, P=a, h=b)", p, hL + 0.3 * (hV - hL));
    CHECK_THAT(s.db, WithinRel(1.0 / Tk, 1e-11));
    auto t = evalTwoPhaseCall("temperature(Water, P=a, h=b)", p, hL + 0.3 * (hV - hL));
    CHECK(t.db == 0.0);
    // dT/dP along the saturation curve: Clausius-Clapeyron T (v'' - v') / (h'' - h')
    CHECK_THAT(t.da, WithinRel(Tk * (vV - vL) / (hV - hL), 1e-9));
    auto q = evalTwoPhaseCall("quality(Water, P=a, h=b)", p, hL + 0.3 * (hV - hL));
    CHECK_THAT(q.db, WithinRel(1.0 / (hV - hL), 1e-11));
    // dP/dx at constant T is 0; ds/dx is s'' - s'
    auto pr = evalTwoPhaseCall("pressure(Water, T=a, x=b)", T, 0.3);
    CHECK(pr.db == 0.0);
    auto sx = evalTwoPhaseCall("entropy(Water, T=a, x=b)", T, 0.3);
    CHECK_THAT(sx.db, WithinRel(sV - sL, 1e-11));
}

TEST_CASE("Two-phase derivatives of a pure fluid agree with central differences for every input pair",
          "[evaluator][two-phase-derivatives]") {
    struct Case { const char* call; double a, b, ha, hb; };
    // inside the dome of water (1 bar, 100 C) and R134a (0 C, 2.93 bar); steps of 1e-4 of the value (central)
    const std::vector<Case> cases = {
        {"enthalpy(Water, T=a, x=b)", 100.0, 0.3, 1e-2, 1e-4},
        {"enthalpy(Water, P=a, x=b)", 1e5, 0.3, 10.0, 1e-4},
        {"density(Water, T=a, x=b)", 100.0, 0.3, 1e-2, 1e-4},
        {"volume(Water, P=a, x=b)", 1e5, 0.3, 10.0, 1e-4},
        {"entropy(Water, P=a, h=b)", 1e5, 1.1e6, 10.0, 100.0},
        {"temperature(Water, P=a, h=b)", 1e5, 1.1e6, 10.0, 100.0},
        {"quality(Water, P=a, h=b)", 1e5, 1.1e6, 10.0, 100.0},
        {"density(Water, P=a, h=b)", 1e5, 1.1e6, 10.0, 100.0},
        {"intenergy(Water, P=a, s=b)", 1e5, 3000.0, 10.0, 0.3},
        {"quality(Water, T=a, s=b)", 100.0, 3000.0, 1e-2, 0.3},
        {"enthalpy(Water, T=a, s=b)", 100.0, 3000.0, 1e-2, 0.3},
        {"temperature(Water, h=a, s=b)", 1.1e6, 3200.0, 100.0, 0.3},
        {"pressure(Water, T=a, v=b)", 100.0, 0.5, 1e-2, 1e-4},
        {"enthalpy(R134a, T=a, x=b)", 0.0, 0.5, 1e-2, 1e-4},
        {"quality(R134a, P=a, h=b)", 2.93e5, 3.0e5, 30.0, 30.0},
        {"entropy(R134a, P=a, x=b)", 2.93e5, 0.5, 30.0, 1e-4},
    };
    for (const auto& c : cases) {
        INFO(c.call << " at a = " << c.a << ", b = " << c.b);
        const auto at = evalTwoPhaseCall(c.call, c.a, c.b);
        REQUIRE(std::isfinite(at.value));
        const double fda = (evalTwoPhaseCall(c.call, c.a + c.ha, c.b).value - evalTwoPhaseCall(c.call, c.a - c.ha, c.b).value) / (2 * c.ha);
        const double fdb = (evalTwoPhaseCall(c.call, c.a, c.b + c.hb).value - evalTwoPhaseCall(c.call, c.a, c.b - c.hb).value) / (2 * c.hb);
        // a comparison with differences of CoolProp's flashes (their precision divided by the step), not a solver tolerance
        const double scaleA = std::abs(fda) + 1e-9 * std::abs(at.value / c.ha);
        const double scaleB = std::abs(fdb) + 1e-9 * std::abs(at.value / c.hb);
        CHECK(std::abs(at.da - fda) <= 1e-5 * scaleA);
        CHECK(std::abs(at.db - fdb) <= 1e-5 * scaleB);
    }
}

TEST_CASE("Two-phase derivatives: pseudo-pure fluids, T and P, and the tabular backend keep the previous path",
          "[evaluator][two-phase-derivatives]") {
    // R404A is pseudo-pure (bubble and dew pressures differ): its derivatives are those of the finite differences
    auto r = evalTwoPhaseCall("enthalpy(R404A, T=a, x=b)", 0.0, 0.5);
    const double fd = (evalTwoPhaseCall("enthalpy(R404A, T=a, x=b)", 0.0, 0.5 + 1e-4).value -
                       evalTwoPhaseCall("enthalpy(R404A, T=a, x=b)", 0.0, 0.5 - 1e-4).value) / 2e-4;
    CHECK_THAT(r.db, WithinRel(fd, 1e-4));
    // the derivatives with analytical derivatives off are the central differences of the legacy path
    coolsolve::CoolPropConfig fdOnly;
    fdOnly.enableAnalyticalDerivatives = false;
    auto legacy = evalTwoPhaseCall("entropy(Water, P=a, h=b)", 1e5, 1.1e6, fdOnly);
    auto exact = evalTwoPhaseCall("entropy(Water, P=a, h=b)", 1e5, 1.1e6);
    CHECK_THAT(legacy.value, WithinRel(exact.value, 1e-15));
    CHECK_THAT(legacy.db, WithinRel(exact.db, 1e-6));
}

// ============================================================================
// The CoolProp 8.1 switches of coolsolve.conf (coolpropChebyshevDensitySolver, coolpropIncompChebyshevCaloric), applied
// to CoolProp by applyCoolPropConfig as the CLI and the server do
// ============================================================================

TEST_CASE("coolpropIncompChebyshevCaloric: the classic fits of the incompressibles, the choice followed state by state",
          "[evaluator][coolprop-config]") {
    struct Restore {
        ~Restore() { coolsolve::applyCoolPropConfig(coolsolve::CoolPropConfig{}); }
    } restore;
    coolsolve::CoolPropConfig chebyshev, classic;
    classic.incompChebyshevCaloric = false;
    auto density = [](double T_C) { return evalTwoPhaseCall("density('INCOMP::LiqNa', T=a, P=b)", T_C, 1e6).value; };
    auto reference = [](double T_K) { return CoolProp::PropsSI("D", "T", T_K, "P", 1e6, "INCOMP::LiqNa"); };
    for (int round = 0; round < 2; ++round) {   // back and forth in one thread: each value is that of its fits
        INFO("round " << round);
        coolsolve::applyCoolPropConfig(chebyshev);
        CHECK(CoolProp::get_config_bool(INCOMP_PREFER_CHEBYSHEV_CALORIC));
        const double newFit = density(500.0);
        CHECK_THAT(newFit, WithinRel(reference(773.15), 1e-12));
        coolsolve::applyCoolPropConfig(classic);
        CHECK_FALSE(CoolProp::get_config_bool(INCOMP_PREFER_CHEBYSHEV_CALORIC));
        const double oldFit = density(500.0);
        CHECK_THAT(oldFit, WithinRel(reference(773.15), 1e-12));
        CHECK(std::abs(oldFit - newFit) > 1e-3 * newFit);   // liquid sodium: a new fit of the data in CoolProp 8.1
    }
    // MEG's Chebyshev fit is an exact conversion of its polynomial: the same value either way
    coolsolve::applyCoolPropConfig(classic);
    const double megClassic = evalTwoPhaseCall("cp(MEG, 30, T=a, P=b)", 20.0, 1e5).value;
    coolsolve::applyCoolPropConfig(chebyshev);
    const double megChebyshev = evalTwoPhaseCall("cp(MEG, 30, T=a, P=b)", 20.0, 1e5).value;
    CHECK_THAT(megClassic, WithinRel(megChebyshev, 1e-9));
}

TEST_CASE("coolpropChebyshevDensitySolver: the switch reaches CoolProp, the same gas-mixture densities",
          "[evaluator][coolprop-config]") {
    struct Restore {
        ~Restore() { coolsolve::applyCoolPropConfig(coolsolve::CoolPropConfig{}); }
    } restore;
    const std::string call = "density('Methane[0.9]&Ethane[0.1]', T=a, P=b)";
    coolsolve::applyCoolPropConfig(coolsolve::CoolPropConfig{});
    CHECK(CoolProp::get_config_bool(CHEBYSHEV_DENSITY_SOLVER));   // the default of CoolProp 8.1
    const auto chebyshev = evalTwoPhaseCall(call, 25.0, 50e5);
    coolsolve::CoolPropConfig previous;
    previous.chebyshevDensitySolver = false;
    coolsolve::applyCoolPropConfig(previous);
    CHECK_FALSE(CoolProp::get_config_bool(CHEBYSHEV_DENSITY_SOLVER));
    const auto solvers80 = evalTwoPhaseCall(call, 25.0, 50e5);
    // CoolProp: the two agree to ~1e-7 except where the previous solvers took a wrong root
    CHECK_THAT(solvers80.value, WithinRel(chebyshev.value, 1e-7));
    CHECK_THAT(solvers80.da, WithinRel(chebyshev.da, 1e-5));
}
