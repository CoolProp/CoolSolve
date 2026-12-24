#include "coolsolve/solution_checker.h"
#include "coolsolve/solver_common.h"
#include <iostream>
#include <fstream>
#include <iomanip>
#include <cmath>
#include <algorithm>
#include <cctype>
#include <limits>

namespace coolsolve {

namespace {
// True if `expr` contains an INTEGRAL() call (equation-based dynamic model).
// Such equations are declared/verified by the IntegralSolver's trajectory, not
// by a final-state LHS==RHS check (the evaluator has no standalone `integral`
// built-in), so the solution checker skips them.
bool containsIntegralCall(const ExprPtr& expr) {
    if (!expr) return false;
    bool found = false;
    std::visit([&](const auto& node) {
        using T = std::decay_t<decltype(node)>;
        if constexpr (std::is_same_v<T, FunctionCall>) {
            std::string n = node.name;
            std::transform(n.begin(), n.end(), n.begin(),
                           [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
            if (n == "integral") found = true;
        }
    }, expr->node);
    if (found) return true;
    std::visit([&](const auto& node) {
        using T = std::decay_t<decltype(node)>;
        if constexpr (std::is_same_v<T, UnaryOp>) {
            found = containsIntegralCall(node.operand);
        } else if constexpr (std::is_same_v<T, BinaryOp>) {
            found = containsIntegralCall(node.left) || containsIntegralCall(node.right);
        } else if constexpr (std::is_same_v<T, FunctionCall>) {
            for (const auto& a : node.args) if ((found = containsIntegralCall(a))) return;
            for (const auto& na : node.namedArgs) if ((found = containsIntegralCall(na.second))) return;
        } else if constexpr (std::is_same_v<T, Variable>) {
            for (const auto& idx : node.indices) if ((found = containsIntegralCall(idx))) return;
        }
    }, expr->node);
    return found;
}

/// |lhs - rhs|, and in \p relative the same over max(|lhs|, |rhs|, 1). A side that is infinite or undefined is an
/// infinite error (a NaN would compare false with everything and hide the equation from the maxima of the report).
double equationError(double lhs, double rhs, double& relative) {
    if (!std::isfinite(lhs) || !std::isfinite(rhs)) return relative = std::numeric_limits<double>::infinity();
    const double error = std::abs(lhs - rhs);
    relative = error / std::max({std::abs(lhs), std::abs(rhs), 1.0});
    return error;
}
}  // namespace

SolutionCheckResult checkSolution(
    const IR& ir,
    const std::map<std::string, double, CaseInsensitiveLess>& variables,
    const std::map<std::string, std::string, CaseInsensitiveLess>& stringVars,
    const CoolPropConfig& config,
    double tolerance,
    const LookupTableStore* lookupStore)
{
    SolutionCheckResult result;
    const auto& equations = ir.getEquations();
    result.totalEquations = equations.size();

    // Set up a residual-only expression evaluator (no derivatives needed)
    // Disable clamping so that out-of-range CoolProp inputs are caught as errors
    ExpressionEvaluator exprEval(0, config);
    exprEval.setResidualOnly(true);
    exprEval.setDisableClamping(true);
    exprEval.setDiagnostics(&result.diagnostics);
    if (lookupStore) exprEval.setLookupTableStore(lookupStore);

    // Register user-defined functions and procedures
    for (const auto& func : ir.getFunctions()) {
        exprEval.registerFunction(func);
    }
    for (const auto& proc : ir.getProcedures()) {
        exprEval.registerProcedure(proc);
    }

    // Load all variable values into the evaluator
    for (const auto& [name, value] : variables) {
        exprEval.setVariable(name, ADValue::constant(value, 0));
    }
    for (const auto& [name, value] : stringVars) {
        exprEval.setStringVariable(name, value);
    }

    // Evaluate each equation
    for (size_t eq = 0; eq < equations.size(); ++eq) {
        const EquationInfo& eqInfo = equations[eq];

        // Handle procedure CALLs
        if (eqInfo.procedureCall) {
            // Store old output values
            std::map<std::string, double> oldOutputs;
            for (const auto& var : eqInfo.procedureCall->outputVars) {
                std::string name = exprEval.resolveVariableName(var);
                oldOutputs[name] = exprEval.getVariable(name).value;
            }

            // Execute the procedure
            try {
                exprEval.evaluateProcedureCall(*eqInfo.procedureCall);
            } catch (const std::exception& e) {
                // If procedure fails, report all outputs as violated
                for (const auto& var : eqInfo.procedureCall->outputVars) {
                    std::string name = exprEval.resolveVariableName(var);
                    EquationCheckResult check;
                    check.equationId = eqInfo.id;
                    check.originalText = eqInfo.originalText + " [output: " + name + ", ERROR: " + e.what() + "]";
                    check.lhsValue = oldOutputs[name];
                    check.rhsValue = std::numeric_limits<double>::quiet_NaN();
                    check.residual = std::numeric_limits<double>::infinity();
                    check.relativeError = std::numeric_limits<double>::infinity();
                    check.satisfied = false;
                    check.isProcedureCall = true;
                    result.checks.push_back(check);
                    result.violatedCount++;
                    result.allSatisfied = false;
                }
                if (isFatalEvaluationError(e.what())) {   // a CALL ERROR: the check stops here
                    result.fatalError = e.what();
                    return result;
                }
                // Skip sibling CALL equations
                size_t nOut = eqInfo.procedureCall->outputVars.size();
                if (nOut > 1) {
                    for (size_t s = 0; s < nOut - 1 && eq + 1 < equations.size(); ++s) {
                        eq++;
                        result.skippedCount++;
                    }
                }
                continue;
            }

            // Compare old values with new procedure outputs
            for (const auto& var : eqInfo.procedureCall->outputVars) {
                std::string name = exprEval.resolveVariableName(var);
                double oldVal = oldOutputs[name];
                double newVal = exprEval.getVariable(name).value;
                double relError = 0.0;
                const double absResidual = equationError(oldVal, newVal, relError);

                EquationCheckResult check;
                check.equationId = eqInfo.id;
                check.originalText = eqInfo.originalText + " [output: " + name + "]";
                check.lhsValue = oldVal;
                check.rhsValue = newVal;
                check.residual = absResidual;
                check.relativeError = relError;
                check.satisfied = (relError <= tolerance);
                check.isProcedureCall = true;
                result.checks.push_back(check);

                if (check.satisfied) {
                    result.satisfiedCount++;
                } else {
                    result.violatedCount++;
                    result.allSatisfied = false;
                }
                if (absResidual > result.maxResidual) {
                    result.maxResidual = absResidual;
                    result.worstEquationText = check.originalText;
                    result.worstEquationId = eqInfo.id;
                }
                if (relError > result.maxRelativeError) {
                    result.maxRelativeError = relError;
                }

                // Restore old value so other equations still see the .sol value
                exprEval.setVariable(name, ADValue::constant(oldVal, 0));
            }

            // Skip the remaining N-1 sibling equations for this CALL.
            // Each CALL with N outputs creates N consecutive EquationInfo
            // entries, each with procedureCall set. We already checked all
            // outputs above, so skip the duplicates.
            size_t nOutputs = eqInfo.procedureCall->outputVars.size();
            if (nOutputs > 1) {
                size_t toSkip = nOutputs - 1;
                for (size_t s = 0; s < toSkip && eq + 1 < equations.size(); ++s) {
                    eq++;
                    result.skippedCount++;
                }
            }
            continue;
        }

        // Skip placeholder equations (secondary CALL outputs with null LHS/RHS)
        if (!eqInfo.lhs || !eqInfo.rhs) {
            result.skippedCount++;
            continue;
        }

        // Skip integral-declaring equations: they are ODE declarations whose
        // correctness is established by the IntegralSolver's trajectory, not by
        // a final-state LHS==RHS check (the evaluator has no standalone
        // `integral` built-in). Phase 7 adds trajectory-based re-checking.
        if (containsIntegralCall(eqInfo.rhs) || containsIntegralCall(eqInfo.lhs)) {
            result.skippedCount++;
            continue;
        }

        // Evaluate normal equation: LHS = RHS
        double lhsVal = 0.0, rhsVal = 0.0;
        try {
            if (isStringAssignment(eqInfo)) {
                // X$ = <string expression>: the strings are compared, the case aside (lhs 1, rhs 0 when they differ)
                const std::string& name = eqInfo.lhs->as<Variable>().name;
                const auto given = stringVars.find(name);
                if (given == stringVars.end()) throw std::runtime_error("string variable not found: " + name);
                lhsVal = eesStringEqual(given->second, exprEval.evaluateString(eqInfo.rhs)) ? 0.0 : 1.0;
            } else {
                lhsVal = exprEval.evaluate(eqInfo.lhs).value;
                rhsVal = exprEval.evaluate(eqInfo.rhs).value;
            }
        } catch (const std::exception& e) {
            EquationCheckResult check;
            check.equationId = eqInfo.id;
            check.originalText = eqInfo.originalText + " [EVAL ERROR: " + e.what() + "]";
            check.lhsValue = lhsVal;
            check.rhsValue = rhsVal;
            check.residual = std::numeric_limits<double>::infinity();
            check.relativeError = std::numeric_limits<double>::infinity();
            check.satisfied = false;
            check.isProcedureCall = false;
            result.checks.push_back(check);
            result.violatedCount++;
            result.allSatisfied = false;
            if (isFatalEvaluationError(e.what())) {   // a CALL ERROR: the check stops here
                result.fatalError = e.what();
                return result;
            }
            continue;
        }

        double relError = 0.0;
        const double absResidual = equationError(lhsVal, rhsVal, relError);

        EquationCheckResult check;
        check.equationId = eqInfo.id;
        check.originalText = eqInfo.originalText;
        check.lhsValue = lhsVal;
        check.rhsValue = rhsVal;
        check.residual = absResidual;
        check.relativeError = relError;
        check.satisfied = (relError <= tolerance);
        check.isProcedureCall = false;
        result.checks.push_back(check);

        if (check.satisfied) {
            result.satisfiedCount++;
        } else {
            result.violatedCount++;
            result.allSatisfied = false;
        }
        if (absResidual > result.maxResidual) {
            result.maxResidual = absResidual;
            result.worstEquationText = eqInfo.originalText;
            result.worstEquationId = eqInfo.id;
        }
        if (relError > result.maxRelativeError) {
            result.maxRelativeError = relError;
        }
    }

    // If CoolProp reported any errors (C001) during final verification,
    // the solution contains invalid thermodynamic evaluations.
    // Mark these as violations so the solve is flagged as failed.
    if (result.diagnostics.hasWarnings() || result.diagnostics.hasErrors()) {
        for (const auto& d : result.diagnostics.items()) {
            if (d.code == "C001") {
                result.allSatisfied = false;
                // Promote C001 warnings to errors in the final solution
                result.diagnostics.push(DiagnosticSeverity::Error, "C002",
                    "CoolProp evaluation failed in final solution: " + d.message,
                    "checker");
                break;  // one error is enough to fail
            }
        }
    }

    return result;
}

void writeSolutionCheckReport(const std::string& path, const SolutionCheckResult& result) {
    std::ofstream f(path);
    if (!f.is_open()) return;

    f << "# Solution Verification\n\n";
    f << "| Metric | Value |\n";
    f << "|--------|-------|\n";
    f << "| Total equations | " << result.totalEquations << " |\n";
    f << "| Checked | " << (result.satisfiedCount + result.violatedCount) << " |\n";
    f << "| Satisfied | " << result.satisfiedCount << " |\n";
    f << "| Violated | " << result.violatedCount << " |\n";
    f << "| Skipped | " << result.skippedCount << " |\n";
    f << std::scientific << std::setprecision(4);
    f << "| Max |residual| | " << result.maxResidual << " |\n";
    f << "| Max relative error | " << result.maxRelativeError << " |\n";
    f << "| Result | " << (result.allSatisfied ? "ALL EQUATIONS SATISFIED" :
        std::to_string(result.violatedCount) + " EQUATION(S) VIOLATED") << " |\n";
    f << "\n";

    // Violated equations (if any)
    if (!result.allSatisfied) {
        f << "## Violated Equations\n\n";
        f << "| Eq | Equation | LHS | RHS | |Residual| | Rel Error |\n";
        f << "|---:|----------|----:|----:|----------:|----------:|\n";
        for (const auto& c : result.checks) {
            if (!c.satisfied) {
                f << "| " << c.equationId
                  << " | " << markdownTableCell(c.originalText)
                  << " | " << std::setprecision(10) << c.lhsValue
                  << " | " << c.rhsValue
                  << " | " << std::setprecision(4) << c.residual
                  << " | " << c.relativeError << " |\n";
            }
        }
        f << "\n";
    }

    // Full table
    f << "## All Equations\n\n";
    f << "| | Eq | LHS | RHS | |Residual| | Rel Error | Equation |\n";
    f << "|---|---:|----:|----:|----------:|----------:|----------|\n";
    for (const auto& c : result.checks) {
        f << "| " << (c.satisfied ? "OK" : "**FAIL**")
          << " | " << c.equationId
          << " | " << std::setprecision(8) << c.lhsValue
          << " | " << c.rhsValue
          << " | " << std::setprecision(3) << c.residual
          << " | " << c.relativeError
          << " | " << markdownTableCell(c.originalText) << " |\n";
    }
}

void printSolutionCheckReport(const SolutionCheckResult& result, bool verbose) {
    std::cout << "\n=== Solution Verification ===\n";
    std::cout << "Total equations: " << result.totalEquations << "\n";
    std::cout << "Checked:   " << result.satisfiedCount + result.violatedCount << "\n";
    std::cout << "Satisfied: " << result.satisfiedCount << "\n";
    std::cout << "Violated:  " << result.violatedCount << "\n";
    std::cout << "Skipped:   " << result.skippedCount << "\n";
    std::cout << std::scientific << std::setprecision(4);
    std::cout << "Max |residual|:     " << result.maxResidual << "\n";
    std::cout << "Max relative error: " << result.maxRelativeError << "\n";

    if (result.allSatisfied) {
        std::cout << "Result: ALL EQUATIONS SATISFIED\n";
    } else {
        std::cout << "Result: " << result.violatedCount << " EQUATION(S) VIOLATED\n";
        std::cout << "\nViolated equations:\n";
        std::cout << std::string(80, '-') << "\n";
        for (const auto& c : result.checks) {
            if (!c.satisfied) {
                std::cout << "  Eq " << c.equationId << ": " << c.originalText << "\n";
                std::cout << "    LHS = " << std::setprecision(10) << c.lhsValue
                          << "  RHS = " << c.rhsValue
                          << "  |res| = " << std::setprecision(4) << c.residual
                          << "  rel = " << c.relativeError << "\n";
            }
        }
        std::cout << std::string(80, '-') << "\n";
    }

    if (verbose) {
        std::cout << "\nAll equation checks:\n";
        std::cout << std::string(100, '-') << "\n";
        for (const auto& c : result.checks) {
            std::cout << "  " << (c.satisfied ? "OK  " : "FAIL")
                      << " Eq " << std::setw(3) << c.equationId
                      << ": LHS=" << std::setprecision(8) << std::setw(14) << c.lhsValue
                      << " RHS=" << std::setw(14) << c.rhsValue
                      << " |res|=" << std::setprecision(3) << std::setw(10) << c.residual
                      << " rel=" << std::setw(10) << c.relativeError
                      << "  " << c.originalText << "\n";
        }
        std::cout << std::string(100, '-') << "\n";
    }
}

} // namespace coolsolve
