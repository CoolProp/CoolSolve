#pragma once
/**
 * @file model_inputs.h
 * @brief Detection and source-level rewriting of directly defined model inputs.
 *
 * A model input follows the parametric-table rule (extended to constant-index
 * array elements and string constants): a variable that exactly one statement of
 * the main program sets to a constant (`T_ev = 8`, `P[1] = 1000E3`,
 * `R$ = 'R134a'`), not inside a FUNCTION/PROCEDURE and not in a disabled `$IF`
 * branch. It may appear in other equations, on either side (`pinch = 10` with
 * `pinch = min(dT_su, dT_ex)`, the implicit form of EES).
 *
 * Shared by `/api/v1/parse`, parametric studies, `/api/v1/inputs`, the
 * dashboard data builder, checker, and prompt builder.
 */

#include "coolsolve/ir.h"

#include <optional>
#include <string>
#include <vector>

namespace coolsolve {

/// A directly defined constant input of a model.
struct ModelInput {
    std::string name;                  ///< Exact name from the model (e.g. "T_ev", "T[1]", "R$").
    bool isString = false;             ///< True for string constant inputs (`R$ = 'R134a'`).
    bool isArrayElement = false;       ///< True for constant-index array elements (`T[1] = 50`).
    double numericValue = 0.0;         ///< Numeric value when `isString` is false.
    std::string stringValue;           ///< String value when `isString` is true.
    int sourceLine = 0;                ///< 1-based line number in the model source.
    std::string units;                 ///< Unit string (without outer brackets), if known.
    std::string description;           ///< Inline or preceding comment on the defining equation.
    std::vector<std::string> options;  ///< Candidate string options found in `$IF` / `IF` comparisons.
};

/// One requested input change.
struct InputUpdate {
    std::string name;
    bool isString = false;
    double numericValue = 0.0;
    std::string stringValue;
};

/// One line change produced by `rewriteModelInputs()`.
struct InputRewriteChange {
    std::string name;
    int line = 0;
    std::string oldValue;
    std::string newValue;
};

/// Result of `rewriteModelInputs()`.
struct InputRewriteResult {
    std::string eescode;
    std::vector<InputRewriteChange> changed;
    std::vector<std::string> errors;

    bool ok() const { return errors.empty(); }
};

/**
 * @brief Detect all directly defined inputs of a parsed model.
 *
 * Inspects `ir.getEquations()` (which contains only active main-program
 * equations — never FUNCTION/PROCEDURE bodies or disabled `$IF` branches).
 * Optionally scans `sourceCode` to extract candidate string options from
 * `$IF` / `IF(...)` comparisons and `[unit]` annotations on defining lines.
 * With the source, an array element is an input only if its constant can be
 * rewritten on its line (not one defined by a `DUPLICATE` loop).
 *
 * @param ir          Intermediate representation of the model.
 * @param sourceCode  Optional original `.eescode` source text.
 * @return Inputs ordered by source line (then name).
 */
std::vector<ModelInput> findModelInputs(const IR& ir, const std::string& sourceCode = "");

/**
 * @brief Look up a single input by name (case-insensitive, EES folding).
 */
const ModelInput* findModelInputByName(const std::vector<ModelInput>& inputs, const std::string& name);

/**
 * @brief Explain why a variable present in `ir` is not a model input.
 *
 * Used by the dashboard checker and input validation to produce actionable
 * error messages (e.g. `N = 3000/60` → suggest writing a constant).
 */
std::string explainNotModelInput(const IR& ir, const std::string& name);

/**
 * @brief Rewrite one or more directly defined inputs in `.eescode` source text.
 *
 * Every update is checked against `findModelInputs(ir)` before rewriting:
 * unknown variables, non-inputs, type mismatches (number vs string), non-finite
 * numbers, and strings containing quotes or newlines are rejected with clear
 * errors in `InputRewriteResult::errors`.
 *
 * Only the line of each input is rewritten (`ModelInput::sourceLine`), never the
 * same text in a comment, a FUNCTION body or a disabled `$IF` branch. Preserves
 * indentation, variable-name casing, `[unit]` annotations, inline comments, and
 * other statements on the same line. On any error the source is returned unchanged.
 */
InputRewriteResult rewriteModelInputs(const std::string& source,
                                      const IR& ir,
                                      const std::vector<InputUpdate>& updates);

/**
 * @brief Strip surrounding brackets from a unit string (`"[°C]"` → `"°C"`).
 */
std::string cleanUnitString(const std::string& raw);

/**
 * @brief Infer the CoolSolve model unit for a `VariableInfo` (from explicit
 *        `units`, `inferredProperty`, or an inline `[unit]` annotation).
 */
std::string resolveVariableUnit(const VariableInfo& info, const std::string& fallbackLineOrComment = "");

}  // namespace coolsolve
