#pragma once

#include "ast.h"
#include "builtin_procedures.h"
#include "ir.h"
#include "lookup_table.h"
#include "structural_analysis.h"
#include "autodiff_node.h"
#include "units.h"
#include "diagnostic.h"
#include <atomic>
#include <map>
#include <memory>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <vector>
#include <functional>

namespace coolsolve {

// ============================================================================
// Profiling API
// ============================================================================
void resetProfilingStats();
void resetCoolPropUnitHints();
std::string getProfilingStatsString();

/**
 * @brief Time every block evaluation for the profile (the block evaluation time of `profiling.md`, debug mode).
 *
 * Off by default: two clock reads per evaluation cost about 3% of a run made of explicit blocks. The count of
 * the evaluations is kept either way. The CLI turns it on with `-d`, the GUI server for a solve with tracing.
 */
void setBlockEvaluationTiming(bool on);

/// In the message of an evaluation ended by an EvaluationGuard; isFatalEvaluationError knows it.
inline constexpr const char* kEvaluationInterrupted = "the evaluation is interrupted";

/**
 * @brief While it lives, the evaluations of this thread end with an exception as soon as \p stop says so.
 *
 * \p stop is asked before each property call and at each turn of a loop of a user function. One evaluation of a block can last
 * for a minute (a mixture, a long function): a solver that looks at the clock between two of them only stops too late.
 */
class EvaluationGuard {
public:
    explicit EvaluationGuard(std::function<bool()> stop);
    ~EvaluationGuard();
    EvaluationGuard(const EvaluationGuard&) = delete;
    EvaluationGuard& operator=(const EvaluationGuard&) = delete;
private:
    std::function<bool()> stop_;
    const EvaluationGuard* outer_;   ///< the one that it replaces
    friend void endInterruptedEvaluation();
};

/**
 * @brief Perform a one-time CoolProp warmup call and return its duration.
 *
 * This triggers CoolProp's internal initialization (fluid list loading, etc.)
 * so that subsequent property evaluations are not penalized by the first-call
 * overhead. The warmup is safe to call multiple times; only the first call
 * performs work and records timing.
 *
 * @return Warmup duration in milliseconds (0.0 if already initialized or on failure).
 */
double warmupCoolProp();

/**
 * @brief True if the model calls CoolProp: a property function (enthalpy, humrat, phase$, ...) or
 *        CALL psychprops, in an equation or in a FUNCTION / PROCEDURE that an equation can reach.
 *
 * A model without such a call never loads the CoolProp fluid library, so it does not need warmupCoolProp.
 */
bool callsPropertyFunctions(const IR& ir);

// ============================================================================
// CoolProp Configuration API
// ============================================================================
/// Apply CoolProp global configuration settings (call before any CoolProp calls)
void applyCoolPropConfig(const struct CoolPropConfig& config);

// ============================================================================
// Variable values and routine tables
// ============================================================================

/// Values of the numeric variables by name. EES names are case-insensitive, and so is the lookup.
using VariableValues = std::map<std::string, double, CaseInsensitiveLess>;
/// Values of the string variables by name (case-insensitive).
using StringValues = std::map<std::string, std::string, CaseInsensitiveLess>;
/// The FUNCTIONs of a model by name (case-insensitive).
using FunctionTable = std::map<std::string, FunctionDefinition, CaseInsensitiveLess>;
/// The PROCEDUREs of a model by name (case-insensitive).
using ProcedureTable = std::map<std::string, ProcedureDefinition, CaseInsensitiveLess>;

// ============================================================================
// Evaluation Result
// ============================================================================

/**
 * @brief Result of evaluating a block of equations.
 * 
 * Contains:
 * - residuals: F(x) values for each equation (should be zero at solution)
 * - jacobian: The Jacobian matrix J[i][j] = dF_i / dx_j
 */
struct EvaluationResult {
    std::vector<double> residuals;           // F(x) for each equation
    std::vector<std::vector<double>> jacobian;  // J[eq][var] = dF_eq/dx_var
    /// Scale S of each residual, filled only when the Jacobian is computed: S = A + B with A the sum of the
    /// magnitudes of the terms of the equation (the leaves of the +/- chains of both sides) and
    /// B = sum_j |dF/dx_j * x_j|. A residual much smaller than S is at the rounding level of the equation:
    /// the solvers weight their convergence tests with it (`weightedResidualNorm`, solver_common.h).
    std::vector<double> scale;
    std::vector<std::string> warnings;       // Any warnings during evaluation
    /// Values of the string variables that a CALL of the block set or that an equation `X$ = ...` of the
    /// block assigns (name -> value): a string is not an unknown of the numeric system, so this is the
    /// only way it leaves the evaluation.
    std::map<std::string, std::string> stringOutputs;
    
    size_t numEquations() const { return residuals.size(); }
    size_t numVariables() const { return jacobian.empty() ? 0 : jacobian[0].size(); }
};

// ============================================================================
// CoolProp Backend Configuration
// ============================================================================

/**
 * @brief Configuration for CoolProp backend selection.
 * 
 * Allows switching between:
 * - Full EOS: "HEOS" (default, most accurate)
 * - Interpolation: "BICUBIC&HEOS" or "TTSE&HEOS" (faster, less accurate)
 */
struct CoolPropConfig {
    std::string backend = "HEOS";  // Default to full Helmholtz EOS
    bool cacheEnabled = true;       // Keep the CoolProp state of a fluid from one property call to the next
    bool enableSuperancillaries = true;  // Enable CoolProp superancillary functions for the VLE of pure fluids
    /// CoolProp's CHEBYSHEV_DENSITY_SOLVER: the all-roots density solver of the (T,P) flash of the mixtures (the default
    /// of CoolProp 8.1; false: the solvers of CoolProp 8.0)
    bool chebyshevDensitySolver = true;
    /// CoolProp's INCOMP_PREFER_CHEBYSHEV_CALORIC: density, cp, h, s of the incompressibles from their Chebyshev fits (the
    /// default of CoolProp 8.1; false: the classic polynomial fits of CoolProp 8.0)
    bool incompChebyshevCaloric = true;
    
    // Low-level API: use AbstractState instead of PropsSI
    // When true, property evaluations go through cached AbstractState objects,
    // eliminating string parsing and fluid lookup overhead on every call.
    // When false, falls back to the high-level PropsSI interface (zero overhead).
    bool useAbstractState = true;
    
    // Analytical derivatives: use CoolProp's first_partial_deriv() instead of FD
    // Requires useAbstractState=true. When true, each property evaluation uses
    // exact analytical derivatives (1 call instead of 5). When false, central
    // finite differences are used (the legacy behaviour; zero overhead).
    bool enableAnalyticalDerivatives = true;
    
    // Factory function string for creating AbstractState
    std::string getBackendString() const {
        return backend;
    }
    
    // Unit system configuration
    UnitSystem units;
};

/// A CoolPropConfig with the default settings, for the evaluators built without one (it lives as long as the program).
const CoolPropConfig& defaultCoolPropConfig();

// ============================================================================
// Input Clamping Log
// ============================================================================

/**
 * @brief Where the property calls note that they limited one of their inputs (CS-BUG-INPUT-CLAMP).
 *
 * A property call limits an input that depends on the unknowns of its block (an unphysical Newton trial
 * point: a negative pressure, a temperature below the fluid's minimum) to a lower bound. An input that
 * does not depend on them is never limited. A clamp that is still active at the converged point means
 * that the solution does not satisfy the equation, which `SystemEvaluator::checkInputClamps` reports.
 */
struct InputClampLog {
    bool fired = false;                          ///< an input was limited
    std::vector<std::string>* report = nullptr;  ///< when given, one message per limited input (call, value, bound)
};

// ============================================================================
// Expression Evaluator
// ============================================================================

/**
 * @brief What a block resolves once about the expressions of its equations, so that an evaluation does not
 *        look names up (BlockEvaluator; docs/solver_roadmap.md §6.1, step 5). Keyed by the AST nodes of the
 *        equations: the nodes of the bodies of the user routines are not in it.
 */
struct ExpressionBindings {
    /// The slot of each variable reference: its value is the entry of that index in the values given with
    /// ExpressionEvaluator::setBindings. A reference without a slot is looked up by its name.
    std::unordered_map<const Variable*, size_t> slotOf;
    /// The calls that evaluateFunctionCall hands to evaluateStandardFunction whatever the values (exp, max, IF, ...):
    /// they skip the search of the user routines, property, string and lookup functions.
    std::unordered_set<const FunctionCall*> standardCalls;
};

/**
 * @brief Evaluates AST expressions with automatic differentiation.
 * 
 * This class traverses the expression tree and computes both values and 
 * gradients using forward-mode automatic differentiation.
 */
class ExpressionEvaluator {
public:
    /**
     * @brief Deepest nesting of FUNCTION / PROCEDURE bodies the evaluator enters (a call of a routine
     *        from within a routine body nests one more level).
     *
     * EES forbids recursion and the parser refuses a call cycle between routines, so a real model nests
     * a handful of levels. The limit only stops a runaway nesting that would overflow the stack (about
     * 3 KB per level) and kill the process: the call that would exceed it raises an evaluation error.
     */
    static constexpr int kMaxRoutineCallDepth = 200;

    /**
     * @param numVariables Size of the gradients
     * @param config Referenced, not copied: it must outlive the evaluator (and the body evaluators it makes)
     */
    ExpressionEvaluator(size_t numVariables, const CoolPropConfig& config = defaultCoolPropConfig());
    ExpressionEvaluator(size_t numVariables, CoolPropConfig&& config) = delete;   ///< no temporary configuration
    
    /**
     * @brief Set the value of a variable for evaluation.
     * @param name Variable name
     * @param value ADValue containing value and gradient
     */
    void setVariable(const std::string& name, const ADValue& value);
    
    /**
     * @brief Set the value of a string variable.
     * @param name Variable name
     * @param value String value
     */
    void setStringVariable(const std::string& name, const std::string& value);
    
    /**
     * @brief Get the current value of a variable.
     * @param name Variable name
     * @return The ADValue for this variable
     */
    ADValue getVariable(const std::string& name) const;
    
    /**
     * @brief Get the list of variables that were not found and used a default value.
     */
    const std::set<std::string, CaseInsensitiveLess>& getMissingVariables() const { return missingVariables_; }
    
    /**
     * @brief Clear the list of missing variables.
     */
    void clearMissingVariables() { missingVariables_.clear(); }
    
    /**
     * @brief Get the current value of a string variable.
     * @param name Variable name
     * @return The string value
     */
    std::string getStringVariable(const std::string& name) const;
    
    /**
     * @brief Check if a variable is set.
     */
    bool hasVariable(const std::string& name) const;
    
    /**
     * @brief Check if a string variable is set.
     */
    bool hasStringVariable(const std::string& name) const;
    
    /**
     * @brief Evaluate an expression tree.
     * @param expr The expression to evaluate
     * @return ADValue with computed value and gradient
     */
    ADValue evaluate(const ExprPtr& expr);

    /**
     * @brief Evaluate an expression like `evaluate`, and add to \p termSum the magnitude of each term of the
     *        sum it is: the leaves of the chain of `+`, `-` and unary minus at its root (a product, a
     *        function call or a property call is one term). The value is that of `evaluate`, bit for bit.
     */
    ADValue evaluateTerms(const ExprPtr& expr, double& termSum);
    
    /**
     * @brief Evaluate a string expression (literal, variable or string function: STRING$, PHASE$, LOOKUP$, UPPERCASE$, LOWERCASE$).
     */
    std::string evaluateString(const ExprPtr& expr);
    
    /**
     * @brief Clear all variable values (but keep configuration).
     */
    void clear();
    
    /**
     * @brief Register a user-defined function.
     */
    void registerFunction(const FunctionDefinition& func);
    
    /**
     * @brief Register a user-defined procedure.
     */
    void registerProcedure(const ProcedureDefinition& proc);

    /**
     * @brief Use the routine tables \p functions and \p procedures, by reference: they are not copied
     *        and must outlive the evaluator (and the bodies it evaluates). A later registerFunction or
     *        registerProcedure copies them first.
     */
    void setRoutines(const FunctionTable* functions, const ProcedureTable* procedures) {
        sharedFunctions_ = functions;
        sharedProcedures_ = procedures;
    }

    /**
     * @brief Read the variables this evaluator does not hold from \p numbers and \p strings, by reference
     *        (null: none). They are looked up when an expression reads them, after the variables set with
     *        setVariable / setStringVariable and before the built-in constants; the maps must outlive the
     *        evaluator. The bodies of the user routines do not see them (their variables are local).
     */
    void setExternalValues(const VariableValues* numbers, const StringValues* strings) {
        externalNumbers_ = numbers;
        externalStrings_ = strings;
    }

    /**
     * @brief Use what a block resolved about its expressions (\p bindings, null: nothing), and the values of
     *        its slots (\p slotValues, indexed by ExpressionBindings::slotOf; null: every variable is looked up
     *        by name). Both are referenced and must outlive the evaluations; the body evaluators of the user
     *        routines do not inherit them.
     */
    void setBindings(const ExpressionBindings* bindings, const ADValue* slotValues) {
        bindings_ = bindings;
        slotValues_ = slotValues;
    }

    /**
     * @brief Resolve a variable name, including evaluating indices for array access.
     */
    std::string resolveVariableName(const Variable& var);
    
    /**
     * @brief Evaluate a procedure call.
     */
    void evaluateProcedureCall(const ProcedureCall& call);
    
    /**
     * @brief Get the number of variables this evaluator is configured for.
     */
    size_t getNumVariables() const { return numVariables_; }
    
    /**
     * @brief Set residual-only mode (skip CoolProp derivative computations).
     */
    void setResidualOnly(bool residualOnly) { residualOnly_ = residualOnly; }
    bool isResidualOnly() const { return residualOnly_; }
    
    void setDiagnostics(DiagnosticCollector* diag) { diagnostics_ = diag; }

    /**
     * @brief Where the `CALL WARNING` statements executed by this evaluator (and by the bodies of the
     *        routines it calls) put their warnings; null (the default) makes them no-ops.
     *
     * A warning is meaningful only at the solution, not at every Newton iterate, so only the evaluation
     * of a block at its solution gives a sink (`SystemEvaluator::reportCallWarnings`): the evaluations
     * of the iterations skip the statement without even formatting its message.
     */
    void setCallWarningSink(std::vector<Diagnostic>* sink) { callWarningSink_ = sink; }

    /**
     * @brief When true, the property calls check their inputs for common unit mistakes (warning `C002`,
     *        `checkThermoInputValueHint`); false (the default) checks nothing.
     *
     * Like `CALL WARNING`, a unit hint describes a value of the model, not a Newton iterate: only the
     * evaluation of a block at its solution turns it on (`SystemEvaluator::reportCallWarnings`), once per run.
     */
    void setUnitHints(bool on) { unitHints_ = on; }

    /** @brief Provide access to lookup tables for INTERPOLATE / LOOKUP calls. */
    void setLookupTableStore(const LookupTableStore* store) { lookupTableStore_ = store; }
    const LookupTableStore* getLookupTableStore() const { return lookupTableStore_; }

    /// When true, skip input clamping (the quality, and the lower bounds of pressure, temperature and
    /// density of the property calls). Used for the final solution verification.
    void setDisableClamping(bool disable) { disableClamping_ = disable; }
    bool isClampingDisabled() const { return disableClamping_; }

    /// Where the property calls note the inputs they limit (see InputClampLog); null (the default) notes nothing.
    void setInputClampLog(InputClampLog* log) { clampLog_ = log; }
    
private:
    size_t numVariables_;
    bool residualOnly_ = false;
    bool disableClamping_ = false;
    DiagnosticCollector* diagnostics_ = nullptr;
    std::vector<Diagnostic>* callWarningSink_ = nullptr;   ///< see setCallWarningSink
    bool unitHints_ = false;                               ///< see setUnitHints
    InputClampLog* clampLog_ = nullptr;                    ///< see setInputClampLog
    const LookupTableStore* lookupTableStore_ = nullptr;
    /// "FUNCTION 'name'" / "PROCEDURE 'name'" when this evaluator runs the body of a user routine
    /// (empty in the main program); only used to say where a lookup error comes from.
    std::string routine_;
    /// The name of that routine (empty in the main program): the YYY of the generic messages of
    /// CALL WARNING and CALL ERROR.
    std::string routineName_;
    /// Number of routine bodies entered to reach this evaluator (0 for the main program); see kMaxRoutineCallDepth.
    int callDepth_ = 0;
    std::map<std::string, ADValue, CaseInsensitiveLess> variables_;
    std::map<std::string, std::string, CaseInsensitiveLess> stringVariables_;
    FunctionTable userFunctions_;
    ProcedureTable userProcedures_;
    const FunctionTable* sharedFunctions_ = nullptr;     ///< see setRoutines; used instead of userFunctions_
    const ProcedureTable* sharedProcedures_ = nullptr;   ///< see setRoutines; used instead of userProcedures_
    const VariableValues* externalNumbers_ = nullptr;    ///< see setExternalValues
    const StringValues* externalStrings_ = nullptr;      ///< see setExternalValues
    const ExpressionBindings* bindings_ = nullptr;       ///< see setBindings
    const ADValue* slotValues_ = nullptr;                ///< see setBindings
    mutable std::set<std::string, CaseInsensitiveLess> missingVariables_;
    const CoolPropConfig* coolpropConfig_;               ///< referenced, see the constructor

    /// The routine tables in use: the shared ones (setRoutines), else those of registerFunction / registerProcedure.
    const FunctionTable& functions() const { return sharedFunctions_ ? *sharedFunctions_ : userFunctions_; }
    const ProcedureTable& procedures() const { return sharedProcedures_ ? *sharedProcedures_ : userProcedures_; }

    // Helper methods for evaluating different expression types
    ADValue evaluateNumber(const NumberLiteral& num);
    ADValue evaluateVariable(const Variable& var);
    ADValue evaluateUnaryOp(const UnaryOp& op);
    ADValue evaluateBinaryOp(const BinaryOp& op);
    ADValue evaluateFunctionCall(const FunctionCall& func);
    
    // User-defined function evaluation
    ADValue evaluateUserFunction(const FunctionDefinition& func, const FunctionCall& call);

    /**
     * @brief The text of a `CALL WARNING` / `CALL ERROR` (EES help, WARNING and ERROR procedures).
     *
     * The call is `(message, value)`, `(message)` or `(value)`; the message is a string constant,
     * variable or function, the value a number (or, with `XXX$`, a string). The characters `XXX` of the
     * message, with the display format that may follow (`XXXA1`, `XXXF1`, `XXXE4`, see `eesFormatNumber`),
     * are replaced by the value. Without a message EES writes a generic text naming the routine. A message
     * that has no `XXX` but a value gets the value appended in brackets, so that it is not lost.
     * @param isError  true for CALL ERROR (its generic text), false for CALL WARNING.
     */
    std::string userMessage(const ProcedureCall& call, bool isError);

    /// Evaluator for the body of the user routine `kind` (FUNCTION / PROCEDURE) `name` called from
    /// here. Variables are local to a body (only the arguments cross the boundary); what it
    /// inherits is the context every expression needs: the user routines and the lookup tables.
    /// Throws when the body would nest deeper than kMaxRoutineCallDepth.
    ExpressionEvaluator makeBodyEvaluator(const char* kind, const std::string& name) const;
    
    // CoolProp function evaluation
    ADValue evaluateCoolPropFunction(const FunctionCall& func);

    // A property of the humid air AirH2O at the state of three inputs, with its derivatives: the property functions
    // and CALL psychprops both evaluate it here (see its definition). Throws when CoolProp has no value.
    ADValue evaluateHumidAirProperty(const std::string& funcName, const std::string& label, const std::string& fluidName,
                                     const std::map<std::string, ADValue>& inputs);
    /// The built-in procedure CALL psychprops (positional or named inputs; EES help `hs786.htm`).
    void evaluatePsychpropsCall(const ProcedureCall& call);
    /// The built-in procedure CALL NASA(Species$, T : cp, h, s): the molar specific heat, enthalpy and entropy of a species of
    /// the NASA-Glenn data (src/nasa_glenn.cpp), in the units of the model, with their derivatives with respect to T.
    void evaluateNasaCall(const ProcedureCall& call);
    /// The built-in procedure CALL CHEM_EQUIL(P, T, A\\O, C\\O, H\\O, N\\O : x_H2, ..., x_Ar): the equilibrium mole fractions of the 14
    /// species of src/chem_equil.cpp, in the units of the model, with exact derivatives with respect to the six inputs.
    void evaluateChemEquilCall(const ProcedureCall& call);
    /// Checks the outputs of a call of the built-in procedure `proc` (builtin_procedures.h): at least one, not more than the
    /// procedure has, and the positions the parser recorded (`ProcedureCall::outputSlots`) exist. The position of output `i`
    /// is then `call.outputSlots[i]`, or `i` when the outputs are the first ones in order (`outputSlotOf`).
    static void checkPositionedOutputs(const ProcedureCall& call, const PositionedOutputs& proc);
    static int outputSlotOf(const ProcedureCall& call, size_t i) {
        return call.outputSlots.empty() ? static_cast<int>(i) : call.outputSlots[i];
    }

    // The EES ammonia-water mixture NH3H2O (src/evaluator_nh3h2o.cpp): its property functions, called from
    // evaluateCoolPropFunction with the named inputs already evaluated, and the procedure CALL NH3H2O.
    ADValue evaluateAmmoniaWaterFunction(const FunctionCall& func, const std::string& funcName,
                                         std::map<std::string, ADValue>& inputs);
    void evaluateAmmoniaWaterCall(const ProcedureCall& call);

    // Lookup table function evaluation (INTERPOLATE, LOOKUP, LOOKUP$ROW, etc.)
    ADValue evaluateLookupFunction(const FunctionCall& func);

    /// The columns and input values of an interpolation written in the EES form.
    struct EesInterpolation {
        const LookupTable* table = nullptr;
        std::vector<size_t> inputCols;       ///< 1-based input columns, in the order of the call
        std::vector<ADValue> inputValues;    ///< the value of each input column (with its derivatives)
        size_t outputCol = 0;                ///< 1-based column returned
    };

    /**
     * @brief Read the EES form of INTERPOLATE / INTERPOLATE2: the table, `nCols` columns, then one
     * named argument `Col=value` per input column (`nCols - 1` of them).
     *
     * `INTERPOLATE('t', 'Col1', 'Col2', Col2=v)` returns Col1 where Col2 = v; the column of the call
     * that no named argument names is the one returned. Names are matched to the columns without regard
     * to case. Throws (naming the function, the table and the columns) when the call has another shape.
     */
    EesInterpolation resolveEesInterpolation(const FunctionCall& func, size_t nCols);

    /// LOOKUP$('table', row, col): the text of a cell (a string-valued function, see evaluateString).
    /// The row is rounded to the nearest integer; the column is a name or a number.
    std::string evaluateLookupString(const FunctionCall& func);

    /// The table `tableName` for the lookup function `func`; an error (and a diagnostic) if there is none.
    const LookupTable& lookupTableFor(const FunctionCall& func, const std::string& tableName);

    /// The default table of the nameless form `LOOKUP(row, col)`: the table `lookup_1` (the EES name of its first
    /// Lookup table, companion file `<model>-lookup_1.csv`), else the only table of the model. An error (and a
    /// diagnostic) if there is none, or if there are several and none is `lookup_1`.
    const LookupTable& defaultLookupTable(const FunctionCall& func);

    /// The 1-based column given by argument `argIdx` of the lookup function `func`: a name or a number
    /// (0 when the number is not positive).
    size_t lookupColumnOf(const FunctionCall& func, const LookupTable& tbl, size_t argIdx);

    /// `lookupColumnOf` for a function that reads cells (LOOKUP$, LOOKUP$ROW): the column must be one of the
    /// table, otherwise an error that names the table.
    size_t lookupCellColumnOf(const FunctionCall& func, const LookupTable& tbl, size_t argIdx);

    /// " (in FUNCTION 'f')" inside a body, empty in the main program: where a lookup error comes from.
    std::string lookupWhere() const;

    /// The fluid named by the first argument of a property function: a string literal, a string variable,
    /// an unquoted name (`Water`) or a string function such as LOOKUP$('table', i, 1). Empty if `arg` is none of these.
    std::string fluidNameOf(const ExprPtr& arg);
};

// ============================================================================
// Block Evaluator
// ============================================================================

/**
 * @brief Evaluates a block of equations and computes residuals and Jacobian.
 * 
 * A Block is a set of equations that must be solved simultaneously (an algebraic loop).
 * The BlockEvaluator:
 * 1. Takes the current state vector x
 * 2. Computes residuals F(x) = LHS - RHS for each equation
 * 3. Computes the Jacobian matrix J = dF/dx using forward-mode AD
 */
class BlockEvaluator {
public:
    /**
     * @brief Construct a block evaluator.
     * @param block The block definition from structural analysis
     * @param ir The IR containing equations and variable info
     * @param config CoolProp configuration
     */
    BlockEvaluator(const Block& block, const IR& ir, 
                   const CoolPropConfig& config = CoolPropConfig());
    
    /**
     * @brief Evaluate the block at the given state.
     * @param x Values for the block's variables (in order of block.variables)
     * @param externalVars Values of the other variables, read by reference (not copied): typically the whole
     *        state of the SystemEvaluator. A block variable takes its value from \p x, whether or not the map
     *        holds it too.
     * @param externalStringVars Values of the string variables, read by reference
     * @return Residuals and Jacobian
     */
    /**
     * @param computeJacobian When false, skip derivative computation
     *        (saves CoolProp calls during line search; residuals only). For an explicit assignment
     *        (isExplicitAssignment) no gradient is carried at all.
     * @param callWarnings When given, the `CALL WARNING` statements executed by the evaluation push their
     *        warnings (code `W001`) there; when null they do nothing (the case of every iteration).
     * @param clampReport When given, receives one message for each property-call input that the evaluation
     *        limited (see InputClampLog); when null nothing is described (the case of every iteration).
     */
    EvaluationResult evaluate(const std::vector<double>& x,
                              const VariableValues& externalVars = {},
                              const StringValues& externalStringVars = {},
                              bool computeJacobian = true,
                              std::vector<Diagnostic>* callWarnings = nullptr,
                              std::vector<std::string>* clampReport = nullptr);

    /**
     * @brief True, once, if an evaluation of the block limited a property-call input since the last call
     *        (the flag is cleared). Only an input that depends on the unknowns of the block is limited.
     */
    bool takeInputClamped() {
        // A plain load first: the flag is nearly always clear, and the exchange is a locked instruction
        return inputClamped_->load(std::memory_order_relaxed) && inputClamped_->exchange(false, std::memory_order_relaxed);
    }
    
    /**
     * @brief Get the variable names in this block.
     */
    const std::vector<std::string>& getVariables() const { return variables_; }
    
    /**
     * @brief Get the equation IDs in this block.
     */
    const std::vector<int>& getEquationIds() const { return equationIds_; }
    
    /**
     * @brief Get the number of equations/variables in this block.
     */
    size_t size() const { return variables_.size(); }
    
    /**
     * @brief Check if this block is explicit (can be solved directly).
     */
    bool isExplicit() const { return equationIds_.size() == 1; }

    /**
     * @brief True for a block of one equation `x = expr` whose left-hand side is its variable x and whose
     *        right-hand side does not contain x: x is the value of the right-hand side (Solver::tryExplicitSolve).
     *
     * Its residual depends on x only through the left-hand side, so an evaluation without the Jacobian
     * carries no gradient: the values, the clamping of the property inputs (which looks at the dependence on
     * x) and the messages are those of an evaluation with gradients.
     */
    bool isExplicitAssignment() const { return explicitAssignment_; }

    /**
     * @brief Register a user-defined function for this block (a call of that name is no standard function).
     */
    void registerFunction(const FunctionDefinition& func);
    
    /**
     * @brief Register a user-defined procedure for this block (a call of that name is no standard function).
     */
    void registerProcedure(const ProcedureDefinition& proc);

    /**
     * @brief Find once the entries of \p state that hold the variables the block reads and does not own: an
     *        evaluation given this very map reads them through these entries, without a lookup by name.
     *
     * The entries stay valid while no entry of \p state is erased (SystemEvaluator never erases one) and while
     * the map lives: the SystemEvaluator that owns the block binds it to its own state. Any other map given to
     * `evaluate` (the copy of a parallel multi-start) is read by name. Does nothing for a block whose variable
     * references cannot all be bound to slots, or when \p state lacks one of the variables.
     */
    void bindState(const VariableValues& state);
    
    void setDiagnostics(DiagnosticCollector* diag) { diagnostics_ = diag; }

    /** @brief Provide lookup table access for INTERPOLATE / LOOKUP calls. */
    void setLookupTableStore(const LookupTableStore* store) { lookupTableStore_ = store; }

    /**
     * @brief True if the block sets a string (`EvaluationResult::stringOutputs`): a CALL of the block has a
     *        string output, or one of its equations is a string assignment `X$ = ...` (isStringAssignment).
     */
    bool hasStringCallOutputs() const { return hasStringCallOutputs_; }

    /**
     * @brief True if an equation of this block calls a routine that may execute `CALL WARNING`
     *        (see `markCallWarnings`); false for every block of a model without that call.
     */
    bool mayCallWarning() const { return mayCallWarning_; }

    /**
     * @brief Record whether the equations of this block call one of `routines`, the FUNCTIONs and
     *        PROCEDUREs whose body can reach a `CALL WARNING` (directly or through other routines).
     */
    void markCallWarnings(const std::set<std::string, CaseInsensitiveLess>& routines);

    /**
     * @brief Record whether the equations of this block call one of `names`, the property functions and
     *        the routines that reach one: only such a block has unit hints to check (`unitHintsPending`).
     */
    void markPropertyCalls(const std::set<std::string, CaseInsensitiveLess>& names);

    /// True for a block with property calls until its unit hints have been checked at a solution (once per
    /// run: the INTEGRAL march, which solves the block at every step, checks them at its first point only).
    bool unitHintsPending() const { return unitHintsPending_; }
    void markUnitHintsChecked() { unitHintsPending_ = false; }
    
private:
    /// True if an equation of the block calls one of `names` (a CALL included).
    bool callsAnyOf(const std::set<std::string, CaseInsensitiveLess>& names) const;

    /// Fill bindings_ and slotsUsable_ from the equations (constructor); \p setsStrings: the block assigns strings.
    void resolveBindings(bool setsStrings);

    bool hasStringCallOutputs_ = false;
    bool explicitAssignment_ = false;   ///< see isExplicitAssignment
    bool mayCallWarning_ = false;
    bool unitHintsPending_ = false;
    /// Set by `evaluate` when it limited a property-call input; an atomic because the multi-start
    /// candidates evaluate the same block from several threads. Shared so that the evaluator stays copyable.
    std::shared_ptr<std::atomic<bool>> inputClamped_ = std::make_shared<std::atomic<bool>>(false);
    /// Order in which `evaluate` visits the equations when the block sets a string: the equations that set
    /// one first, so that every equation of the block finds the strings it reads. Empty: the order of
    /// `equations_`. The row of an equation in the residual vector and the Jacobian never changes.
    std::vector<size_t> evalOrder_;
    std::vector<std::string> variables_;
    std::vector<int> equationIds_;
    DiagnosticCollector* diagnostics_ = nullptr;
    const LookupTableStore* lookupTableStore_ = nullptr;
    std::vector<const EquationInfo*> equations_;
    FunctionTable functions_;
    ProcedureTable procedures_;
    CoolPropConfig config_;
    /// The variables the equations of the block refer to that are not its own (EquationInfo::variables): an
    /// evaluation binds them once from the external values; any other name is read there when evaluated.
    std::vector<std::string> externalNames_;
    /// The slots of the variable references (the own variables, then externalNames_) and the standard calls.
    ExpressionBindings bindings_;
    /// Every reference to a variable of the block has a slot: an evaluation fills the slots instead of binding
    /// names (false for a block with a CALL, a string assignment or an array index computed at evaluation).
    bool slotsUsable_ = false;
    const VariableValues* boundState_ = nullptr;   ///< see bindState
    std::vector<const double*> boundEntries_;      ///< the entries of *boundState_ of externalNames_
};

// ============================================================================
// System Evaluator
// ============================================================================

/**
 * @brief Evaluates the complete equation system using the block structure.
 * 
 * The SystemEvaluator orchestrates the solution of all blocks in topological order.
 * For explicit blocks (size 1), it evaluates directly.
 * For algebraic loops, it provides the interface for Newton iteration.
 */
class SystemEvaluator {
public:
    /**
     * @brief Construct a system evaluator.
     * @param ir The IR containing the full equation system
     * @param analysisResult The structural analysis result with blocks
     * @param config CoolProp configuration
     */
    SystemEvaluator(const IR& ir, 
                    const StructuralAnalysisResult& analysisResult,
                    const CoolPropConfig& config = CoolPropConfig());
    /// Not copied: its blocks are bound to its state (BlockEvaluator::bindState).
    SystemEvaluator(const SystemEvaluator&) = delete;
    SystemEvaluator& operator=(const SystemEvaluator&) = delete;
    
    /**
     * @brief Get the number of blocks.
     */
    size_t getNumBlocks() const { return blockEvaluators_.size(); }
    
    /**
     * @brief Get a block evaluator by index.
     */
    const BlockEvaluator& getBlock(size_t index) const { return blockEvaluators_[index]; }
    BlockEvaluator& getBlock(size_t index) { return blockEvaluators_[index]; }
    
    /**
     * @brief Set the current solution state for a variable.
     */
    void setVariableValue(const std::string& name, double value);

    /**
     * @brief Set the value of the variable of block \p blockIndex, a block of one variable: the entry of the
     *        state is found once (initializeFromGuesses), not by name at each call. Same as setVariableValue.
     */
    void setBlockVariableValue(size_t blockIndex, double value);
    
    /**
     * @brief Set the current solution state for a string variable.
     */
    void setStringVariableValue(const std::string& name, const std::string& value);

    /**
     * @brief Store the string variables that the CALLs of a solved block compute.
     *
     * A string is not an unknown of the numeric system, so the solver does not carry it from one
     * block to the next: the CALL that sets it is evaluated once more at the solution and the
     * strings it returns become part of the state (CS-BUG-STRING-CALL-OUT). Does nothing, and
     * costs nothing, for a block without a CALL that has a string output.
     */
    void publishStringOutputs(size_t blockIndex);
    
    /**
     * @brief Get the current solution state for a variable.
     */
    double getVariableValue(const std::string& name) const;
    
    /**
     * @brief Get the current solution state for a string variable.
     */
    std::string getStringVariableValue(const std::string& name) const;
    
    /**
     * @brief Get all current variable values.
     */
    const std::map<std::string, double, CaseInsensitiveLess>& getAllVariables() const { return currentState_; }
    
    /**
     * @brief Get all current string variable values.
     */
    const std::map<std::string, std::string, CaseInsensitiveLess>& getAllStringVariables() const { return currentStringState_; }
    
    /**
     * @brief Initialize all variables with guess values from the IR, then bind the blocks to the state
     *        (BlockEvaluator::bindState, setBlockVariableValue).
     */
    void initializeFromGuesses();

    /** @brief Provide lookup table access to all block evaluators. */
    void setLookupTableStore(const LookupTableStore* store) {
        for (auto& be : blockEvaluators_) be.setLookupTableStore(store);
    }
    
    /**
     * @brief Report the `CALL WARNING` (code `W001`) and the unit hints of the property calls (`C002`)
     *        that hold at the solution of a block.
     *
     * A user warning describes the solution (an input outside the validity range of a correlation), not
     * the Newton iterates that may cross the range on the way: it is raised by one more evaluation of
     * the block at its solution, made after the block converged, and not by the evaluations of the
     * iterations. A warning identical to one already reported (same line, same text) is not repeated.
     * The unit hints (a pressure that looks like bar, ...) are checked in the same evaluation, the first
     * time the block is solved in a run (`BlockEvaluator::unitHintsPending`); they go to the diagnostics
     * of the block. Afterwards a block that cannot reach a `CALL WARNING` (`BlockEvaluator::mayCallWarning`)
     * costs nothing.
     * @param blockIndex The block, solved
     * @param out Receives the warnings
     */
    void reportCallWarnings(size_t blockIndex, DiagnosticCollector& out);

    /**
     * @brief Refuse a solved block whose solution rests on a limited property-call input.
     *
     * The property calls limit an input that depends on the unknowns of its block to a lower bound (a
     * negative pressure, a temperature below the fluid's minimum in CoolProp) so that an unphysical Newton
     * trial point gives a finite residual. If that limit is still active at the solution, the equation is
     * evaluated at a value that is not the solution's, and the final verification would see a different
     * residual. One more evaluation of the block at its solution finds out and throws a
     * `std::runtime_error` that names each call, its input and the bound. Does nothing, and costs nothing,
     * for a block in which no input was ever limited (`BlockEvaluator::takeInputClamped`), that is for
     * nearly every block.
     * @param blockIndex The block, solved
     */
    void checkInputClamps(size_t blockIndex);

    /**
     * @brief Evaluate a specific block with current state.
     * @param blockIndex The block to evaluate
     * @param computeJacobian false: residuals only
     * @param callWarnings Receives the `CALL WARNING` raised by the evaluation, none if null
     * @param clampReport Receives a message for each property-call input the evaluation limited, none if null
     * @return Evaluation result for that block
     */
    EvaluationResult evaluateBlock(size_t blockIndex, bool computeJacobian = true,
                                   std::vector<Diagnostic>* callWarnings = nullptr,
                                   std::vector<std::string>* clampReport = nullptr);
    
private:
    const IR& ir_;
    std::vector<BlockEvaluator> blockEvaluators_;
    std::map<std::string, double, CaseInsensitiveLess> currentState_;
    std::map<std::string, std::string, CaseInsensitiveLess> currentStringState_;
    std::set<std::pair<int, std::string>> reportedCallWarnings_;   ///< (line, message) of the warnings already reported
    CoolPropConfig config_;
    /// The entry of the state of the variable of each block of one variable, null before initializeFromGuesses
    /// or for another block (see setBlockVariableValue).
    std::vector<double*> blockVariableEntries_;
};

// ============================================================================
// Utility Functions
// ============================================================================

/**
 * @brief Compare Jacobian computed by AD with numerical finite differences.
 * 
 * Useful for testing that the AD implementation is correct.
 * 
 * @param evaluator The block evaluator
 * @param x Current state
 * @param externalVars External variable values
 * @param externalStringVars External string variable values
 * @param epsilon Finite difference step size
 * @param verbose If true, prints both Jacobians to stdout for comparison
 * @return Maximum absolute difference between AD and numerical Jacobian
 */
double compareJacobianWithFiniteDifferences(
    BlockEvaluator& evaluator,
    const std::vector<double>& x,
    const VariableValues& externalVars = {},
    const StringValues& externalStringVars = {},
    double epsilon = 1e-7,
    bool verbose = false);

/**
 * @brief Generate a summary report of the evaluation system.
 */
std::string generateEvaluatorReport(const SystemEvaluator& evaluator);

}  // namespace coolsolve
