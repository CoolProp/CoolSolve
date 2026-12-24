#include "coolsolve/model_inputs.h"

#include "coolsolve/constants.h"
#include "coolsolve/ees_string.h"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <iomanip>
#include <map>
#include <regex>
#include <sstream>

namespace coolsolve {

namespace {

/// True if every index of an array variable is a constant integer literal.
bool hasConstantIntegerIndices(const Variable& var) {
    for (const auto& idx : var.indices) {
        if (!idx) return false;
        double v = 0.0;
        if (idx->is<NumberLiteral>()) {
            v = idx->as<NumberLiteral>().value;
        } else if (idx->is<UnaryOp>()) {
            const auto& u = idx->as<UnaryOp>();
            if ((u.op == "-" || u.op == "+") && u.operand && u.operand->is<NumberLiteral>()) {
                v = (u.op == "-") ? -u.operand->as<NumberLiteral>().value
                                  : u.operand->as<NumberLiteral>().value;
            } else {
                return false;
            }
        } else {
            return false;
        }
        if (!std::isfinite(v) || std::floor(v) != v) return false;
    }
    return true;
}

/// Extract a constant numeric value from an expression (`42`, `-3.14`, `+1e5`).
std::optional<double> extractConstantNumber(const ExprPtr& expr) {
    if (!expr) return std::nullopt;
    if (expr->is<NumberLiteral>()) {
        double v = expr->as<NumberLiteral>().value;
        return std::isfinite(v) ? std::optional<double>(v) : std::nullopt;
    }
    if (expr->is<UnaryOp>()) {
        const auto& u = expr->as<UnaryOp>();
        if ((u.op == "-" || u.op == "+") && u.operand && u.operand->is<NumberLiteral>()) {
            double v = u.operand->as<NumberLiteral>().value;
            if (!std::isfinite(v)) return std::nullopt;
            return (u.op == "-") ? -v : v;
        }
    }
    return std::nullopt;
}

/// True if `eq` sets the variable alone on its left side to a number or a string constant.
bool setsConstant(const EquationInfo& eq) {
    return !eq.procedureCall && eq.lhs && eq.lhs->is<Variable>() && eq.rhs &&
           (eq.rhs->is<StringLiteral>() || extractConstantNumber(eq.rhs));
}

std::string trimWhitespace(const std::string& s) {
    size_t b = 0;
    size_t e = s.size();
    while (b < e && std::isspace(static_cast<unsigned char>(s[b]))) ++b;
    while (e > b && std::isspace(static_cast<unsigned char>(s[e - 1]))) --e;
    return s.substr(b, e - b);
}

/// True for bracketed texts that are plainly not units: a numeric range (`0-1`) or a reference (`Ref 2`).
bool isPlainlyNotUnit(const std::string& text) {
    static const std::regex kRange(R"(-?[0-9.]+\s*(-|\.\.|to)\s*-?[0-9.]+)");
    static const std::regex kReference(R"([A-Za-z]+\.? +[0-9]+)");
    return std::regex_match(text, kRange) || std::regex_match(text, kReference);
}

/// Extract the first `[unit]` bracketed annotation from a line or comment, skipping array indices like `T[1]`.
std::string extractBracketUnit(const std::string& text) {
    for (size_t i = 0; i < text.size(); ++i) {
        if (text[i] != '[') continue;
        // Skip array subscripts: `[` directly following an identifier char (no space before `[`).
        if (i > 0) {
            unsigned char prev = static_cast<unsigned char>(text[i - 1]);
            if (std::isalnum(prev) || prev == '_' || prev == '$') continue;
        }
        size_t close = text.find(']', i + 1);
        if (close == std::string::npos) break;
        std::string inside = trimWhitespace(text.substr(i + 1, close - i - 1));
        if (!inside.empty() && inside.size() <= 24) {
            // Skip purely numeric brackets like `[1]`
            bool allDigits = true;
            for (char c : inside) {
                if (!std::isdigit(static_cast<unsigned char>(c)) && c != ',' && c != ' ') {
                    allDigits = false;
                    break;
                }
            }
            if (!allDigits && !isPlainlyNotUnit(inside)) return inside;
        }
    }
    return "";
}

/// Split source text into lines, preserving original line ending style (LF vs CRLF).
struct SourceLines {
    std::vector<std::string> lines;
    std::vector<std::string> endings;  // "\n", "\r\n", or "" for last line without newline
};

SourceLines splitLines(const std::string& source) {
    SourceLines out;
    size_t pos = 0;
    while (pos < source.size()) {
        size_t nl = source.find('\n', pos);
        if (nl == std::string::npos) {
            out.lines.push_back(source.substr(pos));
            out.endings.push_back("");
            break;
        }
        if (nl > pos && source[nl - 1] == '\r') {
            out.lines.push_back(source.substr(pos, nl - 1 - pos));
            out.endings.push_back("\r\n");
        } else {
            out.lines.push_back(source.substr(pos, nl - pos));
            out.endings.push_back("\n");
        }
        pos = nl + 1;
    }
    if (source.empty()) {
        out.lines.push_back("");
        out.endings.push_back("");
    }
    return out;
}

std::string joinLines(const SourceLines& sl) {
    std::string out;
    for (size_t i = 0; i < sl.lines.size(); ++i) {
        out += sl.lines[i];
        out += sl.endings[i];
    }
    return out;
}

std::string formatNumber(double value) {
    if (value == 0.0) return "0";  // avoid "-0"
    std::ostringstream oss;
    oss << std::setprecision(15) << value;
    return oss.str();
}

/// Scan source code for string literals compared to `varName` (e.g. `$IF R$ = 'R1234yf'`, `IF(R$='Water')`).
std::vector<std::string> collectStringOptions(const std::string& sourceCode,
                                              const std::string& varName,
                                              const std::string& currentValue) {
    std::vector<std::string> options;
    auto addUnique = [&](const std::string& opt) {
        if (opt.empty()) return;
        for (const auto& existing : options) {
            if (existing == opt) return;
        }
        options.push_back(opt);
    };
    addUnique(currentValue);
    if (sourceCode.empty()) return options;

    // Scan token-by-token outside curly/double-quote comments for `<varName> = 'literal'` or `'literal' = <varName>`
    // (as well as `<>` comparisons).
    const size_t n = sourceCode.size();
    bool inCurly = false;
    bool inDQuote = false;
    size_t i = 0;
    auto isIdentChar = [](unsigned char c) {
        return std::isalnum(c) || c == '_' || c == '$' || c == '#' || c >= 0x80;
    };

    struct Token {
        enum Kind { Ident, String, Op, Other } kind;
        std::string text;
    };
    std::vector<Token> tokens;
    while (i < n) {
        char c = sourceCode[i];
        if (inCurly) {
            if (c == '}') inCurly = false;
            ++i;
            continue;
        }
        if (inDQuote) {
            if (c == '"') inDQuote = false;
            ++i;
            continue;
        }
        if (c == '{') { inCurly = true; ++i; continue; }
        if (c == '"') { inDQuote = true; ++i; continue; }
        if (c == '/' && i + 1 < n && sourceCode[i + 1] == '/') {
            while (i < n && sourceCode[i] != '\n') ++i;
            continue;
        }
        if (c == '\'') {
            size_t start = ++i;
            while (i < n && sourceCode[i] != '\'' && sourceCode[i] != '\n') ++i;
            if (i < n && sourceCode[i] == '\'') {
                tokens.push_back({Token::String, sourceCode.substr(start, i - start)});
                ++i;
            }
            continue;
        }
        if (std::isspace(static_cast<unsigned char>(c))) {
            ++i;
            continue;
        }
        if (c == '=' || (c == '<' && i + 1 < n && sourceCode[i + 1] == '>')) {
            if (c == '<') {
                tokens.push_back({Token::Op, "<>"});
                i += 2;
            } else {
                tokens.push_back({Token::Op, "="});
                ++i;
            }
            continue;
        }
        if (isIdentChar(static_cast<unsigned char>(c))) {
            size_t start = i;
            while (i < n && isIdentChar(static_cast<unsigned char>(sourceCode[i]))) ++i;
            tokens.push_back({Token::Ident, sourceCode.substr(start, i - start)});
            continue;
        }
        tokens.push_back({Token::Other, std::string(1, c)});
        ++i;
    }

    for (size_t k = 0; k + 2 < tokens.size(); ++k) {
        if (tokens[k + 1].kind != Token::Op) continue;
        if (tokens[k].kind == Token::Ident && tokens[k + 2].kind == Token::String &&
            eesCompareFolded(tokens[k].text, varName) == 0) {
            addUnique(tokens[k + 2].text);
        } else if (tokens[k].kind == Token::String && tokens[k + 2].kind == Token::Ident &&
                   eesCompareFolded(tokens[k + 2].text, varName) == 0) {
            addUnique(tokens[k].text);
        }
    }
    return options;
}

/// Normalize an identifier with optional array subscript by removing inner whitespace (`T[ 1 ]` -> `T[1]`).
std::string compactVarToken(const std::string& raw) {
    std::string out;
    out.reserve(raw.size());
    for (char c : raw) {
        if (!std::isspace(static_cast<unsigned char>(c))) out.push_back(c);
    }
    return out;
}

/// A statement of a source line: `[begin, end)`.
struct Span { size_t begin; size_t end; };

/// Split a line into statements at the `;` outside comments, strings and parentheses.
std::vector<Span> splitStatements(const std::string& line) {
    std::vector<Span> segments;
    bool inSQuote = false, inDQuote = false, inCurly = false;
    int paren = 0;
    size_t segStart = 0;
    for (size_t i = 0; i < line.size(); ++i) {
        char c = line[i];
        if (inCurly) { if (c == '}') inCurly = false; continue; }
        if (inDQuote) { if (c == '"') inDQuote = false; continue; }
        if (inSQuote) { if (c == '\'') inSQuote = false; continue; }
        if (c == '/' && i + 1 < line.size() && line[i + 1] == '/') break;
        if (c == '{') { inCurly = true; continue; }
        if (c == '"') { inDQuote = true; continue; }
        if (c == '\'') { inSQuote = true; continue; }
        if (c == '(') { ++paren; continue; }
        if (c == ')') { if (paren > 0) --paren; continue; }
        if (c == ';' && paren == 0) {
            segments.push_back({segStart, i});
            segStart = i + 1;
        }
    }
    segments.push_back({segStart, line.size()});
    return segments;
}

/// Position just after the `=` of `varName = ...` in the statement `seg`, or npos if it does not assign it.
size_t findAssignment(const std::string& line, const Span& seg, const std::string& varName) {
    size_t p = seg.begin;
    // Skip leading whitespace and leading `{...}` / `"..."` comments
    while (p < seg.end) {
        while (p < seg.end && std::isspace(static_cast<unsigned char>(line[p]))) ++p;
        if (p < seg.end && line[p] == '{') {
            size_t close = line.find('}', p + 1);
            if (close == std::string::npos || close >= seg.end) break;
            p = close + 1;
            continue;
        }
        if (p < seg.end && line[p] == '"') {
            size_t close = line.find('"', p + 1);
            if (close == std::string::npos || close >= seg.end) break;
            p = close + 1;
            continue;
        }
        break;
    }
    if (p >= seg.end) return std::string::npos;

    // Read LHS variable name (including optional `[index]`)
    size_t lhsStart = p;
    while (p < seg.end) {
        char c = line[p];
        if (c == '=' || c == ':' || c == '{' || c == '"' || c == '\'') break;
        if (c == '/' && p + 1 < seg.end && line[p + 1] == '/') break;
        if (std::isspace(static_cast<unsigned char>(c))) {
            // Allow whitespace inside `[ ... ]`, otherwise end of LHS
            break;
        }
        if (c == '[') {
            size_t close = line.find(']', p + 1);
            if (close == std::string::npos || close >= seg.end) break;
            p = close + 1;
            break;
        }
        ++p;
    }
    std::string lhsToken = compactVarToken(line.substr(lhsStart, p - lhsStart));
    if (eesCompareFolded(lhsToken, varName) != 0) return std::string::npos;

    // Skip spaces before `=`
    while (p < seg.end && std::isspace(static_cast<unsigned char>(line[p]))) ++p;
    if (p >= seg.end || line[p] != '=') return std::string::npos;
    // Avoid `==`
    if (p + 1 < seg.end && line[p + 1] == '=') return std::string::npos;
    return p + 1;
}

/// The statement of `text` that assigns `varName`, so that a neighbouring statement does not give its
/// unit; the whole text if none does (a comment, for example).
std::string definingStatement(const std::string& text, const std::string& varName) {
    for (const Span& seg : splitStatements(text)) {
        if (findAssignment(text, seg, varName) != std::string::npos) {
            return text.substr(seg.begin, seg.end - seg.begin);
        }
    }
    return text;
}

/// Try to rewrite `varName = <constant>` inside a single source line.
/// Returns true on success and populates `oldValOut` with the previous RHS literal text.
bool rewriteConstantOnLine(std::string& line,
                           const std::string& varName,
                           bool isString,
                           const std::string& newRhsLiteral,
                           std::string& oldValOut) {
    for (const Span& seg : splitStatements(line)) {
        size_t p = findAssignment(line, seg, varName);
        if (p == std::string::npos) continue;

        // Skip spaces after `=`
        while (p < seg.end && std::isspace(static_cast<unsigned char>(line[p]))) ++p;
        if (p >= seg.end) continue;

        size_t rhsStart = p;
        size_t rhsEnd = rhsStart;
        if (isString) {
            if (line[p] != '\'') continue;
            size_t close = line.find('\'', p + 1);
            if (close == std::string::npos || close >= seg.end) continue;
            rhsEnd = close + 1;
        } else {
            // Optional unary sign
            if (line[p] == '-' || line[p] == '+') {
                ++p;
                while (p < seg.end && std::isspace(static_cast<unsigned char>(line[p]))) ++p;
            }
            bool hasDigits = false;
            while (p < seg.end && std::isdigit(static_cast<unsigned char>(line[p]))) {
                hasDigits = true;
                ++p;
            }
            if (p < seg.end && line[p] == '.') {
                ++p;
                while (p < seg.end && std::isdigit(static_cast<unsigned char>(line[p]))) {
                    hasDigits = true;
                    ++p;
                }
            }
            if (!hasDigits) continue;
            // Optional exponent `[eE][+-]?[0-9]+`
            if (p < seg.end && (line[p] == 'e' || line[p] == 'E')) {
                size_t expPos = p + 1;
                if (expPos < seg.end && (line[expPos] == '+' || line[expPos] == '-')) ++expPos;
                size_t expDigits = expPos;
                while (expDigits < seg.end && std::isdigit(static_cast<unsigned char>(line[expDigits]))) ++expDigits;
                if (expDigits > expPos) p = expDigits;
            }
            rhsEnd = p;
        }

        // Verify nothing operational (like `+`, `*`, `/`, `-`, `^`) immediately follows the constant on this segment
        size_t after = rhsEnd;
        while (after < seg.end && std::isspace(static_cast<unsigned char>(line[after]))) ++after;
        if (after < seg.end) {
            char nextC = line[after];
            bool okTrailer = (nextC == '[' || nextC == '"' || nextC == '{' ||
                              (nextC == '/' && after + 1 < seg.end && line[after + 1] == '/'));
            if (!okTrailer) continue;
        }

        oldValOut = line.substr(rhsStart, rhsEnd - rhsStart);
        line.replace(rhsStart, rhsEnd - rhsStart, newRhsLiteral);
        return true;
    }
    return false;
}

}  // namespace

std::string cleanUnitString(const std::string& raw) {
    std::string s = trimWhitespace(raw);
    if (s.size() >= 2 && s.front() == '[' && s.back() == ']') {
        s = trimWhitespace(s.substr(1, s.size() - 2));
    }
    if (s == "C") return "°C";
    return s;
}

std::string resolveVariableUnit(const VariableInfo& info, const std::string& fallbackLineOrComment) {
    if (!info.units.empty()) {
        return cleanUnitString(info.units);
    }
    if (!info.inferredProperty.empty()) {
        if (info.inferredProperty == "T") return "°C";
        if (info.inferredProperty == "P") return "Pa";
        if (info.inferredProperty == "H") return "J/kg";
        if (info.inferredProperty == "S") return "J/kg-K";
        if (info.inferredProperty == "D") return "kg/m^3";
        if (info.inferredProperty == "Q") return "-";
        if (info.inferredProperty == "VOL") return "m^3/kg";
        if (info.inferredProperty == "V") return "Pa-s";
        if (info.inferredProperty == "C") return "J/kg-K";
        if (info.inferredProperty == "L") return "W/m-K";
    }
    return cleanUnitString(extractBracketUnit(definingStatement(fallbackLineOrComment, info.originalName)));
}

std::vector<ModelInput> findModelInputs(const IR& ir, const std::string& sourceCode) {
    // A variable set to a constant twice has no single line to rewrite. Its other equations do not
    // count: an implicit model imposes a value and also writes the equation that computes it.
    std::map<std::string, int, CaseInsensitiveLess> constantCount;
    for (const auto& eq : ir.getEquations()) {
        if (setsConstant(eq)) constantCount[eq.lhs->as<Variable>().flattenedName()]++;
    }

    SourceLines srcLines;
    const bool hasSource = !sourceCode.empty();
    if (hasSource) srcLines = splitLines(sourceCode);

    std::vector<ModelInput> inputs;
    for (const auto& eq : ir.getEquations()) {
        if (!setsConstant(eq)) continue;
        const auto& var = eq.lhs->as<Variable>();
        if (!var.indices.empty() && !hasConstantIntegerIndices(var)) continue;

        const std::string name = var.flattenedName();
        if (Constants::isConstant(name)) continue;
        if (constantCount[name] > 1) continue;

        bool isStr = false;
        double numVal = 0.0;
        std::string strVal;

        if (eq.rhs->is<StringLiteral>()) {
            if (var.indices.empty() && !var.name.empty() && var.name.back() == '$') {
                isStr = true;
                strVal = eq.rhs->as<StringLiteral>().value;
            } else {
                continue;
            }
        } else {
            numVal = *extractConstantNumber(eq.rhs);
        }

        ModelInput inp;
        inp.name = name;
        inp.isString = isStr;
        inp.isArrayElement = !var.indices.empty();
        inp.numericValue = numVal;
        inp.stringValue = strVal;
        inp.sourceLine = eq.sourceLine;

        std::string sourceLineText;
        if (hasSource && eq.sourceLine >= 1 && static_cast<size_t>(eq.sourceLine) <= srcLines.lines.size()) {
            sourceLineText = srcLines.lines[static_cast<size_t>(eq.sourceLine - 1)];
        }
        if (!eq.inlineComment.empty()) {
            inp.description = trimWhitespace(eq.inlineComment);
        } else if (!eq.precedingComments.empty()) {
            inp.description = trimWhitespace(eq.precedingComments.back());
        }

        // An array element defined by a DUPLICATE loop (`x[i] = 10`) has no constant to rewrite
        std::string probe = sourceLineText, oldValue;
        if (hasSource && inp.isArrayElement && !rewriteConstantOnLine(probe, name, false, "0", oldValue)) {
            continue;
        }

        if (const VariableInfo* vinfo = ir.getVariable(name)) {
            inp.units = resolveVariableUnit(*vinfo, !sourceLineText.empty() ? sourceLineText : inp.description);
        }

        if (isStr) {
            inp.options = collectStringOptions(sourceCode, name, strVal);
        }

        inputs.push_back(std::move(inp));
    }

    std::sort(inputs.begin(), inputs.end(), [](const ModelInput& a, const ModelInput& b) {
        if (a.sourceLine != b.sourceLine) return a.sourceLine < b.sourceLine;
        return eesCompareFolded(a.name, b.name) < 0;
    });
    return inputs;
}

const ModelInput* findModelInputByName(const std::vector<ModelInput>& inputs, const std::string& name) {
    for (const auto& inp : inputs) {
        if (eesCompareFolded(inp.name, name) == 0) return &inp;
    }
    return nullptr;
}

std::string explainNotModelInput(const IR& ir, const std::string& name) {
    if (!ir.getVariable(name)) {
        return name + " is not a variable of the model";
    }
    if (Constants::isConstant(name)) {
        return name + " is a built-in constant, not a model input";
    }

    std::vector<const EquationInfo*> directDefs, constantDefs;
    for (const auto& eq : ir.getEquations()) {
        if (eq.procedureCall || !eq.lhs) continue;
        if (eq.lhs->is<Variable>() && eesCompareFolded(eq.lhs->as<Variable>().flattenedName(), name) == 0) {
            directDefs.push_back(&eq);
            if (setsConstant(eq)) constantDefs.push_back(&eq);
        }
    }

    if (constantDefs.size() > 1) {
        return name + " is set to a constant more than once in the model (lines " +
               std::to_string(constantDefs[0]->sourceLine) + " and " +
               std::to_string(constantDefs[1]->sourceLine) + ")";
    }
    if (!constantDefs.empty()) {
        const EquationInfo* eq = constantDefs[0];
        return name + " is not written as \"" + name + " = constant\" on line " +
               std::to_string(eq->sourceLine) + " (" + eq->originalText +
               "), for example because a DUPLICATE loop defines it, so it cannot be changed";
    }
    if (!directDefs.empty()) {
        const EquationInfo* eq = directDefs[0];
        if (eq->rhsVariables.empty()) {
            return name + " is defined by an expression (" + eq->originalText +
                   ", line " + std::to_string(eq->sourceLine) +
                   ") — write a single constant (e.g. " + name + " = <number>) to make it an input";
        }
        return name + " is computed by an equation (" + eq->originalText +
               ", line " + std::to_string(eq->sourceLine) +
               "), not directly defined as \"" + name + " = constant\"";
    }
    return name + " is not directly defined as \"" + name + " = constant\" in the main program";
}

InputRewriteResult rewriteModelInputs(const std::string& source,
                                      const IR& ir,
                                      const std::vector<InputUpdate>& updates) {
    InputRewriteResult res;
    res.eescode = source;
    if (updates.empty()) return res;

    const auto inputs = findModelInputs(ir, source);
    SourceLines sl = splitLines(source);

    for (const auto& upd : updates) {
        const ModelInput* inp = findModelInputByName(inputs, upd.name);
        if (!inp) {
            res.errors.push_back(explainNotModelInput(ir, upd.name));
            continue;
        }
        if (upd.isString != inp->isString) {
            res.errors.push_back(inp->name + " expects a " +
                                 (inp->isString ? "string" : "number") + " value");
            continue;
        }
        std::string newLiteral;
        if (upd.isString) {
            if (upd.stringValue.find('\'') != std::string::npos ||
                upd.stringValue.find('\n') != std::string::npos ||
                upd.stringValue.find('\r') != std::string::npos) {
                res.errors.push_back(inp->name + ": string value cannot contain quotes or newlines");
                continue;
            }
            newLiteral = "'" + upd.stringValue + "'";
        } else {
            if (!std::isfinite(upd.numericValue)) {
                res.errors.push_back(inp->name + ": numeric value must be finite");
                continue;
            }
            newLiteral = formatNumber(upd.numericValue);
        }

        std::string oldVal;
        const size_t line = static_cast<size_t>(inp->sourceLine);
        if (inp->sourceLine < 1 || line > sl.lines.size() ||
            !rewriteConstantOnLine(sl.lines[line - 1], inp->name, inp->isString, newLiteral, oldVal)) {
            res.errors.push_back("Could not locate assignment line for input " + inp->name);
            continue;
        }

        res.changed.push_back({inp->name, inp->sourceLine, oldVal, newLiteral});
    }

    if (res.errors.empty()) {
        res.eescode = joinLines(sl);
    }
    return res;
}

}  // namespace coolsolve
