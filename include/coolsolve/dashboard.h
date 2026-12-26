#pragma once
/**
 * @file dashboard.h
 * @brief Core C++ services for CoolSolve HTML dashboards: `.sol` loading,
 *        HTML inspection, `coolsolve-dashboard-data/1` data builder, static
 *        checker, standalone single-file exporter, and embedded contract docs.
 *
 * Shared by the CLI (`--dashboard-check`, `--dashboard-export`,
 * `--dashboard-prompt`) and the GUI server (`/api/v1/dashboards/*`,
 * `/api/v1/dashboard-data`, `/library/.../dashboards/...`).
 */

#include "coolsolve/integral/integral_table.h"
#include "coolsolve/ir.h"
#include "coolsolve/model_inputs.h"
#include "coolsolve/parser.h"

#include <ctime>
#include <map>
#include <optional>
#include <set>
#include <string>
#include <vector>

#include <nlohmann/json.hpp>

namespace coolsolve {

// ============================================================================
// Name validation & embedded contract / runtime assets
// ============================================================================

/// True if `name` is a valid dashboard identifier (`[A-Za-z0-9_-]+`, 1..128 chars).
bool isValidDashboardName(const std::string& name);

/// True if `filename` is a flat asset name with an allowed image extension
/// (`.svg`, `.png`, `.jpg`, `.jpeg`, `.webp`) and no path separators or `..`.
bool isValidDashboardAssetName(const std::string& filename);

/// Full text of `docs/dashboards.md` embedded in every build.
std::string dashboardContractDoc();

/// A part of `docs/dashboards.md` written for LLM prompts, between `<!-- NAME:begin -->` and `<!-- NAME:end -->`:
/// "prompt" (the guide: blocks, a complete example), "prompt-dynamic" (integral models), "prompt-reference" (the full
/// contract, for coding agents). Empty when there is none.
std::string dashboardPromptPart(const std::string& name = "prompt");

/// Embedded `coolsolve-dashboard.js` runtime (empty optional on CLI-only builds without GUI assets).
std::optional<std::string> getDashboardRuntimeJs();

/// Embedded cartesian `plotly.js` bundle (empty optional on CLI-only builds without GUI assets).
std::optional<std::string> getDashboardPlotlyJs();

// ============================================================================
// .sol file parser (values, units, strings, and # IntegralTable)
// ============================================================================

/// Parsed contents of a CoolSolve `.sol` file.
struct SolFileData {
    std::map<std::string, double, CaseInsensitiveLess> variables;
    std::map<std::string, std::string, CaseInsensitiveLess> stringVariables;
    std::map<std::string, std::string, CaseInsensitiveLess> units;
    std::optional<IntegralTable> integralTable;
};

/// Parse a `.sol` text document (numeric values, quoted units, string values, and `# IntegralTable`).
SolFileData parseSolText(const std::string& solText);

/// Load and parse a `.sol` file from disk. Returns `std::nullopt` if the file cannot be opened.
std::optional<SolFileData> loadSolFile(const std::string& path);

// ============================================================================
// HTML inspection
// ============================================================================

/// Metadata extracted from a dashboard HTML file without executing scripts.
struct DashboardMeta {
    int contractVersion = 0;           ///< `<meta name="coolsolve-dashboard" content="1">` (0 if absent).
    std::string title;                 ///< Text inside `<title>...</title>`.
    bool autosolve = false;            ///< `<cs-dashboard autosolve="true">`.
    std::string resultsFile = "results.js";
    std::string theme = "auto";        ///< `"auto"`, `"light"`, or `"dark"`.
    std::string openMode = "tab";      ///< `"tab"` or `"window"`.
    std::string windowSize;            ///< Optional `"WxH"`, e.g. `"1100x750"`.
    int stageWidth = 0;                ///< First `<cs-stage width="...">`.
    int stageHeight = 0;               ///< First `<cs-stage height="...">`.
};

/// One `<cs-plot ref="..." width="..." height="...">` requested by a dashboard.
struct RequestedPlot {
    std::string ref;
    double widthPt = 640.0;
    double heightPt = 440.0;
};

/// Structural inspection of a dashboard HTML source.
struct DashboardInspection {
    DashboardMeta meta;
    std::vector<RequestedPlot> plotRefs;  ///< Unique plot refs (first size kept if repeated).
    bool hasInlineColumnPlots = false;    ///< True if any `<cs-plot>` has no `ref` attribute.
    std::vector<std::string> localAssets; ///< Local `assets/...` paths referenced in HTML/CSS.
};

/// Inspect a dashboard HTML document statically.
DashboardInspection inspectDashboardHtml(const std::string& html);

// ============================================================================
// Data builder (schema `coolsolve-dashboard-data/1`)
// ============================================================================

/// Inputs for `buildDashboardData()`.
struct DashboardDataInput {
    std::string modelName;
    std::string modelTitle;
    std::string libraryId;

    const IR* ir = nullptr;
    std::string sourceCode;

    std::string statusState = "solved";
    std::string statusMessage;
    std::string solvedAt;
    bool canTryHarder = false;
    /// Snapshots (exports, library): show the solved value of an input, not the code constant, so
    /// that inputs and results belong together; a warning names the inputs that differ.
    bool solvedValuesFirst = false;

    const std::map<std::string, double>* numericVars = nullptr;
    const std::map<std::string, double, CaseInsensitiveLess>* numericVarsCI = nullptr;
    const std::map<std::string, std::string>* stringVars = nullptr;
    const std::map<std::string, std::string, CaseInsensitiveLess>* stringVarsCI = nullptr;
    const std::map<std::string, std::string, CaseInsensitiveLess>* extraUnits = nullptr;

    const IntegralTable* integralTable = nullptr;
    int maxIntegralRows = 0;  ///< 0 = unlimited; > 0 decimates evenly keeping first & last row.

    nlohmann::json parametricStudy;     ///< Optional `{sweep, runs}`.
    nlohmann::json diagramDefinitions;  ///< Optional `diagrams.json`.
    nlohmann::json savedPlots;          ///< Optional `plots.json`.

    std::vector<RequestedPlot> requestedPlots;
    bool includeAllPlots = false;       ///< When true and `requestedPlots` is empty, include all defined plots.

    std::string coolpropBackend = "HEOS";
    std::string theme = "auto";         ///< `"light"`, `"dark"`, or `"auto"`.
    bool embedBothThemes = false;       ///< For standalone `"auto"` exports: include both light `svg` and `svgDark`.
};

/// `t` as ISO 8601 UTC ("2026-08-26T14:03:11Z"), the format of `DashboardDataInput::solvedAt`.
std::string formatUtcTimestamp(std::time_t t);

/**
 * @brief Build a `coolsolve-dashboard-data/1` JSON document from a live solve
 *        or a `.sol` file.
 *
 * Renders only the CoolPlot diagrams listed in `requestedPlots` (or all when
 * `includeAllPlots` is set) using `coolsolve::diagram::scene()`, composing
 * model-to-display axis scale/offset transforms so the runtime can overlay
 * state tooltips and animation cursors accurately.
 */
nlohmann::json buildDashboardData(const DashboardDataInput& input,
                                  std::vector<std::string>* warnings = nullptr);

// ============================================================================
// Static checker
// ============================================================================

enum class CheckSeverity { Error, Warning, Info };

struct DashboardCheckIssue {
    CheckSeverity severity = CheckSeverity::Error;
    int line = 0;
    std::string element;
    std::string message;
    std::string suggestion;
};

struct DashboardCheckReport {
    std::vector<DashboardCheckIssue> issues;

    bool hasErrors() const;
    int errorCount() const;
    int warningCount() const;
    int infoCount() const;

    nlohmann::json toJson() const;
    std::string toMarkdown() const;
    std::string toFixupPrompt() const;
};

/// Model context supplied to `checkDashboard()`.
struct DashboardCheckContext {
    const IR* ir = nullptr;
    const Program* program = nullptr;
    std::string sourceCode;
    nlohmann::json diagramDefinitions;
    nlohmann::json savedPlots;
    const IntegralTable* integralTable = nullptr;
    /// Optional solution: shows a splitter whose pipes have different temperatures.
    const std::map<std::string, double, CaseInsensitiveLess>* numericVarsCI = nullptr;
    nlohmann::json parametricStudy;
    /// Optional set of available asset filenames (relative to `assets/`, e.g. `"schematic.svg"`).
    /// When `checkAssets` is true, references to missing local assets are warned.
    bool checkAssets = false;
    std::set<std::string> availableAssets;
    /// Optional directory on disk containing the dashboard HTML (checked for `assets/...`).
    std::string dashboardDir;
};

/**
 * @brief Statically validate a dashboard HTML document against a parsed model.
 */
DashboardCheckReport checkDashboard(const std::string& html, const DashboardCheckContext& ctx);

// ============================================================================
// Standalone single-file exporter
// ============================================================================

struct StandaloneExportOptions {
    /// Local assets map: key is filename under `assets/` (e.g. `"schematic.svg"`) or `"assets/schematic.svg"`.
    std::map<std::string, std::string> assets;
    /// Optional directory containing the dashboard file (fallback lookup for `assets/...` on disk).
    std::string dashboardDir;
    /// Override runtime JS (mainly for unit tests). Empty uses embedded GUI asset.
    std::string runtimeJsOverride;
    /// Override Plotly JS (mainly for unit tests). Empty uses embedded GUI asset.
    std::string plotlyJsOverride;
    /// Force including or omitting Plotly (`std::nullopt` auto-detects from HTML + data).
    std::optional<bool> includePlotly;
};

/**
 * @brief Export a self-contained single-file HTML snapshot of a dashboard.
 *
 * Inlines `coolsolve-dashboard-data/1`, the runtime script, local image assets
 * as data URIs, and (only when the dashboard uses non-diagram plots) the
 * cartesian Plotly bundle. Deterministic output for identical inputs.
 *
 * @throws std::runtime_error if runtime/Plotly assets are unavailable (CLI-only build).
 */
std::string exportStandaloneDashboard(const std::string& html,
                                      const nlohmann::json& dashboardData,
                                      const StandaloneExportOptions& opts = {});

// ============================================================================
// LLM prompt builder (§10.2)
// ============================================================================

/// Inputs for `buildDashboardPrompt()`.
struct DashboardPromptInput {
    std::string modelName;
    std::string modelTitle;
    std::string modelFilePath;          ///< Used in CLI check/export commands when `includeCliCommands` is true.
    std::string request;                ///< User's description of what the dashboard should show.
    std::string dashboardName = "main";
    bool includeCode = true;
    bool includeValues = true;
    bool includeCliCommands = false;

    const IR* ir = nullptr;
    const Program* program = nullptr;
    std::string sourceCode;

    const std::map<std::string, double, CaseInsensitiveLess>* numericVarsCI = nullptr;
    const std::map<std::string, std::string, CaseInsensitiveLess>* stringVarsCI = nullptr;
    const std::map<std::string, std::string, CaseInsensitiveLess>* extraUnits = nullptr;
    const IntegralTable* integralTable = nullptr;

    nlohmann::json diagramDefinitions;
    nlohmann::json savedPlots;
    nlohmann::json parametricStudy;
};

/**
 * @brief Build the Markdown prompt for an LLM assistant (or coding agent) to
 *        author a CoolSolve dashboard for a model.
 *
 * Written so that a simple chatbot gets a good page in one answer: a short guide with one
 * complete example (`dashboardPromptPart()`), then the model (inputs, results, arrays as
 * tables, saved diagrams and plots, integral columns, code), and last the request again with
 * the points to respect. `includeCliCommands` (a coding agent) adds the full contract and the
 * commands that check and render the page.
 */
std::string buildDashboardPrompt(const DashboardPromptInput& input);

struct LibraryModel;

/**
 * @brief Build a standalone HTML dashboard snapshot for a library model from its
 *        embedded `.sol` baseline (values, units, `# IntegralTable`), `diagrams.json`,
 *        `plots.json`, and `dashboards/assets/*` — without solving the model (§9.11).
 *
 * @throws std::runtime_error if the dashboard is missing or runtime assets are unavailable.
 */
std::string renderLibraryDashboardSnapshot(const LibraryModel& model,
                                           const std::string& dashboardName,
                                           const StandaloneExportOptions& exportOpts = {});

}  // namespace coolsolve
