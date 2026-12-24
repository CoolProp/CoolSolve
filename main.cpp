#include "coolsolve/parser.h"
#include "coolsolve/ir.h"
#include "coolsolve/runner.h"
#include "coolsolve/diagnostic.h"
#include "coolsolve/structural_analysis.h"
#include "coolsolve/evaluator.h"  // For profiling stats
#include "coolsolve/solution_checker.h"
#include "coolsolve/latex_report.h"
#include "coolsolve/version.h"
#include "coolsolve/diagram/engine.h"
#include "coolsolve/dashboard.h"
#include "coolsolve/variable_inference.h"
#ifdef COOLSOLVE_GUI
#include "coolsolve/server.h"
#endif
#include <iostream>
#include <fstream>
#include <ctime>
#include <string>
#include <filesystem>
#include <iomanip>
#include <sys/stat.h>
#include <nlohmann/json.hpp>
#ifdef _WIN32
#  define WIN32_LEAN_AND_MEAN
#  define NOMINMAX
#  include <windows.h>
#endif

namespace fs = std::filesystem;

void printUsage(const char* programName) {
    std::cerr << "CoolSolve v" COOLSOLVE_VERSION "\n\n";
    std::cerr << "Usage: " << programName << " [options] <input.eescode>\n\n";
    std::cerr << "Options:\n";
    std::cerr << "  -o, --output <file>     Output file (default: stdout); with --diagram, the chart (.svg or .pdf)\n";
    std::cerr << "  -f, --format <format>   Output format: json, latex (default: json)\n";
    std::cerr << "  -d, --debug [dir]       Debug mode: create output folder with all analysis files\n";
    std::cerr << "                          If dir not specified, creates <input_dir>/<input_name>_coolsolve/\n";
    std::cerr << "  --no-sol                Do not write the .sol file (an existing one is left untouched)\n";
    std::cerr << "  -g, --guess             Update .initials file with solution on success\n";
    std::cerr << "  --no-superancillary     Disable CoolProp superancillary functions\n";
    std::cerr << "  --diagram <file>        Draw a diagram of a diagram definitions document (diagrams.json of a\n";
    std::cerr << "                          ZIP bundle) with the solution: -o chart.svg or -o chart.pdf\n";
    std::cerr << "  --diagram-name <name>   The diagram to draw (default: the first one of the document)\n";
    std::cerr << "  --dashboard-prompt      Print an LLM authoring prompt for the model (uses .sol if present)\n";
    std::cerr << "  --request <text>        With --dashboard-prompt, what the dashboard should show\n";
    std::cerr << "  --no-code               With --dashboard-prompt, omit the .eescode source code\n";
    std::cerr << "  --dashboard-check <f>   Check dashboard HTML <f> statically against the model (exit 1 on errors)\n";
    std::cerr << "  --dashboard-export <f>  Export dashboard HTML <f> as a single standalone HTML file (-o out.html)\n";
    std::cerr << "  --from-sol              With --dashboard-export, read values and IntegralTable from <model>.sol\n";
    std::cerr << "  --dashboard-max-rows <n> Max integral-table rows in a dashboard export (default: 5000)\n";
#ifdef COOLSOLVE_GUI
    std::cerr << "  --gui [port]            Start the GUI web server (default port: 8550)\n";
    std::cerr << "  --no-browser            Don't open browser automatically (with --gui)\n";
    std::cerr << "  --host <address>        Address the GUI server listens on (default: 127.0.0.1, this\n";
    std::cerr << "                          computer only; 0.0.0.0 = every network interface)\n";
    std::cerr << "  --allowed-host <name>   Host name the GUI server answers to, besides localhost and\n";
    std::cerr << "                          IP addresses (repeatable; e.g. the name behind a reverse proxy)\n";
#endif
    std::cerr << "  --version               Print the CoolSolve and CoolProp (version, git revision) versions,\n";
    std::cerr << "                          and the commit of the embedded model library (GUI builds)\n";
    std::cerr << "  -h, --help              Show this help message\n";
}

// Helper to read file content
std::optional<std::string> readFileContent(const std::string& path) {
    std::ifstream file(path);
    if (!file.is_open()) return std::nullopt;
    std::stringstream buffer;
    buffer << file.rdbuf();
    return buffer.str();
}

static int run(int argc, char* argv[]) {
#ifdef _WIN32
    // Enable UTF-8 output so box-drawing characters render correctly in any terminal
    SetConsoleOutputCP(CP_UTF8);
#endif
    std::string inputFile;
    std::string outputFile;
    std::string debugDir;
    std::string format = "json";
    bool formatSpecified = false;
    bool debugMode = false;
    bool writeSolFile = true;
    bool enableSuperancillary = true;
    bool updateGuessFile = false;
    std::string diagramFile;   // --diagram: diagram definitions to draw with the solution
    std::string diagramName;   // --diagram-name: the diagram of the document (default: the first)
    std::string dashboardCheckFile;   // --dashboard-check <htmlfile>
    std::string dashboardExportFile;  // --dashboard-export <htmlfile>
    bool dashboardPrompt = false;     // --dashboard-prompt
    std::string dashboardRequest;     // --request <text>
    bool dashboardPromptNoCode = false;  // --no-code
    bool dashboardFromSol = false;    // --from-sol
    int dashboardMaxRows = 5000;      // --dashboard-max-rows <N>
    bool dashboardMaxRowsSet = false;
#ifdef COOLSOLVE_GUI
    bool guiMode = false;
    int guiPort = 8550;
    std::string guiHost = "127.0.0.1";
    std::vector<std::string> guiAllowedHosts;
    bool guiOpenBrowser = true;
#endif
    
    // Parse command line arguments
    for (int i = 1; i < argc; ++i) {
        std::string arg = argv[i];
        
        if (arg == "-h" || arg == "--help") {
            printUsage(argv[0]);
            return 0;
        } else if (arg == "--version") {
            std::cout << coolsolve::versionText(coolsolve::getVersionInfo());
            return 0;
        } else if (arg == "--no-sol") {
            writeSolFile = false;
        } else if (arg == "--no-superancillary") {
            enableSuperancillary = false;
        } else if (arg == "-g" || arg == "--guess") {
            updateGuessFile = true;
        } else if (arg == "--diagram" || arg == "--diagram-name") {
            if (i + 1 >= argc) {
                std::cerr << "Error: " << arg << " requires an argument\n";
                return 1;
            }
            (arg == "--diagram" ? diagramFile : diagramName) = argv[++i];
        } else if (arg == "--dashboard-prompt") {
            dashboardPrompt = true;
        } else if (arg == "--request") {
            if (i + 1 >= argc) {
                std::cerr << "Error: --request requires a text argument\n";
                return 1;
            }
            dashboardRequest = argv[++i];
        } else if (arg == "--no-code") {
            dashboardPromptNoCode = true;
        } else if (arg == "--dashboard-check" || arg == "--dashboard-export") {
            if (i + 1 >= argc) {
                std::cerr << "Error: " << arg << " requires an HTML file path\n";
                return 1;
            }
            (arg == "--dashboard-check" ? dashboardCheckFile : dashboardExportFile) = argv[++i];
        } else if (arg == "--from-sol") {
            dashboardFromSol = true;
        } else if (arg == "--dashboard-max-rows") {
            if (i + 1 >= argc) {
                std::cerr << "Error: --dashboard-max-rows requires a positive integer\n";
                return 1;
            }
            dashboardMaxRowsSet = true;
            try {
                dashboardMaxRows = std::stoi(argv[++i]);
                if (dashboardMaxRows < 0) throw std::invalid_argument("negative");
            } catch (...) {
                std::cerr << "Error: --dashboard-max-rows expects a non-negative integer\n";
                return 1;
            }
#ifdef COOLSOLVE_GUI
        } else if (arg == "--gui") {
            guiMode = true;
            // Check if next arg is a port number
            if (i + 1 < argc) {
                try {
                    int port = std::stoi(argv[i + 1]);
                    if (port > 0 && port < 65536) {
                        guiPort = port;
                        ++i;
                    }
                } catch (...) {}
            }
        } else if (arg == "--no-browser") {
            guiOpenBrowser = false;
        } else if (arg == "--host") {
            if (i + 1 >= argc) {
                std::cerr << "Error: --host requires an address (e.g. 0.0.0.0)\n";
                return 1;
            }
            guiHost = argv[++i];
        } else if (arg == "--allowed-host") {
            if (i + 1 < argc) {
                guiAllowedHosts.push_back(argv[++i]);
            } else {
                std::cerr << "Error: --allowed-host requires an argument\n";
                return 1;
            }
#endif
        } else if (arg == "-d" || arg == "--debug") {
            debugMode = true;
            // Check if next arg is a directory (not starting with - and not ending with .eescode)
            if (i + 1 < argc && argv[i + 1][0] != '-') {
                std::string nextArg = argv[i + 1];
                // If it looks like an input file (.eescode), don't consume it as debug dir
                if (nextArg.size() < 8 || nextArg.substr(nextArg.size() - 8) != ".eescode") {
                    debugDir = argv[++i];
                }
            }
        } else if (arg == "-o" || arg == "--output") {
            if (i + 1 < argc) {
                outputFile = argv[++i];
            } else {
                std::cerr << "Error: -o requires an argument\n";
                return 1;
            }
        } else if (arg == "-f" || arg == "--format") {
            if (i + 1 < argc) {
                format = argv[++i];
                formatSpecified = true;
            } else {
                std::cerr << "Error: -f requires an argument\n";
                return 1;
            }
        } else if (arg[0] != '-') {
            inputFile = arg;
        } else {
            std::cerr << "Unknown option: " << arg << "\n";
            return 1;
        }
    }
    
    // An option of a dashboard command without that command would be silently ignored
    const std::pair<bool, const char*> orphanOptions[] = {
        {dashboardExportFile.empty() && dashboardFromSol, "--from-sol needs --dashboard-export"},
        {dashboardExportFile.empty() && dashboardMaxRowsSet, "--dashboard-max-rows needs --dashboard-export"},
        {!dashboardPrompt && !dashboardRequest.empty(), "--request needs --dashboard-prompt"},
        {!dashboardPrompt && dashboardPromptNoCode, "--no-code needs --dashboard-prompt"},
    };
    for (const auto& [orphan, message] : orphanOptions) {
        if (orphan) {
            std::cerr << "Error: " << message << "\n";
            return 1;
        }
    }

    if (inputFile.empty()) {
#ifdef COOLSOLVE_GUI
        // No input file: default to GUI mode (e.g. launched from Start Menu with no args)
        coolsolve::ServerOptions serverOpts;
        serverOpts.port = guiPort;
        serverOpts.host = guiHost;
        serverOpts.allowedHosts = guiAllowedHosts;
        serverOpts.openBrowser = guiOpenBrowser;
        return coolsolve::startServer(serverOpts);
#else
        std::cerr << "Error: No input file specified\n";
        printUsage(argv[0]);
        return 1;
#endif
    }

#ifdef COOLSOLVE_GUI
    // GUI mode with input file: open it in the GUI
    if (guiMode) {
        coolsolve::ServerOptions serverOpts;
        serverOpts.port = guiPort;
        serverOpts.host = guiHost;
        serverOpts.allowedHosts = guiAllowedHosts;
        serverOpts.openBrowser = guiOpenBrowser;
        serverOpts.initialFile = fs::absolute(inputFile).string();
        return coolsolve::startServer(serverOpts);
    }
#endif
    
    // Helper to load companion diagrams.json and plots.json for dashboard commands
    auto loadOptionalJson = [](const fs::path& p, const std::string& label) -> nlohmann::json {
        if (p.empty() || !fs::exists(p)) return nlohmann::json();
        auto txt = readFileContent(p.string());
        if (!txt) return nlohmann::json();
        try {
            return nlohmann::json::parse(*txt);
        } catch (const std::exception& e) {
            std::cerr << "\033[33mwarning\033[0m: ignoring invalid " << label << " (" << p << "): " << e.what() << "\n";
            return nlohmann::json();
        }
    };

    // The folder of a dashboard file, where its assets/ are; "." for a bare file name
    auto folderOf = [](const std::string& file) {
        const std::string dir = fs::path(file).parent_path().string();
        return dir.empty() ? std::string(".") : dir;
    };

    // --dashboard-prompt: print LLM prompt (reads .sol if present; does not solve)
    if (dashboardPrompt) {
        auto srcOpt = readFileContent(inputFile);
        if (!srcOpt) {
            std::cerr << "Error: cannot read model file " << inputFile << "\n";
            return 1;
        }
        coolsolve::EESParser parser;
        auto parseRes = parser.parseFile(inputFile);
        if (!parseRes.success) {
            std::cerr << "Parse failed:\n";
            for (const auto& err : parseRes.errors) {
                std::cerr << "  Line " << err.line << ": " << err.message << "\n";
            }
            return 1;
        }
        coolsolve::IR ir = coolsolve::IR::fromAST(parseRes.program);
        try { coolsolve::inferVariables(ir); } catch (...) {}

        fs::path inputPath(inputFile);
        fs::path modelDir = inputPath.parent_path();
        auto solOpt = coolsolve::loadSolFile((modelDir / (inputPath.stem().string() + ".sol")).string());

        coolsolve::DashboardPromptInput pin;
        pin.modelName = inputPath.stem().string();
        pin.modelFilePath = inputFile;
        pin.request = dashboardRequest;
        pin.includeCode = !dashboardPromptNoCode;
        pin.includeValues = solOpt.has_value();
        pin.includeCliCommands = true;
        pin.ir = &ir;
        pin.program = &parseRes.program;
        pin.sourceCode = *srcOpt;
        if (solOpt) {
            pin.numericVarsCI = &solOpt->variables;
            pin.stringVarsCI = &solOpt->stringVariables;
            pin.extraUnits = &solOpt->units;
            if (solOpt->integralTable && solOpt->integralTable->numRows() > 0) {
                pin.integralTable = &(*solOpt->integralTable);
            }
        }
        fs::path diagPath = !diagramFile.empty() ? fs::path(diagramFile) : (modelDir / "diagrams.json");
        pin.diagramDefinitions = loadOptionalJson(diagPath, "diagrams.json");
        pin.savedPlots = loadOptionalJson(modelDir / "plots.json", "plots.json");

        std::string prompt = coolsolve::buildDashboardPrompt(pin);
        if (!outputFile.empty()) {
            std::ofstream out(outputFile);
            if (!out.is_open()) {
                std::cerr << "Error: Could not open output file: " << outputFile << "\n";
                return 1;
            }
            out << prompt;
        } else {
            std::cout << prompt;
        }
        return 0;
    }

    // --dashboard-check: parse model (no solve) and validate dashboard HTML statically
    if (!dashboardCheckFile.empty()) {
        auto htmlOpt = readFileContent(dashboardCheckFile);
        if (!htmlOpt) {
            std::cerr << "Error: cannot read dashboard file " << dashboardCheckFile << "\n";
            return 1;
        }
        auto srcOpt = readFileContent(inputFile);
        coolsolve::EESParser parser;
        auto parseRes = parser.parseFile(inputFile);
        if (!parseRes.success) {
            std::cerr << "Parse failed:\n";
            for (const auto& err : parseRes.errors) {
                std::cerr << "  Line " << err.line << ": " << err.message << "\n";
            }
            return 1;
        }
        coolsolve::IR ir = coolsolve::IR::fromAST(parseRes.program);
        try { coolsolve::inferVariables(ir); } catch (...) {}

        fs::path modelDir = fs::path(inputFile).parent_path();
        coolsolve::DashboardCheckContext checkCtx;
        checkCtx.ir = &ir;
        checkCtx.program = &parseRes.program;
        checkCtx.sourceCode = srcOpt.value_or("");
        checkCtx.dashboardDir = folderOf(dashboardCheckFile);
        fs::path diagPath = !diagramFile.empty() ? fs::path(diagramFile) : (modelDir / "diagrams.json");
        checkCtx.diagramDefinitions = loadOptionalJson(diagPath, "diagrams.json");
        checkCtx.savedPlots = loadOptionalJson(modelDir / "plots.json", "plots.json");

        auto report = coolsolve::checkDashboard(*htmlOpt, checkCtx);
        // A Latin-1 page puts bytes that are not UTF-8 in the messages: replace them, do not throw
        std::string outText = (formatSpecified && format == "json")
            ? report.toJson().dump(2, ' ', false, nlohmann::json::error_handler_t::replace) + "\n"
            : report.toMarkdown();
        if (!outputFile.empty()) {
            std::ofstream out(outputFile);
            if (!out.is_open()) {
                std::cerr << "Error: Could not open output file: " << outputFile << "\n";
                return 1;
            }
            out << outText;
        } else {
            std::cout << outText;
        }
        return report.hasErrors() ? 1 : 0;
    }

    // --dashboard-export: the page and the runtime are checked before the model is solved
    std::string dashboardHtml;
    if (!dashboardExportFile.empty()) {
        auto htmlOpt = readFileContent(dashboardExportFile);
        if (!htmlOpt) {
            std::cerr << "Error: cannot read dashboard file " << dashboardExportFile << "\n";
            return 1;
        }
        if (!coolsolve::getDashboardRuntimeJs()) {
            std::cerr << "Error: --dashboard-export needs a GUI build (the dashboard runtime is not embedded)\n";
            return 1;
        }
        dashboardHtml = std::move(*htmlOpt);
    }

    // Writes the standalone page of a solution (live or --from-sol): `dataIn` holds the values, the
    // status, the table and the CoolProp backend; the rest comes from the files beside the model
    auto exportDashboard = [&](coolsolve::DashboardDataInput dataIn, const coolsolve::Program& program) -> int {
        const fs::path inputPath(inputFile);
        const fs::path modelDir = inputPath.parent_path();
        const auto insp = coolsolve::inspectDashboardHtml(dashboardHtml);

        dataIn.modelName = inputPath.stem().string();
        dataIn.sourceCode = readFileContent(inputFile).value_or("");
        dataIn.solvedValuesFirst = true;
        dataIn.maxIntegralRows = dashboardMaxRows;
        fs::path diagPath = !diagramFile.empty() ? fs::path(diagramFile) : (modelDir / "diagrams.json");
        dataIn.diagramDefinitions = loadOptionalJson(diagPath, "diagrams.json");
        dataIn.savedPlots = loadOptionalJson(modelDir / "plots.json", "plots.json");
        dataIn.requestedPlots = insp.plotRefs;
        dataIn.theme = insp.meta.theme;
        dataIn.embedBothThemes = (insp.meta.theme == "auto");

        // What the page will miss (unknown refs, unreadable assets, ...) is the checker's report
        coolsolve::DashboardCheckContext checkCtx;
        checkCtx.ir = dataIn.ir;
        checkCtx.program = &program;
        checkCtx.sourceCode = dataIn.sourceCode;
        checkCtx.dashboardDir = folderOf(dashboardExportFile);
        checkCtx.diagramDefinitions = dataIn.diagramDefinitions;
        checkCtx.savedPlots = dataIn.savedPlots;
        checkCtx.integralTable = dataIn.integralTable;
        for (const auto& issue : coolsolve::checkDashboard(dashboardHtml, checkCtx).issues) {
            if (issue.severity == coolsolve::CheckSeverity::Info) continue;
            std::cerr << "\033[33mwarning\033[0m";
            if (issue.line > 0) std::cerr << " (dashboard line " << issue.line << ")";
            std::cerr << ": " << issue.message << "\n";
        }

        std::vector<std::string> warnings;
        const nlohmann::json dashData = coolsolve::buildDashboardData(dataIn, &warnings);
        for (const auto& w : warnings) std::cerr << "\033[33mwarning\033[0m: " << w << "\n";

        coolsolve::StandaloneExportOptions expOpts;
        expOpts.dashboardDir = checkCtx.dashboardDir;
        const std::string standalone = coolsolve::exportStandaloneDashboard(dashboardHtml, dashData, expOpts);
        const std::string dest = outputFile.empty()
            ? (fs::path(dashboardExportFile).stem().string() + "_standalone.html")
            : outputFile;
        std::ofstream out(dest, std::ios::binary);
        if (!out.is_open()) {
            std::cerr << "Error: Could not open output file: " << dest << "\n";
            return 1;
        }
        out << standalone;
        std::cout << "Dashboard: " << fs::weakly_canonical(dest) << "\n";
        return 0;
    };

    // --dashboard-export with --from-sol: read values and IntegralTable from <model>.sol without solving
    if (!dashboardExportFile.empty() && dashboardFromSol) {
        fs::path inputPath(inputFile);
        fs::path modelDir = inputPath.parent_path();
        fs::path solPath = modelDir / (inputPath.stem().string() + ".sol");
        auto solOpt = coolsolve::loadSolFile(solPath.string());
        if (!solOpt) {
            std::cerr << "Error: cannot read solution file " << solPath << " (needed for --from-sol)\n";
            return 1;
        }
        coolsolve::EESParser parser;
        auto parseRes = parser.parseFile(inputFile);
        std::unique_ptr<coolsolve::IR> irPtr;
        if (parseRes.success) {
            try {
                irPtr = std::make_unique<coolsolve::IR>(coolsolve::IR::fromAST(parseRes.program));
                coolsolve::inferVariables(*irPtr);
            } catch (...) {}
        }

        coolsolve::SolverOptions opts;
        opts.coolpropConfig.enableSuperancillaries = enableSuperancillary;
        fs::path confPath = modelDir / "coolsolve.conf";
        if (fs::exists(confPath)) coolsolve::loadSolverOptionsFromFile(confPath.string(), opts);
        coolsolve::applyCoolPropConfig(opts.coolpropConfig);

        coolsolve::DashboardDataInput dataIn;
        dataIn.ir = irPtr.get();
        dataIn.statusState = "solved";
        dataIn.statusMessage = "Loaded from " + solPath.filename().string();
        // The time the .sol was written: the export stays the same from one run to the next
        struct stat solStat {};
        if (::stat(solPath.string().c_str(), &solStat) == 0) {
            dataIn.solvedAt = coolsolve::formatUtcTimestamp(solStat.st_mtime);
        }
        dataIn.numericVarsCI = &solOpt->variables;
        dataIn.stringVarsCI = &solOpt->stringVariables;
        dataIn.extraUnits = &solOpt->units;
        if (solOpt->integralTable && solOpt->integralTable->numRows() > 0) {
            dataIn.integralTable = &(*solOpt->integralTable);
        }
        dataIn.coolpropBackend = opts.coolpropConfig.backend;
        return exportDashboard(std::move(dataIn), parseRes.program);
    }

    // --diagram (standalone): the document and the chart file are checked before the model is solved
    nlohmann::json diagramDocument;
    if (dashboardExportFile.empty() && (!diagramFile.empty() || !diagramName.empty())) {
        try {
            if (diagramFile.empty()) throw std::runtime_error("--diagram-name needs --diagram <diagrams.json>");
            if (outputFile.empty()) throw std::runtime_error("--diagram needs the chart file: -o <chart.svg|chart.pdf>");
            coolsolve::diagram::chartFormat(outputFile);
            const auto text = readFileContent(diagramFile);
            if (!text) throw std::runtime_error("cannot read " + diagramFile);
            diagramDocument = nlohmann::json::parse(*text);
            coolsolve::diagram::findDefinition(diagramDocument, diagramName);
        } catch (const std::exception& e) {
            std::cerr << "Error: " << e.what() << "\n";
            return 1;
        }
    }

    // Configure solver options (defaults from solver.h)
    coolsolve::SolverOptions options;
    options.verbose = false; // Disable stdout/stderr verbosity
    options.coolpropConfig.enableSuperancillaries = enableSuperancillary;

    // Override from coolsolve.conf in the same folder as the input file (not subfolders)
    fs::path configPath = fs::path(inputFile).parent_path() / "coolsolve.conf";
    if (fs::exists(configPath)) {
        coolsolve::loadSolverOptionsFromFile(configPath.string(), options);
    }
    
    // Apply CoolProp configuration before any CoolProp calls
    coolsolve::applyCoolPropConfig(options.coolpropConfig);
    // The block evaluation time of profiling.md: only in debug mode (two clock reads per evaluation)
    coolsolve::setBlockEvaluationTiming(debugMode);
    
    // Use CoolSolveRunner to handle the execution pipeline
    coolsolve::CoolSolveRunner runner(inputFile);

    // Determine the debug output path early so we can pass it to the solver options
    fs::path debugPath;
    if (debugMode) {
        if (debugDir.empty()) {
            fs::path inputPath(inputFile);
            debugPath = inputPath.parent_path() / (inputPath.stem().string() + "_coolsolve");
        } else {
            debugPath = debugDir;
        }
    }
    
    // Clean up previous solve outputs before starting a new solve
    {
        fs::path inputPath(inputFile);
        // Delete the .sol of a previous run, unless --no-sol keeps the existing file untouched
        // (CS-BUG-NO-SOL-DELETE: the model library keeps its .sol files as regression baselines)
        fs::path solPath = inputPath.parent_path() / (inputPath.stem().string() + ".sol");
        if (writeSolFile && fs::exists(solPath)) {
            fs::remove(solPath);
        }
        // Delete existing debug directory
        if (!debugPath.empty() && fs::exists(debugPath)) {
            std::error_code ec;
            fs::remove_all(debugPath, ec);
        }
    }

    // If debug mode and symbolic reduction enabled, write the reduction debug report
    // into the debug directory (the directory is created by runner.generateDebugOutput later,
    // but writeDebugReductionReport will create it on its own if needed)
    if (debugMode && options.enableSymbolicReduction) {
        std::error_code ec;
        fs::create_directories(debugPath, ec);
        options.debugReductionPath = (debugPath / "symbolic_reduction.md").string();
    }
    
    // Run the pipeline (Parse -> IR -> Infer -> Analyze -> Solve)
    // Note: runner.run() automatically loads .initials if present
    // Pass debugMode as enableTracing
    bool runSuccess = runner.run(options, debugMode);

    auto printRunnerDiagnostics = [&](const coolsolve::CoolSolveRunner& r) {
        const auto& diagnostics = r.getDiagnostics();
        if (diagnostics.size() == 0) return;
        std::map<std::string, int> c001Counts;
        std::vector<coolsolve::Diagnostic> otherDiag;
        int totalC001 = 0;
        for (const auto& d : diagnostics.items()) {
            if (d.code == "C001") {
                c001Counts[d.message]++;
                totalC001++;
            } else {
                otherDiag.push_back(d);
            }
        }
        for (const auto& d : otherDiag) {
            const char* prefix = "";
            switch (d.severity) {
                case coolsolve::DiagnosticSeverity::Error:   prefix = "\033[31merror\033[0m"; break;
                case coolsolve::DiagnosticSeverity::Warning: prefix = "\033[33mwarning\033[0m"; break;
                case coolsolve::DiagnosticSeverity::Info:    prefix = "\033[36minfo\033[0m"; break;
            }
            std::cerr << prefix;
            if (d.line > 0) std::cerr << " (line " << d.line << ")";
            std::cerr << ": " << d.message << "\n";
        }
        if (totalC001 > 0) {
            std::cerr << "\033[33mwarning\033[0m: " << totalC001 << " CoolProp warning(s) during solving ("
                      << c001Counts.size() << " unique)";
            if (!debugMode) std::cerr << ". Use -d for details";
            std::cerr << "\n";
        }
    };
    
    if (!runner.isParseSuccess()) {
        std::cerr << "Parse failed:\n";
        for (const auto& err : runner.getParseResult().errors) {
            std::cerr << "  Line " << err.line << ": " << err.message << "\n";
        }
        printRunnerDiagnostics(runner);
        return 1;
    }
    
    // Retrieve results from runner
    const auto& ir = runner.getIR();
    const auto& analysisResult = runner.getAnalysisResult();
    const auto& solveResult = runner.getSolveResult();
    
    // Print statistics
    std::cout << "=== Model Statistics ===\n";
    std::cout << "Equations: " << ir.getEquationCount() << "\n";
    std::cout << "Variables: " << ir.getNonConstantVariableCount() << "\n";
    std::cout << "System square: " << (ir.isSquare() ? "Yes" : "No") << "\n";
    
    if (!ir.isSquare()) {
        auto unmatchedVars = ir.getUnmatchedVariables();
        auto unmatchedEqs = ir.getUnmatchedEquations();
        if (!unmatchedVars.empty()) {
            std::cout << "Unmatched variables (" << unmatchedVars.size() << "): ";
            for (size_t i = 0; i < std::min(unmatchedVars.size(), size_t(10)); ++i) std::cout << unmatchedVars[i] << " ";
            if (unmatchedVars.size() > 10) std::cout << "...";
            std::cout << "\n";
        }
        if (!unmatchedEqs.empty()) {
            std::cout << "Unmatched equations (" << unmatchedEqs.size() << "): ";
            for (size_t i = 0; i < std::min(unmatchedEqs.size(), size_t(10)); ++i) std::cout << unmatchedEqs[i] << " ";
            if (unmatchedEqs.size() > 10) std::cout << "...";
            std::cout << "\n";
        }
    }
    
    // Handle Debug Output generation
    if (debugMode) {
        std::cout << "Debug output: " << fs::weakly_canonical(debugPath) << "\n";
        
        // Read source code for inclusion in debug output
        auto sourceCode = readFileContent(inputFile);
        runner.generateDebugOutput(debugPath.string(), sourceCode.value_or(""));
    }

    // Check for structural analysis errors (e.g., non-square system).
    // Equation-based dynamic (INTEGRAL) models are intentionally non-square
    // (the integration variable and states are free), so the analysis may
    // report success=false even though the IntegralSolver succeeded.
    if (!analysisResult.success && !runner.hasIntegralResult()) {
        std::cerr << "\n=== Structural Analysis Error ===\n";
        std::cerr << analysisResult.errorMessage << "\n";
        printRunnerDiagnostics(runner);
        return 1;
    }
    
    // Print structural analysis results
    std::cout << "Total blocks: " << analysisResult.totalBlocks << "\n";
    std::cout << "Largest block: " << analysisResult.largestBlockSize << "\n";
    if (options.enableSymbolicReduction && !solveResult.blockResults.empty()) {
        int maxReducedSize = 0;
        int totalBlocksReduced = 0;
        int totalVarsReduced = 0;
        for (const auto& br : solveResult.blockResults) {
            if (br.symbolicReductionApplied) {
                ++totalBlocksReduced;
                totalVarsReduced += (br.originalSize - br.reducedSize);
                maxReducedSize = std::max(maxReducedSize, br.reducedSize);
            } else {
                maxReducedSize = std::max(maxReducedSize, br.originalSize);
            }
        }
        if (totalBlocksReduced > 0) {
            std::cout << "Largest block after reduction: " << maxReducedSize
                      << " (" << totalBlocksReduced << " block(s) reduced, "
                      << totalVarsReduced << " variable(s) eliminated)\n";
        }
    }
    
    // Report Solver Result
    if (!solveResult.success && solveResult.status != coolsolve::SolverStatus::InvalidInput) {
        std::cout << "\n=== Solver Error ===\n";
        std::cout << "Status: " << coolsolve::statusToString(solveResult.status) << "\n";
        std::cout << "Message: " << solveResult.errorMessage << "\n";
    } else if (solveResult.success) {
        std::cout << "\nSolver: SUCCESS (" << solveResult.totalIterations << " iterations)\n";
    }
    
    // Always verify the solution when the solver converges.
    // This catches CoolProp evaluation failures in the final solution
    // (e.g. unphysical inputs that were clamped during iteration).
    bool solutionValid = solveResult.success;
    if (solveResult.success) {
        auto checkResult = coolsolve::checkSolution(
            ir, solveResult.variables, solveResult.stringVariables,
            options.coolpropConfig, 1e-3, &runner.getLookupTableStore());
        
        if (!checkResult.allSatisfied) {
            solutionValid = false;
            std::cerr << "\n=== Solution Verification Failed ===\n";
            // Show CoolProp errors from the checker
            for (const auto& d : checkResult.diagnostics.items()) {
                if (d.severity == coolsolve::DiagnosticSeverity::Error) {
                    std::cerr << "error: " << d.message << "\n";
                }
            }
            // Show violated equations
            for (const auto& chk : checkResult.checks) {
                if (!chk.satisfied) {
                    std::cerr << "  equation: " << chk.originalText
                              << " (residual=" << std::scientific << std::setprecision(2) << chk.residual << ")\n";
                }
            }
        }
        
        if (debugMode) {
            coolsolve::printSolutionCheckReport(checkResult);
            coolsolve::writeSolutionCheckReport(
                (debugPath / "solution_check.md").string(), checkResult);
        }
    }
    
    // Generate standalone LaTeX report if enableLatexReport is set (non-debug mode)
    // In debug mode the report is already generated inside generateDebugOutput().
    if (solutionValid && options.enableLatexReport && !debugMode) {
        fs::path inputPath(inputFile);
        std::string stem = inputPath.stem().string();
        fs::path texPath = inputPath.parent_path() / (stem + "_report.tex");
        if (coolsolve::writeLatexReport(
                texPath.string(), ir, analysisResult, solveResult,
                runner.getTiming(), stem, inputFile)) {
            std::cout << "LaTeX report: " << fs::weakly_canonical(texPath) << "\n";
        } else {
            std::cerr << "Warning: Could not write LaTeX report: " << texPath << "\n";
        }
    }
    
    // Write .sol file if successful
    if (solutionValid && writeSolFile) {
        fs::path inputPath(inputFile);
        fs::path solPath = inputPath.parent_path() / (inputPath.stem().string() + ".sol");
        std::ofstream solFile(solPath);
        if (solFile.is_open()) {
            solFile << std::scientific << std::setprecision(12);
            for (const auto& [name, val] : solveResult.variables) {
                if (solveResult.isStringVariable(name)) continue;
                solFile << name << " = " << val;
                // Add units if available
                const auto* info = ir.getVariable(name);
                if (info && !info->units.empty()) {
                    solFile << " \"" << info->units << "\"";
                }
                solFile << "\n";
            }
            for (const auto& [name, val] : solveResult.stringVariables) {
                solFile << name << " = '" << val << "'\n";
            }
            // Append the IntegralTable trajectory for dynamic (INTEGRAL) models.
            if (runner.hasIntegralResult()) {
                const auto& ires = runner.getIntegralResult();
                if (ires.success && ires.table.numRows() > 0) {
                    solFile << "\n# IntegralTable\n";
                    solFile << ires.table.toCSV();
                }
            }
        } else {
             std::cerr << "Warning: Could not write solution file: " << solPath << "\n";
        }
    }

    // Write the IntegralTable CSV next to the model for dynamic (INTEGRAL) models.
    if (solutionValid && runner.hasIntegralResult() && writeSolFile) {
        const auto& ires = runner.getIntegralResult();
        if (ires.success && ires.table.numRows() > 0) {
            fs::path inputPath(inputFile);
            fs::path csvPath = inputPath.parent_path() / (inputPath.stem().string() + "-integral.csv");
            if (!ires.table.writeCSV(csvPath.string())) {
                std::cerr << "Warning: Could not write integral table CSV: " << csvPath << "\n";
            }
        }
    }
    
    // Write .initials file if successful and requested
    if (solutionValid && updateGuessFile) {
        fs::path inputPath(inputFile);
        fs::path initialsPath = inputPath.parent_path() / (inputPath.stem().string() + ".initials");
        std::ofstream initialsFile(initialsPath);
        if (initialsFile.is_open()) {
            initialsFile << std::scientific << std::setprecision(12);
            for (const auto& [name, val] : solveResult.variables) {
                if (solveResult.isStringVariable(name)) continue;
                initialsFile << name << " = " << val;
                const auto* info = ir.getVariable(name);
                if (info && !info->units.empty()) {
                    initialsFile << " \"" << info->units << "\"";
                }
                initialsFile << "\n";
            }
            for (const auto& [name, val] : solveResult.stringVariables) {
                initialsFile << name << " = '" << val << "'\n";
            }
        } else {
             std::cerr << "Warning: Could not write initials file: " << initialsPath << "\n";
        }
    }
    
    // --dashboard-export (after live solve): write standalone HTML snapshot
    if (!dashboardExportFile.empty()) {
        printRunnerDiagnostics(runner);
        if (!solutionValid) {
            std::cerr << "Error: dashboard not exported: the model did not solve\n";
            return 1;
        }
        coolsolve::DashboardDataInput dataIn;
        dataIn.ir = &ir;
        dataIn.statusState = "solved";
        dataIn.statusMessage = "Solved in " + std::to_string(static_cast<int>(std::round(runner.getTiming().total_time_ms))) + " ms";
        dataIn.solvedAt = coolsolve::formatUtcTimestamp(std::time(nullptr));
        dataIn.numericVarsCI = &solveResult.variables;
        dataIn.stringVarsCI = &solveResult.stringVariables;
        if (runner.hasIntegralResult() && runner.getIntegralResult().table.numRows() > 0) {
            dataIn.integralTable = &runner.getIntegralResult().table;
        }
        dataIn.coolpropBackend = options.coolpropConfig.backend;
        return exportDashboard(std::move(dataIn), runner.getParseResult().program);
    }

    // --diagram: the chart of the solved model goes to -o instead of the analysis output
    if (!diagramFile.empty()) {
        printRunnerDiagnostics(runner);
        if (!solutionValid) {
            std::cerr << "Error: the diagram is not drawn: the model did not solve\n";
            return 1;
        }
        try {
            const coolsolve::diagram::SolutionValues solution(solveResult.variables.begin(), solveResult.variables.end());
            for (const std::string& warning : coolsolve::diagram::writeDiagramFile(
                     diagramDocument, diagramName, solution, options.coolpropConfig.backend, outputFile))
                std::cerr << "\033[33mwarning\033[0m: " << warning << "\n";
        } catch (const std::exception& e) {
            std::cerr << "Error: the diagram is not drawn: " << e.what() << "\n";
            return 1;
        }
        std::cout << "Diagram: " << fs::weakly_canonical(outputFile) << "\n";
        return 0;
    }

    // Generate output based on format
    std::string output;
    if (format == "json") {
        output = coolsolve::generateAnalysisJSON(ir, analysisResult);
        // For dynamic (INTEGRAL) models, inject the trajectory table and the
        // auto-written CSV name into the JSON output.
        if (runner.hasIntegralResult()) {
            const auto& ires = runner.getIntegralResult();
            if (ires.success && ires.table.numRows() > 0) {
                try {
                    auto j = nlohmann::json::parse(output);
                    nlohmann::json tbl;
                    for (const auto& col : ires.table.columns())
                        tbl[col] = ires.table.column(col);
                    j["integralTable"] = tbl;
                    fs::path inputPath(inputFile);
                    j["integralCsv"] = inputPath.stem().string() + "-integral.csv";
                    output = j.dump(2);
                } catch (const std::exception&) {
                    // Leave the base JSON untouched if injection fails.
                }
            }
        }
    } else if (format == "latex") {
        output = ir.toLatex();
    } else {
        std::cerr << "Unknown format: " << format << "\n";
        return 1;
    }
    
    // Write standard output
    if (!outputFile.empty()) {
        std::ofstream file(outputFile);
        if (!file.is_open()) {
            std::cerr << "Error: Could not open output file: " << outputFile << "\n";
            return 1;
        }
        file << output;
    } 

    printRunnerDiagnostics(runner);

    return solutionValid ? 0 : 1;
}

// A model or a file that a command cannot use is reported like a failed solve, not by an abort
int main(int argc, char* argv[]) {
    try {
        return run(argc, argv);
    } catch (const coolsolve::ModelError& e) {
        std::cerr << "Parse failed:\n  Line " << e.line << ": " << e.what() << "\n";
    } catch (const std::exception& e) {
        std::cerr << "Error: " << e.what() << "\n";
    }
    return 1;
}
