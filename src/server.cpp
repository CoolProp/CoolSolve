#ifdef COOLSOLVE_GUI

#include "coolsolve/server.h"
#include "coolsolve/runner.h"
#include "coolsolve/parser.h"
#include "coolsolve/ir.h"
#include "coolsolve/structural_analysis.h"
#include "coolsolve/evaluator.h"
#include "coolsolve/solver.h"
#include "coolsolve/solution_checker.h"
#include "coolsolve/constants.h"
#include "coolsolve/fluids.h"
#include "coolsolve/variable_inference.h"
#include "coolsolve/units.h"
#include "coolsolve/latex_report.h"
#include "coolsolve/usage_log.h"
#include "coolsolve/library_store.h"
#include "coolsolve/include_resolver.h"
#include "coolsolve/zip_bundle.h"
#include "coolsolve/diagram/engine.h"
#include "coolsolve/diagram/states.h"
#include "coolsolve/dashboard.h"
#include "coolsolve/model_inputs.h"

#include <httplib.h>
#include "CoolProp.h"
#include <nlohmann/json.hpp>

#include <iostream>
#include <fstream>
#include <cstring>
#include <sstream>
#include <filesystem>
#include <mutex>
#include <thread>
#include <atomic>
#include <chrono>
#include <iomanip>
#include <cstdlib>
#include <condition_variable>
#include <random>
#include <regex>
#include <set>
#include <numeric>
#include <algorithm>

#ifdef COOLSOLVE_EMBEDDED_ASSETS
#include "embedded_assets.h"
#endif
#ifdef COOLSOLVE_EMBEDDED_LIBRARY
#include "embedded_library.h"
#endif

// MSVC does not have popen/pclose; use the underscore variants
#ifdef _MSC_VER
#   define popen  _popen
#   define pclose _pclose
#endif

namespace fs = std::filesystem;
using json = nlohmann::json;

namespace coolsolve {

// ============================================================================
// C++17 helpers (no starts_with/ends_with)
// ============================================================================
static bool endsWith(const std::string& s, const std::string& suffix) {
    return s.size() >= suffix.size() && s.compare(s.size() - suffix.size(), suffix.size(), suffix) == 0;
}
static bool startsWith(const std::string& s, const std::string& prefix) {
    return s.size() >= prefix.size() && s.compare(0, prefix.size(), prefix) == 0;
}

// ============================================================================
// Base64 decoder (for plot images uploaded as data-URIs)
// ============================================================================
static std::string base64Decode(const std::string& encoded) {
    static constexpr unsigned char T[256] = {
        64,64,64,64,64,64,64,64,64,64,64,64,64,64,64,64,
        64,64,64,64,64,64,64,64,64,64,64,64,64,64,64,64,
        64,64,64,64,64,64,64,64,64,64,64,62,64,64,64,63,
        52,53,54,55,56,57,58,59,60,61,64,64,64,64,64,64,
        64, 0, 1, 2, 3, 4, 5, 6, 7, 8, 9,10,11,12,13,14,
        15,16,17,18,19,20,21,22,23,24,25,64,64,64,64,64,
        64,26,27,28,29,30,31,32,33,34,35,36,37,38,39,40,
        41,42,43,44,45,46,47,48,49,50,51,64,64,64,64,64,
        64,64,64,64,64,64,64,64,64,64,64,64,64,64,64,64,
        64,64,64,64,64,64,64,64,64,64,64,64,64,64,64,64,
        64,64,64,64,64,64,64,64,64,64,64,64,64,64,64,64,
        64,64,64,64,64,64,64,64,64,64,64,64,64,64,64,64,
        64,64,64,64,64,64,64,64,64,64,64,64,64,64,64,64,
        64,64,64,64,64,64,64,64,64,64,64,64,64,64,64,64,
        64,64,64,64,64,64,64,64,64,64,64,64,64,64,64,64,
        64,64,64,64,64,64,64,64,64,64,64,64,64,64,64,64
    };
    std::string out;
    out.reserve(encoded.size() * 3 / 4);
    unsigned int buf = 0;
    int bits = 0;
    for (unsigned char c : encoded) {
        if (T[c] >= 64) continue;  // skip whitespace, padding, illegal
        buf = (buf << 6) | T[c];
        bits += 6;
        if (bits >= 8) {
            bits -= 8;
            out.push_back(static_cast<char>((buf >> bits) & 0xFF));
        }
    }
    return out;
}

// Lower-case copy (host names and file names are compared case-insensitively).
static std::string toLowerCopy(std::string s) {
    std::transform(s.begin(), s.end(), s.begin(), [](unsigned char c) { return std::tolower(c); });
    return s;
}

// ============================================================================
// MIME type helper
// ============================================================================
static std::string getMimeType(const std::string& path) {
    const std::string p = toLowerCopy(path);
    if (endsWith(p, ".html")) return "text/html";
    if (endsWith(p, ".css"))  return "text/css";
    if (endsWith(p, ".js"))   return "application/javascript";
    if (endsWith(p, ".mjs"))  return "application/javascript";
    if (endsWith(p, ".json")) return "application/json";
    if (endsWith(p, ".svg"))  return "image/svg+xml";
    if (endsWith(p, ".png"))  return "image/png";
    if (endsWith(p, ".jpg") || endsWith(p, ".jpeg")) return "image/jpeg";
    if (endsWith(p, ".webp")) return "image/webp";
    if (endsWith(p, ".ico"))  return "image/x-icon";
    if (endsWith(p, ".woff")) return "font/woff";
    if (endsWith(p, ".woff2")) return "font/woff2";
    if (endsWith(p, ".ttf")) return "font/ttf";
    if (endsWith(p, ".map")) return "application/json";
    return "application/octet-stream";
}

// ============================================================================
// Dashboard files
// ============================================================================
static constexpr std::size_t kMaxDashboardAssetBytes = std::size_t(10) << 20;

// An asset name is also written into JSON answers: it must be UTF-8 text without control characters.
static bool isAcceptedAssetName(const std::string& file) {
    if (!isValidDashboardAssetName(file)) return false;
    if (std::any_of(file.begin(), file.end(), [](unsigned char c) { return c < 0x20 || c == 0x7f; })) return false;
    try {
        checkUtf8Text("asset name", file);
    } catch (const ZipBundleError&) {
        return false;
    }
    return true;
}

// plots.json: {"plots": [...]} or the bare array; each plot has a usable string "id" and, if any, a string "title".
static void checkSavedPlots(const json& doc) {
    const json& plots = doc.is_object() && doc.contains("plots") ? doc["plots"] : doc;
    if (!plots.is_array()) throw std::runtime_error("Expected {\"plots\": [...]}");
    for (const auto& p : plots) {
        if (!p.is_object() || !p.contains("id") || !p["id"].is_string() ||
            !isValidDashboardName(p["id"].get<std::string>()) || (p.contains("title") && !p["title"].is_string()))
            throw std::runtime_error("Each saved plot is an object with a string \"id\" (letters, digits, '_' or "
                                     "'-') and, if any, a string \"title\"");
    }
}

static bool isSavedPlotsText(const std::string& text) {
    try {
        checkSavedPlots(json::parse(text));
    } catch (const std::exception&) {
        return false;
    }
    return true;
}

// ============================================================================
// Inferred variable data (extracted from IR after solve)
// ============================================================================
struct InferredVariable {
    std::string name;
    double value = 0.0;
    std::string inferredProperty;  // "T", "P", "H", "S", "D", "Q", etc.
    std::string inferredFluid;     // "Water", "R134a", etc.
    std::string units;             // "[K]", "[Pa]", etc.
    bool isArray = false;
};

/// Verdict of the last solve, after the verification of its solution: the status of the dashboard data.
struct SolveVerdict {
    std::string state;     ///< "solved" or "failed"; empty until a solve has ended.
    std::string message;
    std::string solvedAt;  ///< ISO 8601 UTC.
};

// ============================================================================
// Snapshot for Back button (one-level undo for model loading)
// ============================================================================
struct SessionSnapshot {
    std::string eescodeContent;
    std::string solvedCode;
    std::string initialsContent;
    std::string solContent;
    std::string confContent;
    std::string openFilePath;
    std::string modelName;
    std::string modelTitle;
    std::string libraryId;
    std::string debugDir;
    bool hasResult = false;
    SolveVerdict verdict;
    std::string parametricResult;
    std::string integralResult;
    std::string integralCSV;
    std::string integralCsvName;
    SolveResult lastResult;
    CoolSolveRunner::PipelineTiming lastTiming;
    std::vector<InferredVariable> inferredVariables;
    std::map<std::string, std::string> lookupTableCSVs;  // name → CSV content
    std::map<std::string, std::string> projectFiles;
    std::vector<std::string> modelFluids;
    std::string latexReportContent;
    bool latexReportAvailable = false;
    std::string diagramDefinitions;
    json diagramStates;
    std::map<std::string, std::string> dashboards;
    std::map<std::string, std::string> dashboardAssets;
    std::string savedPlots;
};

// ============================================================================
// Session state
// ============================================================================
struct Session {
    std::string sessionId;                      // 32-hex-char session identifier (for /d/{sid}/... and BroadcastChannel)
    // The model source and the last .sol output are replaced by requests and the solve thread while
    // others read them: only through eescode()/sol(), which copy under textMutex.
    mutable std::mutex textMutex;
    std::string eescodeText;                    // Current .eescode source
    std::string solvedCode;                     // The source of the last solve, or of the model as loaded (with its .sol)
    std::string solText;                        // Last .sol output
    std::string initialsContent;                // Current .initials content
    std::string confContent;                    // coolsolve.conf content

    // Lookup tables: table name → CSV content (no path, pure data)
    std::map<std::string, std::string> lookupTableCSVs;

    // The other .eescode files of the project when the model is not a file on disk (an uploaded ZIP):
    // file name → content. The `$INCLUDE`s of the model find them (includeResolverFor).
    std::map<std::string, std::string> projectFiles;
    
    std::string openFilePath;                   // Path of currently open .eescode file
    std::string modelName;                      // User-facing model name (for ZIP filename and page title)
    std::string modelTitle;                     // Title of a library model, empty otherwise
    std::string libraryId;                      // ID ("CSL-0012") when the model was opened from the library
    std::chrono::steady_clock::time_point lastAccess = std::chrono::steady_clock::now();  // SessionManager only
    
    fs::path tempDir;                               // Session temp directory
    std::string debugDir;                           // Last debug output directory
    
    // Snapshot for Back button
    std::unique_ptr<SessionSnapshot> previousState;
    
    // Solve state
    std::atomic<bool> solving{false};
    std::atomic<bool> solveFinished{true};
    std::atomic<bool> cancelRequested{false};
    
    // Last solve result (protected by mutex)
    std::mutex resultMutex;
    SolveResult lastResult;
    CoolSolveRunner::PipelineTiming lastTiming;
    DiagnosticCollector lastDiagnostics;
    bool hasResult = false;
    SolveVerdict verdict;
    
    // Inferred variable data (for thermodynamic diagrams)
    std::vector<InferredVariable> inferredVariables;
    std::vector<std::string> modelFluids;  // unique fluids in the model
    
    // SSE progress events (protected by mutex + condition variable)
    std::mutex progressMutex;
    std::condition_variable progressCV;
    std::vector<std::string> progressEvents;
    
    // Last parametric study result (JSON string, protected by mutex)
    std::mutex parametricMutex;
    std::string lastParametricResult;

    // Last integral (INTEGRAL/$IntegralTable) trajectory: columnar JSON + CSV
    // text, produced by the same solve that generates lastResult. Protected by
    // integralMutex. Empty when the model is not a dynamic (INTEGRAL) model.
    std::mutex integralMutex;
    std::string lastIntegralResult;   // columnar JSON (integralTable object)
    std::string lastIntegralCSV;      // full trajectory CSV text
    std::string lastIntegralCsvName;  // e.g. "model-integral.csv"
    
    // LaTeX report content (generated after solve when enableLatexReport is true)
    std::string latexReportContent;
    bool latexReportAvailable = false;  // true when a LaTeX report was generated for the current solve

    // The diagram definitions of the model (diagrams.json, docs/coolplot_integration.md §3.4): JSON text, empty
    // when the model has none. Kept with the model: in the ZIP bundle and in the snapshot of Back.
    std::mutex diagramMutex;
    std::string diagramDefinitions;
    // The thermodynamic states of the last solved model by fluid (diagram/states.h, GET /api/v1/diagram/states):
    // computed with the inferred variables, kept and reset with them; under diagramMutex
    json diagramStates;

    // Dashboards (`dashboards/*.html`, `dashboards/assets/*`) and saved plots (`plots.json`).
    std::mutex dashboardMutex;
    std::map<std::string, std::string> dashboards;       // name -> HTML source
    std::map<std::string, std::string> dashboardAssets;  // filename -> raw bytes
    std::string savedPlots;                              // JSON text of plots.json

    std::string eescode() const {
        std::lock_guard<std::mutex> lock(textMutex);
        return eescodeText;
    }
    void setEescode(std::string text) {
        std::lock_guard<std::mutex> lock(textMutex);
        eescodeText = std::move(text);
    }
    void setSolvedCode(std::string text) {
        std::lock_guard<std::mutex> lock(textMutex);
        solvedCode = std::move(text);
    }
    /// The source of a model that is opened: its .sol, if any, belongs to it.
    void loadEescode(const std::string& text) {
        setEescode(text);
        setSolvedCode(text);
    }
    bool changedSinceSolve() const {
        std::lock_guard<std::mutex> lock(textMutex);
        return eescodeText != solvedCode;
    }
    std::string sol() const {
        std::lock_guard<std::mutex> lock(textMutex);
        return solText;
    }
    void setSol(std::string text) {
        std::lock_guard<std::mutex> lock(textMutex);
        solText = std::move(text);
    }

    // Drop everything that belongs to the current model (New, Open, library open). The caller saves
    // the Back snapshot first and sets the new model's content afterwards.
    void clearModel() {
        loadEescode({});
        setSol({});
        initialsContent.clear();
        confContent.clear();
        openFilePath.clear();
        modelName.clear();
        modelTitle.clear();
        libraryId.clear();
        debugDir.clear();
        // Lookup tables must not accumulate when the user opens another model.
        lookupTableCSVs.clear();
        projectFiles.clear();
        inferredVariables.clear();
        modelFluids.clear();
        latexReportContent.clear();
        latexReportAvailable = false;
        {
            std::lock_guard<std::mutex> lock(diagramMutex);
            diagramDefinitions.clear();
            diagramStates = json();
        }
        {
            std::lock_guard<std::mutex> lock(dashboardMutex);
            dashboards.clear();
            dashboardAssets.clear();
            savedPlots.clear();
        }
        {
            std::lock_guard<std::mutex> lock(resultMutex);
            hasResult = false;
            lastResult = SolveResult{};
            lastTiming = CoolSolveRunner::PipelineTiming{};
            verdict = {};
        }
        {
            std::lock_guard<std::mutex> lock(integralMutex);
            lastIntegralResult.clear();
            lastIntegralCSV.clear();
            lastIntegralCsvName.clear();
        }
        {
            std::lock_guard<std::mutex> lock(parametricMutex);
            lastParametricResult.clear();
        }
    }

    // Save current state as snapshot (for Back button)
    void saveSnapshot() {
        auto snap = std::make_unique<SessionSnapshot>();
        snap->eescodeContent = eescode();
        {
            std::lock_guard<std::mutex> lock(textMutex);
            snap->solvedCode = solvedCode;
        }
        snap->initialsContent = initialsContent;
        snap->solContent = sol();
        snap->confContent = confContent;
        snap->openFilePath = openFilePath;
        snap->modelName = modelName;
        snap->modelTitle = modelTitle;
        snap->libraryId = libraryId;
        snap->debugDir = debugDir;
        snap->inferredVariables = inferredVariables;
        snap->modelFluids = modelFluids;
        snap->latexReportContent = latexReportContent;
        snap->latexReportAvailable = latexReportAvailable;
        snap->lookupTableCSVs = lookupTableCSVs;
        snap->projectFiles = projectFiles;
        {
            std::lock_guard<std::mutex> lock(diagramMutex);
            snap->diagramDefinitions = diagramDefinitions;
            snap->diagramStates = diagramStates;
        }
        {
            std::lock_guard<std::mutex> lock(dashboardMutex);
            snap->dashboards = dashboards;
            snap->dashboardAssets = dashboardAssets;
            snap->savedPlots = savedPlots;
        }
        {
            std::lock_guard<std::mutex> lock(resultMutex);
            snap->hasResult = hasResult;
            snap->verdict = verdict;
            if (hasResult) {
                snap->lastResult = lastResult;
                snap->lastTiming = lastTiming;
            }
        }
        {
            std::lock_guard<std::mutex> lock(integralMutex);
            snap->integralResult = lastIntegralResult;
            snap->integralCSV = lastIntegralCSV;
            snap->integralCsvName = lastIntegralCsvName;
        }
        {
            std::lock_guard<std::mutex> lock(parametricMutex);
            snap->parametricResult = lastParametricResult;
        }
        previousState = std::move(snap);
    }
    
    // Restore state from snapshot (Back button)
    bool restoreSnapshot() {
        if (!previousState) return false;
        setEescode(previousState->eescodeContent);
        setSolvedCode(previousState->solvedCode);
        initialsContent = previousState->initialsContent;
        setSol(previousState->solContent);
        confContent = previousState->confContent;
        openFilePath = previousState->openFilePath;
        modelName = previousState->modelName;
        modelTitle = previousState->modelTitle;
        libraryId = previousState->libraryId;
        debugDir = previousState->debugDir;
        inferredVariables = previousState->inferredVariables;
        modelFluids = previousState->modelFluids;
        latexReportContent = previousState->latexReportContent;
        latexReportAvailable = previousState->latexReportAvailable;
        lookupTableCSVs = previousState->lookupTableCSVs;
        projectFiles = previousState->projectFiles;
        {
            std::lock_guard<std::mutex> lock(diagramMutex);
            diagramDefinitions = previousState->diagramDefinitions;
            diagramStates = previousState->diagramStates;
        }
        {
            std::lock_guard<std::mutex> lock(dashboardMutex);
            dashboards = previousState->dashboards;
            dashboardAssets = previousState->dashboardAssets;
            savedPlots = previousState->savedPlots;
        }
        {
            std::lock_guard<std::mutex> lock(resultMutex);
            hasResult = previousState->hasResult;
            verdict = previousState->verdict;
            if (previousState->hasResult) {
                lastResult = previousState->lastResult;
                lastTiming = previousState->lastTiming;
            } else {
                lastResult = SolveResult{};
                lastTiming = CoolSolveRunner::PipelineTiming{};
            }
        }
        {
            std::lock_guard<std::mutex> lock(integralMutex);
            lastIntegralResult = previousState->integralResult;
            lastIntegralCSV = previousState->integralCSV;
            lastIntegralCsvName = previousState->integralCsvName;
        }
        {
            std::lock_guard<std::mutex> lock(parametricMutex);
            lastParametricResult = previousState->parametricResult;
        }
        previousState.reset();
        return true;
    }
    
    void addProgressEvent(const std::string& event) {
        {
            std::lock_guard<std::mutex> lock(progressMutex);
            progressEvents.push_back(event);
        }
        progressCV.notify_all();
    }
    
    std::vector<std::string> consumeProgressEvents() {
        std::lock_guard<std::mutex> lock(progressMutex);
        auto events = std::move(progressEvents);
        progressEvents.clear();
        return events;
    }
    
    // Wait for new events or solve completion, with timeout
    std::vector<std::string> waitForEvents(int timeoutMs = 100) {
        std::unique_lock<std::mutex> lock(progressMutex);
        if (progressEvents.empty()) {
            progressCV.wait_for(lock, std::chrono::milliseconds(timeoutMs));
        }
        auto events = std::move(progressEvents);
        progressEvents.clear();
        return events;
    }
};

// ============================================================================
// Session management for multi-user support
// ============================================================================

class SessionManager {
    std::map<std::string, std::shared_ptr<Session>> sessions_;
    std::mutex mutex_;
    std::chrono::steady_clock::time_point lastSweep_ = std::chrono::steady_clock::now();
    static constexpr std::chrono::hours kIdleLimit{24};
    static constexpr std::chrono::minutes kSweepInterval{10};

    /// Drop the sessions idle for more than kIdleLimit (no solve running) and their temp folder.
    /// Every browser tab opened from the library has its own session, so they must not pile up.
    /// An open GUI tab is never idle: it calls POST /api/v1/keepalive (App.tsx).
    void sweepIdle(std::chrono::steady_clock::time_point now) {
        if (now - lastSweep_ < kSweepInterval) return;
        lastSweep_ = now;
        for (auto it = sessions_.begin(); it != sessions_.end();) {
            const auto& s = it->second;
            if (now - s->lastAccess > kIdleLimit && !s->solving) {
                std::error_code ec;
                fs::remove_all(s->tempDir, ec);
                it = sessions_.erase(it);
            } else {
                ++it;
            }
        }
    }
public:
    std::shared_ptr<Session> getOrCreate(const std::string& sessionId) {
        std::lock_guard<std::mutex> lock(mutex_);
        const auto now = std::chrono::steady_clock::now();
        auto it = sessions_.find(sessionId);
        if (it == sessions_.end()) {
            auto s = std::make_shared<Session>();
            s->sessionId = sessionId;
            s->tempDir = fs::temp_directory_path() / "coolsolve_sessions" / sessionId;
            fs::create_directories(s->tempDir);
            it = sessions_.emplace(sessionId, std::move(s)).first;
        }
        // Touched before the sweep: a request never evicts the session it is made for
        it->second->lastAccess = now;
        std::shared_ptr<Session> session = it->second;
        sweepIdle(now);
        return session;
    }

    std::shared_ptr<Session> find(const std::string& sessionId) {
        std::lock_guard<std::mutex> lock(mutex_);
        auto it = sessions_.find(sessionId);
        if (it == sessions_.end()) return nullptr;
        it->second->lastAccess = std::chrono::steady_clock::now();
        return it->second;
    }
};

/// A session id names a temp folder, so only the ids this server generates are accepted:
/// 32 lowercase hex digits (see generateSessionId).
static bool isValidSessionId(const std::string& id) {
    if (id.size() != 32) return false;
    return std::all_of(id.begin(), id.end(), [](char c) { return (c >= '0' && c <= '9') || (c >= 'a' && c <= 'f'); });
}

static std::string getCookieValue(const httplib::Request& req, const std::string& name) {
    auto range = req.headers.equal_range("Cookie");
    for (auto it = range.first; it != range.second; ++it) {
        size_t pos = 0;
        const auto& c = it->second;
        while (pos < c.size()) {
            while (pos < c.size() && (c[pos] == ' ' || c[pos] == ';')) pos++;
            auto eq = c.find('=', pos);
            if (eq == std::string::npos) break;
            auto semi = c.find(';', eq);
            if (semi == std::string::npos) semi = c.size();
            if (c.substr(pos, eq - pos) == name)
                return c.substr(eq + 1, semi - eq - 1);
            pos = semi + 1;
        }
    }
    return "";
}

static std::string generateSessionId() {
    static const char hex[] = "0123456789abcdef";
    std::random_device rd;
    std::mt19937 gen(rd());
    std::uniform_int_distribution<> dis(0, 15);
    std::string id;
    id.reserve(32);
    for (int i = 0; i < 32; i++) id += hex[dis(gen)];
    return id;
}

// ============================================================================
// Client IP extraction (usage log)
// ============================================================================

// Resolve the originating client IP. When the server runs behind a reverse
// proxy (see docs/deployment_ubuntu_apache.md), Apache appends the real
// client address to X-Forwarded-For and remote_addr is only the proxy.
static std::string getClientIP(const httplib::Request& req) {
    auto it = req.headers.find("X-Forwarded-For");
    if (it != req.headers.end() && !it->second.empty()) {
        // The first entry in the (comma-separated) list is the client.
        const std::string& value = it->second;
        std::size_t comma = value.find(',');
        std::string ip = (comma == std::string::npos) ? value : value.substr(0, comma);
        // Trim surrounding whitespace
        std::size_t b = ip.find_first_not_of(" \t");
        std::size_t e = ip.find_last_not_of(" \t");
        if (b != std::string::npos) return ip.substr(b, e - b + 1);
        return ip;
    }
    return req.remote_addr;
}

// ============================================================================
// Cross-site request guard
// ============================================================================

/// The host the browser used according to X-Forwarded-Host, empty without one. A chain of
/// proxies lists several: the first one is the browser's.
static std::string forwardedHost(const httplib::Request& req) {
    std::string forwarded = req.get_header_value("X-Forwarded-Host");
    const auto comma = forwarded.find(',');
    if (comma != std::string::npos) forwarded.erase(comma);
    const auto b = forwarded.find_first_not_of(" \t");
    const auto e = forwarded.find_last_not_of(" \t");
    return b == std::string::npos ? std::string() : forwarded.substr(b, e - b + 1);
}

/// True when the request was not sent by a page of another web site.
///
/// Browsers add an Origin header ("https://host[:port]") to every POST, PUT and DELETE.
/// It must name the host the request was sent to: the Host header, or X-Forwarded-Host
/// when a proxy rewrote Host (the Vite dev server, gui/vite.config.ts; Apache sets it
/// too). A page of another site cannot set X-Forwarded-Host on a cross-site request
/// without a CORS preflight, which this server never grants. Clients that are not
/// browsers (curl, Python scripts, the API tests) send no Origin and are not affected.
static bool isSameOriginRequest(const httplib::Request& req) {
    const std::string origin = req.get_header_value("Origin");
    if (origin.empty()) return true;
    const auto schemeEnd = origin.find("://");
    if (schemeEnd == std::string::npos) return false;   // "null" (sandboxed page, file://)
    std::string originHost = origin.substr(schemeEnd + 3);
    const auto slash = originHost.find('/');
    if (slash != std::string::npos) originHost.erase(slash);
    originHost = toLowerCopy(originHost);
    if (originHost.empty()) return false;

    if (toLowerCopy(req.get_header_value("Host")) == originHost) return true;
    return toLowerCopy(forwardedHost(req)) == originHost;
}

/// Host name of a Host header value, lower case: "Example.com:8550" -> "example.com",
/// "[::1]:8550" -> "[::1]", "localhost." -> "localhost".
static std::string hostNameOf(const std::string& hostHeader) {
    std::string name = hostHeader;
    if (!name.empty() && name[0] == '[') {
        const auto close = name.find(']');
        if (close != std::string::npos) name.erase(close + 1);   // keep the brackets
    } else {
        const auto colon = name.find(':');
        if (colon != std::string::npos) name.erase(colon);
    }
    if (!name.empty() && name.back() == '.') name.pop_back();
    return toLowerCopy(name);
}

/// True for a dotted IPv4 address ("192.168.1.5"): four groups of 1 to 3 digits, each 255 or less.
static bool isIPv4Literal(const std::string& name) {
    int groups = 0;
    std::size_t pos = 0;
    while (groups < 4) {
        std::size_t digits = 0;
        int value = 0;
        while (pos < name.size() && name[pos] >= '0' && name[pos] <= '9' && digits < 3) {
            value = value * 10 + (name[pos] - '0');
            ++pos;
            ++digits;
        }
        if (digits == 0 || value > 255) return false;
        ++groups;
        if (groups < 4) {
            if (pos >= name.size() || name[pos] != '.') return false;
            ++pos;
        }
    }
    return pos == name.size();
}

/// True for a bracketed IPv6 address as it appears in a Host header ("[::1]", "[fe80::1%25eth0]").
static bool isIPv6Literal(const std::string& name) {
    if (name.size() < 4 || name.front() != '[' || name.back() != ']') return false;
    return std::all_of(name.begin() + 1, name.end() - 1, [](char c) {
        return (c >= '0' && c <= '9') || (c >= 'a' && c <= 'f') || c == ':' || c == '.' || c == '%';
    });
}

/// True for a host name the server always answers to: "localhost" or an IP address.
static bool isLocalhostOrIPLiteral(const std::string& name) {
    return name == "localhost" || isIPv4Literal(name) || isIPv6Literal(name);
}

/// True when the Host header names this server: "localhost", an IP address, or a name
/// given with --allowed-host.
///
/// This stops DNS rebinding: a page of attacker.example whose DNS record is switched to
/// 127.0.0.1 can reach this server from the user's browser, and to the browser that is
/// the same origin, so the cross-site guard below cannot tell. Its requests still carry
/// "Host: attacker.example", a name this server does not answer to. A rebinding attack
/// always needs a name, never an IP address, so IP addresses are always accepted.
static bool isAllowedHostHeader(const httplib::Request& req, const std::vector<std::string>& allowedHosts) {
    const std::string header = req.get_header_value("Host");
    if (header.empty()) return true;   // HTTP/1.0 clients; browsers always send Host
    const std::string name = hostNameOf(header);
    if (isLocalhostOrIPLiteral(name)) return true;
    for (const auto& allowed : allowedHosts) {
        if (hostNameOf(allowed) == name) return true;
    }
    return false;
}

// ============================================================================
// Helper: Read file to string
// ============================================================================

/// The main .eescode file of an uploaded ZIP (see /api/v1/files/upload); empty when it has none.
static std::string pickMainEescode(const std::map<std::string, std::string>& files, const std::string& zipStem) {
    std::vector<std::string> models;
    for (const auto& [name, _] : files)
        if (endsWith(name, ".eescode") && !startsWith(name, "debug_output/")) models.push_back(name);
    if (models.size() <= 1) return models.empty() ? "" : models.front();
    for (const auto& name : models)
        if (toLowerCopy(fs::path(name).stem().string()) == toLowerCopy(zipStem)) return name;

    std::set<std::string> included;   // file names (lower case) named by an $INCLUDE line
    for (const auto& name : models) {
        std::istringstream lines(files.at(name));
        std::string line;
        while (std::getline(lines, line)) {
            const auto start = line.find_first_not_of(" \t");
            if (start == std::string::npos || toLowerCopy(line.substr(start, 8)) != "$include") continue;
            std::string target, error;
            if (parseIncludeName(line.substr(start + 8), target, error)) included.insert(toLowerCopy(target + ".eescode"));
        }
    }
    std::string firstRoot;
    for (const auto& name : models) {
        if (included.count(toLowerCopy(fs::path(name).filename().string()))) continue;
        const std::string stem = fs::path(name).replace_extension().string();
        if (files.count(stem + ".initials") || files.count(stem + ".sol")) return name;
        if (firstRoot.empty()) firstRoot = name;
    }
    return firstRoot.empty() ? models.front() : firstRoot;
}

static std::string readFileToString(const std::string& path) {
    std::ifstream f(path, std::ios::binary);
    if (!f.is_open()) return "";
    std::stringstream ss;
    ss << f.rdbuf();
    return ss.str();
}

// ============================================================================
// Helpers: Load diagrams.json, plots.json, dashboards/*.html, dashboards/assets/* from disk
// ============================================================================
struct DashboardFiles {
    std::map<std::string, std::string> html;    // name -> source
    std::map<std::string, std::string> assets;  // filename -> raw bytes
};

// dashboards/*.html and dashboards/assets/* of the model folder `dir`. What cannot be read or served
// is left out: an unreadable folder must not stop the model from opening.
static DashboardFiles readDashboardFolder(const fs::path& dir) {
    DashboardFiles files;
    const fs::path dashDir = dir / "dashboards";
    std::error_code ec;
    for (const auto& entry : fs::directory_iterator(dashDir, ec)) {
        if (!entry.is_regular_file(ec)) continue;
        auto p = entry.path();
        if (toLowerCopy(p.extension().string()) != ".html") continue;
        std::string name = p.stem().string();
        if (!isValidDashboardName(name)) continue;
        std::string html = readFileToString(p.string());
        try {
            checkUtf8Text(p.filename().string(), html);
            files.html[name] = std::move(html);
        } catch (const ZipBundleError&) {}
    }
    for (const auto& entry : fs::directory_iterator(dashDir / "assets", ec)) {
        if (!entry.is_regular_file(ec)) continue;
        std::string fname = entry.path().filename().string();
        if (!isAcceptedAssetName(fname)) continue;
        files.assets[fname] = readFileToString(entry.path().string());
    }
    return files;
}

static void loadDashboardsFromDisk(Session& session, const fs::path& dir) {
    if (dir.empty() || !fs::exists(dir) || !fs::is_directory(dir)) return;

    // diagrams.json
    fs::path diagPath = dir / "diagrams.json";
    if (fs::is_regular_file(diagPath)) {
        std::string txt = readFileToString(diagPath.string());
        try {
            diagram::checkDefinitions(json::parse(txt));
            std::lock_guard<std::mutex> lock(session.diagramMutex);
            session.diagramDefinitions = txt;
        } catch (...) {}
    }

    // plots.json
    fs::path plotsPath = dir / "plots.json";
    if (fs::is_regular_file(plotsPath)) {
        std::string txt = readFileToString(plotsPath.string());
        if (isSavedPlotsText(txt)) {
            std::lock_guard<std::mutex> lock(session.dashboardMutex);
            session.savedPlots = txt;
        }
    }

    DashboardFiles files = readDashboardFolder(dir);
    std::lock_guard<std::mutex> lock(session.dashboardMutex);
    session.dashboards = std::move(files.html);
    session.dashboardAssets = std::move(files.assets);
}

// ============================================================================
// Helper: Write string to file
// ============================================================================
static bool writeStringToFile(const std::string& path, const std::string& content) {
    std::ofstream f(path);
    if (!f.is_open()) return false;
    f << content;
    return f.good();
}

// ============================================================================
// Helper: Auto-discover companion files for an .eescode file
// ============================================================================
static void discoverCompanionFiles(Session& session) {
    if (session.openFilePath.empty()) return;
    
    fs::path eesPath(session.openFilePath);
    fs::path dir = eesPath.parent_path();
    std::string stem = eesPath.stem().string();
    
    // .initials
    fs::path initialsPath = dir / (stem + ".initials");
    if (fs::exists(initialsPath)) {
        session.initialsContent = readFileToString(initialsPath.string());
    }
    
    // .sol
    fs::path solPath = dir / (stem + ".sol");
    if (fs::exists(solPath)) {
        session.setSol(readFileToString(solPath.string()));
    }
    
    // coolsolve.conf
    fs::path confPath = dir / "coolsolve.conf";
    if (fs::exists(confPath)) {
        session.confContent = readFileToString(confPath.string());
    }

    // Scan the model's directory for companion lookup CSVs following the
    // convention "<stem>-<tableName>.csv".  The part after the first hyphen
    // is the table name (the key used in LOOKUP / INTERPOLATE).  Files that
    // do not match this pattern are ignored.
    if (fs::exists(dir) && fs::is_directory(dir)) {
        const std::string prefix = stem + "-";
        for (const auto& entry : fs::directory_iterator(dir)) {
            if (!entry.is_regular_file()) continue;
            auto p = entry.path();
            if (p.extension() != ".csv") continue;
            std::string fileStem = p.stem().string();
            if (fileStem.size() <= prefix.size() ||
                fileStem.compare(0, prefix.size(), prefix) != 0) {
                continue;
            }
            std::string tableName = fileStem.substr(prefix.size());
            session.lookupTableCSVs[tableName] = readFileToString(p.string());
        }
    }

    // Companion diagrams.json, plots.json, dashboards/*.html, dashboards/assets/*
    loadDashboardsFromDisk(session, dir);
}

// ============================================================================
// Helper: start loading another model into a session
// ============================================================================
// Saves the Back snapshot and drops everything that belongs to the previous model
// (companion files, lookup tables, results). The caller then sets the new model's
// content. Shared by "open a file from disk" and "open a library model".
static void beginModel(Session& session) {
    session.saveSnapshot();
    session.clearModel();
}

// ============================================================================
// Helpers: $INCLUDE (CS-FEAT-IMPORT)
// ============================================================================
// Where the `$INCLUDE`s of the session's model find their files (include_resolver.h): the folder of a
// model opened from the library, the folder of the file given on the command line, or else the other
// .eescode files of an uploaded ZIP (none for a new model), whose tables are the session's tables
// `<stem>-<table>` (the names a ZIP upload gives them). The resolver holds copies: it can be used by a
// solve thread while the session changes.
static std::shared_ptr<const IncludeResolver> includeResolverFor(const Session& session) {
    if (!session.libraryId.empty())
        return IncludeResolver::forLibraryModel(session.libraryId, session.modelName + ".eescode", &embeddedLibrary());
    if (!session.openFilePath.empty()) {
        const fs::path path(session.openFilePath);
        return IncludeResolver::forDirectory(path.parent_path().string(), path.filename().string(), &embeddedLibrary());
    }
    return IncludeResolver::forFiles(session.projectFiles, session.lookupTableCSVs, "", &embeddedLibrary());
}

/// The CoolProp backend of the session's model (`coolpropBackend` of its coolsolve.conf, "HEOS" without one): the
/// Diagrams tab draws the fluid with the backend the solver uses (docs/coolplot_integration.md §2).
static std::string sessionCoolPropBackend(const Session& session) {
    if (session.confContent.empty()) return "HEOS";
    static std::mutex confMutex;  // one file per session, read by loadSolverOptionsFromFile
    std::lock_guard<std::mutex> lock(confMutex);
    const fs::path conf = session.tempDir / "diagram_coolsolve.conf";
    std::error_code ec;
    fs::create_directories(session.tempDir, ec);
    SolverOptions options;
    if (writeStringToFile(conf.string(), session.confContent)) loadSolverOptionsFromFile(conf.string(), options);
    return options.coolpropConfig.backend.empty() ? "HEOS" : options.coolpropConfig.backend;
}

/// The `$INCLUDE` directives of the model itself (not those of the included files), for the GUI.
static json includesToJSON(const std::vector<IncludeInfo>& includes) {
    json out = json::array();
    for (const auto& inc : includes) {
        if (!inc.includedBy.empty()) continue;
        json nested = json::array();
        for (const auto& other : includes)
            if (other.includedBy == inc.source.describe()) nested.push_back(other.source.describe());
        out.push_back({{"line", inc.line},
                       {"name", inc.source.name},
                       {"file", inc.source.fileName},
                       {"origin", inc.source.fromLibrary ? "library" : "project"},
                       {"libraryId", inc.source.libraryId},
                       {"description", inc.source.describe()},
                       {"routines", inc.routines},
                       {"nested", nested}});
    }
    return out;
}

/// Load a library model folder into a session (POST /api/v1/library/open, and an included library model
/// opened in its own tab).
static void loadLibraryModelInto(Session& session, const LibraryModel& model) {
    session.libraryId = model.id;
    session.modelName = fs::path(model.file).stem().string();
    session.modelTitle = model.title;
    session.loadEescode(model.eescode);
    session.initialsContent = model.initials;
    session.setSol(model.sol);
    session.confContent = model.conf;
    session.lookupTableCSVs = model.tables;
    session.openFilePath.clear();  // the model lives in the binary, not on disk
    {
        std::lock_guard<std::mutex> lock(session.diagramMutex);
        session.diagramDefinitions.clear();
        if (!model.diagramsJson.empty()) {
            try {
                diagram::checkDefinitions(json::parse(model.diagramsJson));
                session.diagramDefinitions = model.diagramsJson;
            } catch (...) {}
        }
    }
    {
        std::lock_guard<std::mutex> lock(session.dashboardMutex);
        session.savedPlots = isSavedPlotsText(model.plotsJson) ? model.plotsJson : std::string();
        session.dashboards = model.dashboards;
        session.dashboardAssets = model.dashboardAssets;
    }
}

// ============================================================================
// Helper: Build JSON from solve result
// ============================================================================
static json solveResultToJSON(const SolveResult& result, const CoolSolveRunner::PipelineTiming& timing,
                              const DiagnosticCollector* runnerDiag = nullptr) {
    json j;
    j["success"] = result.success;
    j["status"] = statusToString(result.status);
    j["errorMessage"] = result.errorMessage;
    j["totalIterations"] = result.totalIterations;
    j["blocksEvaluated"] = result.blocksEvaluated;
    j["totalTimeMs"] = std::chrono::duration_cast<std::chrono::milliseconds>(result.totalTime).count();
    
    // Timing breakdown
    j["timing"] = {
        {"coolprop_warmup_ms", timing.coolprop_warmup_time_ms},
        {"parse_ms", timing.parse_time_ms},
        {"ir_ms", timing.ir_time_ms},
        {"infer_ms", timing.infer_time_ms},
        {"analysis_ms", timing.analysis_time_ms},
        {"solve_ms", timing.solve_time_ms},
        {"total_ms", timing.total_time_ms}
    };
    
    // Variables
    json vars = json::object();
    for (const auto& [name, val] : result.variables) {
        if (result.isStringVariable(name)) continue;
        vars[name] = val;
    }
    j["variables"] = vars;
    
    // String variables
    json strVars = json::object();
    for (const auto& [name, val] : result.stringVariables) {
        strVars[name] = val;
    }
    j["stringVariables"] = strVars;
    
    // Per-block results
    json blocks = json::array();
    for (const auto& br : result.blockResults) {
        json blockObj;
        blockObj["id"] = br.id;
        blockObj["success"] = br.success;
        blockObj["status"] = statusToString(br.status);
        blockObj["iterations"] = br.iterations;
        blockObj["maxResidual"] = br.maxResidual;
        blockObj["errorMessage"] = br.errorMessage;
        blocks.push_back(blockObj);
    }
    j["blockResults"] = blocks;
    
    if (!result.detailedError.empty()) {
        j["detailedError"] = result.detailedError;
    }
    
    // Diagnostics from all phases
    if (runnerDiag && runnerDiag->size() > 0) {
        json diagArray = json::array();
        // Summarize C001 CoolProp warnings instead of listing each one
        std::map<std::string, int> c001Counts;
        int totalC001 = 0;
        for (const auto& d : runnerDiag->items()) {
            if (d.code == "C001") {
                c001Counts[d.message]++;
                totalC001++;
                continue;  // Don't add individually
            }
            json dj;
            dj["severity"] = severityToString(d.severity);
            dj["code"] = d.code;
            dj["message"] = d.message;
            dj["source"] = d.source;
            if (d.line > 0) dj["line"] = d.line;
            if (d.column > 0) dj["column"] = d.column;
            diagArray.push_back(dj);
        }
        // Add a single summary diagnostic for C001 warnings
        if (totalC001 > 0) {
            json dj;
            dj["severity"] = "warning";
            dj["code"] = "C001";
            dj["message"] = std::to_string(totalC001) + " CoolProp warning(s) during solving (" 
                          + std::to_string(c001Counts.size()) + " unique)";
            dj["source"] = "evaluator";
            diagArray.push_back(dj);
        }
        j["diagnostics"] = diagArray;
    }
    
    return j;
}

/**
 * @brief Build the JSON payload for an integral (INTEGRAL/$IntegralTable) solve.
 *
 * Returns a columnar `integralTable` object plus metadata. Empty if the model
 * had no integral table or the solve produced no rows.
 */
static json integralResultToJSON(const CoolSolveRunner& runner, const std::string& modelName) {
    json j;
    if (!runner.hasIntegralResult()) return j;
    const auto& ires = runner.getIntegralResult();
    if (ires.table.numRows() == 0) return j;

    json tbl;
    tbl["integrationVar"] = ires.table.integrationVar();
    json cols = json::array();
    json columnsObj;
    for (const auto& col : ires.table.columns()) {
        cols.push_back(col);
        columnsObj[col] = ires.table.column(col);
    }
    tbl["columns"] = cols;
    tbl["data"] = columnsObj;
    tbl["numRows"] = ires.table.numRows();
    tbl["csvName"] = (modelName.empty() ? std::string("model") : modelName) + "-integral.csv";
    tbl["totalSteps"] = ires.totalSteps;
    tbl["rejectedSteps"] = ires.rejectedSteps;
    j["integralTable"] = tbl;
    j["integralCsvName"] = tbl["csvName"];
    return j;
}

// ============================================================================
// LaTeX compilation helpers
// ============================================================================

// The compile endpoint runs the LaTeX compiler through the shell (popen). The
// program name comes from the request or from latexCompiler in the session's
// coolsolve.conf, both written by the client, so only these names are accepted:
// anything else would let a client run a command of its choice on the server.
static bool isAllowedLatexCompiler(const std::string& name) {
    return name == "pdflatex" || name == "xelatex" || name == "lualatex";
}

// A plot image uploaded for the report is written into the LaTeX build folder
// under its own name. Only plain PNG names are accepted ("thermo_diagrams.png",
// "parametric_1.png"), so that an upload can never replace report.tex or any
// other file the compiler reads.
static bool isValidPlotFileName(const std::string& name) {
    const std::string ext = ".png";
    if (name.size() <= ext.size() || name.size() > 64 || !endsWith(name, ext)) return false;
    const std::string stem = name.substr(0, name.size() - ext.size());
    return std::all_of(stem.begin(), stem.end(), [](char c) {
        return (c >= 'a' && c <= 'z') || (c >= 'A' && c <= 'Z') || (c >= '0' && c <= '9') || c == '_';
    });
}

// The build folder path is quoted on the compiler command line. It comes from the
// system temp folder and a server-generated session id, but a character that the
// shell would still interpret inside double quotes must never reach it.
static bool isShellSafePath(const std::string& path) {
    return path.find_first_of("\"$`%!\n\r") == std::string::npos;
}

// ============================================================================
// Open browser helper (cross-platform)
// ============================================================================
static void openBrowser(const std::string& url) {
#if defined(__linux__)
    std::string cmd = "xdg-open \"" + url + "\" 2>/dev/null &";
#elif defined(__APPLE__)
    std::string cmd = "open \"" + url + "\"";
#elif defined(_WIN32)
    std::string cmd = "start \"\" \"" + url + "\"";
#else
    std::string cmd = "";
#endif
    if (!cmd.empty()) {
        (void)std::system(cmd.c_str());
    }
}

// ============================================================================
// Server implementation
// ============================================================================
int startServer(const ServerOptions& options) {
    httplib::Server svr;
    SessionManager sessionMgr;

    // Resolve the usage-log path once at startup (explicit option > env var
    // > default file in the working directory).
    std::string usageLogPath = options.usageLogFile;
    if (usageLogPath.empty()) {
        const char* envPath = std::getenv("COOLSOLVE_GUI_LOG");
        if (envPath && *envPath) usageLogPath = envPath;
    }
    if (usageLogPath.empty()) usageLogPath = "coolsolve_gui.log";
    // Echo the resolved path (absolute, so a relative default is unambiguous):
    // hardened deployments often have a read-only working directory, and a
    // silently unwritable log leaves /stats permanently empty.
    {
        std::error_code pathEc;
        auto absolutePath = fs::absolute(usageLogPath, pathEc);
        // std::endl, not "\n": stdout is block-buffered when piped to the
        // systemd journal, so an unflushed line would not appear there.
        std::cout << "Usage log: " << (pathEc ? usageLogPath : absolutePath.string()) << std::endl;
    }

    // getSession: a browser tab that opted into its own instance sends its id in the
    // X-CoolSolve-Session header (or ?sid= for EventSource and downloads, which cannot set
    // headers); every other client keeps the cookie session, created if new.
    auto getSession = [&sessionMgr](const httplib::Request& req, httplib::Response& res) -> std::shared_ptr<Session> {
        std::string tabSid = req.get_header_value("X-CoolSolve-Session");
        if (tabSid.empty() && req.has_param("sid")) tabSid = req.get_param_value("sid");
        if (isValidSessionId(tabSid)) return sessionMgr.getOrCreate(tabSid);

        std::string sid = getCookieValue(req, "coolsolve_session");
        if (sid.empty() || !isValidSessionId(sid)) {
            sid = generateSessionId();
            res.set_header("Set-Cookie", "coolsolve_session=" + sid + "; Path=/; SameSite=Lax");
        }
        return sessionMgr.getOrCreate(sid);
    };
    
    // No request is larger than the largest project ZIP
    svr.set_payload_max_length(kZipBundleMaxBytes);

    // CoolProp warmup state
    std::atomic<bool> coolpropReady{false};
    
    // --- Host and cross-site guards ---
    // First, every request must name this server in its Host header (DNS rebinding, see
    // isAllowedHostHeader).
    // Then, the API serves the GUI of this same server only. In dev mode the Vite server
    // proxies /api (gui/vite.config.ts), so the browser never calls this server from another
    // origin and no CORS header is sent: a page of another web site cannot read any answer,
    // and its preflight requests (OPTIONS) are refused. A browser can still send a "simple"
    // cross-site POST without preflight (form or text/plain body), which would change the
    // model or start a solve, so every request that is not a read must be same-origin.
    // GET and HEAD pass this second guard, so a handler that changes state must never be a GET.
    // The name given with --host is the one the browser opens (see the URL printed at start-up)
    std::vector<std::string> allowedHosts = options.allowedHosts;
    {
        // An IPv6 address (it contains ':') and an IPv4 or wildcard address need no entry
        const std::string hostName = toLowerCopy(options.host);
        if (hostName.find(':') == std::string::npos && !isLocalhostOrIPLiteral(hostName)) {
            allowedHosts.push_back(hostName);
        }
    }
    svr.set_pre_routing_handler([allowedHosts](const httplib::Request& req, httplib::Response& res) {
        if (!isAllowedHostHeader(req, allowedHosts)) {
            res.status = 403;
            json j = {{"error", "Host '" + req.get_header_value("Host") + "' is not served here; "
                                "start CoolSolve with --allowed-host <name> to allow a host name"}};
            res.set_content(j.dump(), "application/json");
            return httplib::Server::HandlerResponse::Handled;
        }
        if (req.method == "GET" || req.method == "HEAD") {
            return httplib::Server::HandlerResponse::Unhandled;
        }
        if (!isSameOriginRequest(req)) {
            res.status = 403;
            json j = {{"error", "Cross-site request refused"}};
            res.set_content(j.dump(), "application/json");
            return httplib::Server::HandlerResponse::Handled;
        }
        return httplib::Server::HandlerResponse::Unhandled;
    });

    // An exception that a route does not catch: the GUI shows its message (`error`), not a bare
    // "Internal Server Error"; the server log keeps it with the route.
    svr.set_exception_handler([](const httplib::Request& req, httplib::Response& res, std::exception_ptr ep) {
        std::string what = "unknown exception";
        try {
            std::rethrow_exception(ep);
        } catch (const std::exception& e) {
            what = e.what();
        } catch (...) {
        }
        std::cerr << "[Error] " << req.method << " " << req.path << ": " << what << std::endl;
        res.status = 500;
        json j = {{"error", "Internal error (" + req.method + " " + req.path + "): " + what}};
        res.set_content(j.dump(-1, ' ', false, json::error_handler_t::replace), "application/json");
    });

    // ================================================================
    // Health check
    // ================================================================
    svr.Get("/api/v1/health", [&](const httplib::Request&, httplib::Response& res) {
        json j = {
            {"status", "ok"},
            {"coolpropReady", coolpropReady.load()}
        };
        res.set_content(j.dump(), "application/json");
    });

    // Called periodically by every open GUI tab: getSession() refreshes the session's
    // access time, so the model of a tab left open is not dropped as idle (SessionManager).
    svr.Post("/api/v1/keepalive", [&](const httplib::Request& req, httplib::Response& res) {
        getSession(req, res);
        res.status = 204;
    });

    // ================================================================
    // Initial file (for CLI-launched --gui <file.eescode>)
    // Returns the initial file path once, then clears it.
    // ================================================================
    std::string initialFilePath = options.initialFile;
    svr.Get("/api/v1/initial-file", [&initialFilePath](const httplib::Request&, httplib::Response& res) {
        if (!initialFilePath.empty() && fs::exists(initialFilePath)) {
            json j = {{"path", initialFilePath}};
            res.set_content(j.dump(), "application/json");
            initialFilePath.clear(); // serve once
        } else {
            res.status = 204; // No Content
        }
    });
    
    // ================================================================
    // Warmup endpoint
    // ================================================================
    svr.Post("/api/v1/warmup", [&](const httplib::Request&, httplib::Response& res) {
        if (!coolpropReady.load()) {
            double ms = warmupCoolProp();
            coolpropReady.store(true);
            json j = {{"warmupMs", ms}};
            res.set_content(j.dump(), "application/json");
        } else {
            json j = {{"warmupMs", 0.0}, {"message", "already warmed up"}};
            res.set_content(j.dump(), "application/json");
        }
    });
    
    // ================================================================
    // File Operations
    // ================================================================
    
    // GET /api/v1/files/eescode - Get current .eescode content
    svr.Get("/api/v1/files/eescode", [&](const httplib::Request& req, httplib::Response& res) {
        auto& session = *getSession(req, res);
        json j = {
            {"content", session.eescode()},
            {"filePath", session.openFilePath},
            {"modelName", session.modelName},
            {"libraryId", session.libraryId},
            {"changedSinceSolve", session.changedSinceSolve()}
        };
        res.set_content(j.dump(), "application/json");
    });
    
    // PUT /api/v1/files/eescode - Save .eescode content
    svr.Put("/api/v1/files/eescode", [&](const httplib::Request& req, httplib::Response& res) {
        auto& session = *getSession(req, res);
        try {
            auto body = json::parse(req.body);
            session.setEescode(body.value("content", ""));
            json j = {{"success", true}};
            res.set_content(j.dump(), "application/json");
        } catch (const std::exception& e) {
            res.status = 400;
            json j = {{"error", e.what()}};
            res.set_content(j.dump(), "application/json");
        }
    });
    
    // GET /api/v1/files/initials - Get current .initials content
    svr.Get("/api/v1/files/initials", [&](const httplib::Request& req, httplib::Response& res) {
        auto& session = *getSession(req, res);
        json j = {{"content", session.initialsContent}};
        res.set_content(j.dump(), "application/json");
    });
    
    // PUT /api/v1/files/initials - Save .initials content  
    svr.Put("/api/v1/files/initials", [&](const httplib::Request& req, httplib::Response& res) {
        auto& session = *getSession(req, res);
        try {
            auto body = json::parse(req.body);
            session.initialsContent = body.value("content", "");
            json j = {{"success", true}};
            res.set_content(j.dump(), "application/json");
        } catch (const std::exception& e) {
            res.status = 400;
            json j = {{"error", e.what()}};
            res.set_content(j.dump(), "application/json");
        }
    });
    
    // GET /api/v1/files/sol - Get .sol content
    svr.Get("/api/v1/files/sol", [&](const httplib::Request& req, httplib::Response& res) {
        auto& session = *getSession(req, res);
        json j = {{"content", session.sol()}};
        res.set_content(j.dump(), "application/json");
    });
    
    // GET /api/v1/files/conf - Get coolsolve.conf content
    svr.Get("/api/v1/files/conf", [&](const httplib::Request& req, httplib::Response& res) {
        auto& session = *getSession(req, res);
        json j = {{"content", session.confContent}};
        res.set_content(j.dump(), "application/json");
    });
    
    // PUT /api/v1/files/conf - Save coolsolve.conf content
    svr.Put("/api/v1/files/conf", [&](const httplib::Request& req, httplib::Response& res) {
        auto& session = *getSession(req, res);
        try {
            auto body = json::parse(req.body);
            session.confContent = body.value("content", "");
            json j = {{"success", true}};
            res.set_content(j.dump(), "application/json");
        } catch (const std::exception& e) {
            res.status = 400;
            json j = {{"error", e.what()}};
            res.set_content(j.dump(), "application/json");
        }
    });
    
    // POST /api/v1/files/open - Open the file given on the command line (or by the file
    // association). Only that one: a client never makes the server read a path of its choice.
    svr.Post("/api/v1/files/open", [&](const httplib::Request& req, httplib::Response& res) {
        auto& session = *getSession(req, res);
        try {
            auto body = json::parse(req.body);
            std::string filePath = body.value("path", "");

            if (filePath.empty() || filePath != options.initialFile) {
                res.status = 403;
                json j = {{"error", "Only the file given on the command line can be opened from disk; "
                                    "use Open (ZIP bundle) or the Library"}};
                res.set_content(j.dump(), "application/json");
                return;
            }
            if (!fs::exists(filePath)) {
                res.status = 404;
                json j = {{"error", "File not found: " + filePath}};
                res.set_content(j.dump(), "application/json");
                return;
            }
            
            beginModel(session);
            session.openFilePath = filePath;
            session.modelName = fs::path(filePath).stem().string();
            session.loadEescode(readFileToString(filePath));

            // Auto-discover companion files
            discoverCompanionFiles(session);
            
            json j = {
                {"success", true},
                {"filePath", filePath},
                {"modelName", session.modelName},
                {"hasInitials", !session.initialsContent.empty()},
                {"hasSol", !session.sol().empty()},
                {"hasConf", !session.confContent.empty()}
            };
            res.set_content(j.dump(), "application/json");
        } catch (const std::exception& e) {
            res.status = 400;
            json j = {{"error", e.what()}};
            res.set_content(j.dump(), "application/json");
        }
    });
    
    // ================================================================
    // New model — clear session state
    // ================================================================
    svr.Post("/api/v1/new", [&](const httplib::Request& req, httplib::Response& res) {
        auto& session = *getSession(req, res);
        bool hadContent = !session.eescode().empty();
        
        // Save snapshot for Back button (if there was content)
        if (hadContent) {
            session.saveSnapshot();
        }
        
        // Clear all model state
        if (!session.debugDir.empty()) {
            std::error_code ec;
            fs::remove_all(session.debugDir, ec);
        }
        session.clearModel();
        
        json j = {{"success", true}, {"hadContent", hadContent}};
        res.set_content(j.dump(), "application/json");
    });
    
    // ================================================================
    // Back — restore previous model state
    // ================================================================
    svr.Post("/api/v1/back", [&](const httplib::Request& req, httplib::Response& res) {
        auto& session = *getSession(req, res);
        if (!session.previousState) {
            res.status = 409;
            json j = {{"error", "No previous model to restore"}};
            res.set_content(j.dump(), "application/json");
            return;
        }
        session.restoreSnapshot();
        json j = {{"success", true}, {"modelName", session.modelName}};
        res.set_content(j.dump(), "application/json");
    });
    
    // ================================================================
    // Model name — get or set the user-facing model name
    // ================================================================
    svr.Get("/api/v1/model-name", [&](const httplib::Request& req, httplib::Response& res) {
        auto& session = *getSession(req, res);
        json j = {{"modelName", session.modelName}};
        res.set_content(j.dump(), "application/json");
    });
    
    svr.Put("/api/v1/model-name", [&](const httplib::Request& req, httplib::Response& res) {
        auto& session = *getSession(req, res);
        try {
            auto body = json::parse(req.body);
            session.modelName = body.value("modelName", "");
            json j = {{"success", true}};
            res.set_content(j.dump(), "application/json");
        } catch (const std::exception& e) {
            res.status = 400;
            json j = {{"error", e.what()}};
            res.set_content(j.dump(), "application/json");
        }
    });
    
    // ================================================================
    // Parse endpoint (for real-time editor feedback)
    // ================================================================
    svr.Post("/api/v1/parse", [&](const httplib::Request& req, httplib::Response& res) {
        auto& session = *getSession(req, res);
        try {
            auto body = json::parse(req.body);
            std::string source = body.value("source", session.eescode());
            
            EESParser parser;
            parser.setIncludeResolver(includeResolverFor(session));
            auto parseResult = parser.parse(source);
            
            json j;
            j["success"] = parseResult.success;
            j["includes"] = includesToJSON(parseResult.includes);
            j["equationCount"] = parseResult.equationCount;
            j["totalLines"] = parseResult.totalLines;
            
            json errors = json::array();
            for (const auto& err : parseResult.errors) {
                json errObj;
                errObj["line"] = err.line;
                errObj["column"] = err.column;
                errObj["message"] = err.message;
                errObj["context"] = err.context;
                errors.push_back(errObj);
            }
            j["errors"] = errors;
            
            // If parse succeeded, build IR for variable info
            if (parseResult.success) {
                auto ir = IR::fromAST(parseResult.program);
                
                // Run variable inference to detect fluids used in the model
                try {
                    inferVariables(ir);
                } catch (...) {
                    // Non-fatal: inference failure shouldn't block parse results
                }
                
                // Detect directly defined constant inputs using shared findModelInputs() (§7.1):
                // numeric scalars & constant-index array elements are sweepable (`isImposed`),
                // string constants are exposed as string inputs for dashboards.
                const auto modelInputs = findModelInputs(ir, source);
                
                // Extract model fluids from inference
                std::set<std::string> fluidSet;
                
                json variables = json::array();
                for (const auto& [name, info] : ir.getVariables()) {
                    if (!Constants::isConstant(name)) {
                        json varObj;
                        varObj["name"] = name;
                        varObj["units"] = info.units;
                        varObj["isArray"] = (name.find('[') != std::string::npos);
                        // Unit source: "code" if from EES source, "inferred" if from
                        // thermodynamic inference, empty otherwise
                        if (!info.units.empty()) {
                            varObj["unitSource"] = "code";
                        } else if (!info.inferredProperty.empty()) {
                            // Infer units from thermodynamic property type
                            std::string inferred;
                            if (info.inferredProperty == "T") inferred = "[°C]";
                            else if (info.inferredProperty == "P") inferred = "[Pa]";
                            else if (info.inferredProperty == "H") inferred = "[J/kg]";
                            else if (info.inferredProperty == "S") inferred = "[J/(kg·K)]";
                            else if (info.inferredProperty == "D") inferred = "[kg/m³]";
                            else if (info.inferredProperty == "Q") inferred = "[-]";
                            else if (info.inferredProperty == "VOL") inferred = "[m³/kg]";
                            else if (info.inferredProperty == "V") inferred = "[Pa·s]";
                            else if (info.inferredProperty == "C") inferred = "[J/(kg·K)]";
                            else if (info.inferredProperty == "L") inferred = "[W/(m·K)]";
                            if (!inferred.empty()) {
                                varObj["units"] = inferred;
                                varObj["unitSource"] = "inferred";
                            } else {
                                varObj["unitSource"] = "";
                            }
                        } else {
                            varObj["unitSource"] = "";
                        }
                        // Is this variable directly imposed (var = constant)?
                        const ModelInput* inp = findModelInputByName(modelInputs, name);
                        varObj["isImposed"] = (inp != nullptr && !inp->isString);
                        if (inp && !inp->isString) {
                            varObj["imposedValue"] = inp->numericValue;
                        }
                        if (inp && inp->isString) {
                            varObj["isStringInput"] = true;
                            varObj["imposedStringValue"] = inp->stringValue;
                            if (!inp->options.empty()) varObj["stringOptions"] = inp->options;
                        }
                        variables.push_back(varObj);
                        if (!info.inferredFluid.empty()) {
                            fluidSet.insert(info.inferredFluid);
                        }
                    }
                }
                session.modelFluids.assign(fluidSet.begin(), fluidSet.end());
                
                j["variables"] = variables;
                j["variableCount"] = ir.getNonConstantVariableCount();
                j["equationCount"] = ir.getEquationCount();
                j["isSquare"] = ir.isSquare();
            }
            
            // Include parse-time diagnostics (P002, P003 warnings)
            if (parseResult.diagnostics.size() > 0) {
                json diagArray = json::array();
                for (const auto& d : parseResult.diagnostics.items()) {
                    json dj;
                    dj["severity"] = severityToString(d.severity);
                    dj["code"] = d.code;
                    dj["message"] = d.message;
                    dj["source"] = d.source;
                    if (d.line > 0) dj["line"] = d.line;
                    if (d.column > 0) dj["column"] = d.column;
                    diagArray.push_back(dj);
                }
                j["diagnostics"] = diagArray;
            }
            
            res.set_content(j.dump(), "application/json");
        } catch (const std::exception& e) {
            res.status = 400;
            json j = {{"error", e.what()}};
            res.set_content(j.dump(), "application/json");
        }
    });
    
    // ================================================================
    // Solve endpoint (async — returns immediately, results via SSE)
    // ================================================================
    svr.Post("/api/v1/solve", [&](const httplib::Request& req, httplib::Response& res) {
        auto sessionPtr = getSession(req, res);
        auto& session = *sessionPtr;
        if (session.solving.load()) {
            res.status = 409;
            json j = {{"error", "A solve is already in progress"}};
            res.set_content(j.dump(), "application/json");
            return;
        }
        
        try {
            // Parse optional body overrides
            std::string eesSource = session.eescode();
            std::string initials = session.initialsContent;
            bool enableTracing = false;
            bool deepSearch = false;

            if (!req.body.empty()) {
                auto body = json::parse(req.body);
                if (body.contains("eescode")) eesSource = body["eescode"].get<std::string>();
                if (body.contains("initials")) initials = body["initials"].get<std::string>();
                if (body.contains("debug")) enableTracing = body["debug"].get<bool>();
                if (body.contains("deepSearch")) deepSearch = body["deepSearch"].get<bool>();
            }
            
            if (eesSource.empty()) {
                res.status = 400;
                json j = {{"error", "No source code to solve"}};
                res.set_content(j.dump(), "application/json");
                return;
            }
            
            // Clear previous debug output and .sol before new solve
            session.setSol({});
            session.setSolvedCode(eesSource);
            session.latexReportContent.clear();
            session.latexReportAvailable = false;
            if (!session.debugDir.empty()) {
                std::error_code ec;
                fs::remove_all(session.debugDir, ec);
                session.debugDir.clear();
            }
            {
                std::lock_guard<std::mutex> lock(session.resultMutex);
                session.hasResult = false;
                session.lastResult = SolveResult{};
                session.verdict = {};
            }
            {
                // A new solve supersedes any previous integral trajectory
                // (also clears it when the new model is not an integral model).
                std::lock_guard<std::mutex> lock(session.integralMutex);
                session.lastIntegralResult.clear();
                session.lastIntegralCSV.clear();
                session.lastIntegralCsvName.clear();
            }

            // Write temp files for the runner (session-isolated temp dir)
            auto tmpDir = session.tempDir;
            fs::create_directories(tmpDir);
            
            auto tmpEes = tmpDir / "model.eescode";
            writeStringToFile(tmpEes.string(), eesSource);
            
            // Write lookup table CSVs to the temp directory using the
            // "model-<tableName>.csv" naming convention (see lookup_table.h).
            for (const auto& [tblName, csvContent] : session.lookupTableCSVs) {
                writeStringToFile((tmpDir / ("model-" + tblName + ".csv")).string(), csvContent);
            }
            
            if (!initials.empty()) {
                auto tmpInitials = tmpDir / "model.initials";
                writeStringToFile(tmpInitials.string(), initials);
            }
            
            if (!session.confContent.empty()) {
                auto tmpConf = tmpDir / "coolsolve.conf";
                writeStringToFile(tmpConf.string(), session.confContent);
            }
            
            // Clear previous progress events
            {
                std::lock_guard<std::mutex> lock(session.progressMutex);
                session.progressEvents.clear();
            }
            
            session.solving.store(true);
            session.solveFinished.store(false);
            session.cancelRequested.store(false);
            
            std::string confContent = session.confContent;

            // Snapshot the lookup table CSVs and the included files for safe use in the background thread
            auto lookupCSVs = session.lookupTableCSVs;
            auto includeResolver = includeResolverFor(session);

            // Usage-log bookkeeping: client IP, model name and attempt start
            // time are captured here; the entry is appended once, after
            // completion. The model name is snapshotted rather than read from
            // the session in the worker thread: it is a plain std::string that
            // HTTP handlers may reassign concurrently, and the log should name
            // the model as it was when the solve started.
            const std::string usageClientIp = getClientIP(req);
            const std::string usageModelName = session.modelName;
            const auto usageStart = std::chrono::steady_clock::now();

            // Launch solve in background thread
            std::thread([sessionPtr, tmpEes, tmpDir, enableTracing, deepSearch, confContent, eesSource,
                         lookupCSVs, includeResolver, usageLogPath, usageClientIp, usageModelName, usageStart]() {
                auto& session = *sessionPtr;

                // Append the single usage-log line for this attempt. Called
                // exactly once from every completion path below, i.e. after
                // the solve has finished — zero impact on solving itself.
                auto logAttempt = [&](const char* outcome, int equations, int maxBlock) {
                    UsageLogEntry entry;
                    entry.kind = deepSearch ? "tryharder" : "solve";
                    entry.outcome = outcome;
                    entry.durationMs = std::chrono::duration<double, std::milli>(
                                          std::chrono::steady_clock::now() - usageStart)
                                          .count();
                    entry.modelBytes = eesSource.size();
                    entry.equations = equations;
                    entry.maxBlockSize = maxBlock;
                    entry.modelName = usageModelName;
                    entry.clientIp = usageClientIp;
                    entry.version = COOLSOLVE_VERSION;
                    appendUsageLog(usageLogPath, entry);
                };

                // Stored before the final event, so that the dashboard data requested on it see it
                auto setVerdict = [&session](bool solved, std::string message) {
                    std::lock_guard<std::mutex> lock(session.resultMutex);
                    session.verdict = {solved ? "solved" : "failed", std::move(message),
                                       formatUtcTimestamp(std::time(nullptr))};
                };

                try {
                    {
                        json startEvt;
                        startEvt["type"] = "start";
                        startEvt["deepSearch"] = deepSearch;
                        startEvt["message"] = deepSearch
                            ? "Deep search started (try harder)"
                            : "Solve started";
                        session.addProgressEvent(startEvt.dump());
                    }
                    
                    CoolSolveRunner runner(tmpEes.string());
                    runner.setIncludeResolver(includeResolver);

                    // Pre-populate lookup table store from session CSVs so the
                    // runner does not scan the filesystem for unrelated CSVs.
                    {
                        LookupTableStore store;
                        for (const auto& [name, csv] : lookupCSVs) {
                            try { store.add(LookupTable::fromCSV(name, csv)); }
                            catch (...) {}
                        }
                        runner.setLookupTableStore(std::move(store));
                    }

                    SolverOptions solverOpts;
                    solverOpts.verbose = false;
                    
                    // Load conf if present
                    auto confPath = tmpDir / "coolsolve.conf";
                    if (fs::exists(confPath)) {
                        loadSolverOptionsFromFile(confPath.string(), solverOpts);
                    }

                    // Apply the "Try Harder" request flag (transient, never
                    // persisted to coolsolve.conf).  Must be set AFTER conf
                    // loading so it is not overwritten.
                    solverOpts.deepSearch = deepSearch;
                    
                    // Wire cancellation token
                    solverOpts.cancelToken = &session.cancelRequested;
                    
                    // Set up progress callback for real-time SSE events
                    solverOpts.progressCallback = [&session](
                        int blockIndex, int totalBlocks,
                        const std::string& event, int iterations, double residualNorm
                    ) {
                        json evt;
                        evt["type"] = "block";
                        evt["block"] = blockIndex;
                        evt["totalBlocks"] = totalBlocks;
                        evt["event"] = event;
                        evt["iterations"] = iterations;
                        evt["residualNorm"] = residualNorm;
                        
                        std::string msg = "Block " + std::to_string(blockIndex + 1) + "/" 
                            + std::to_string(totalBlocks);
                        if (event == "done") {
                            msg += " solved (" + std::to_string(iterations) + " iter)";
                        } else if (event == "fail") {
                            msg += " FAILED (res=" + std::to_string(residualNorm) + ")";
                        } else {
                            msg += " solving...";
                        }
                        evt["message"] = msg;
                        session.addProgressEvent(evt.dump());
                    };
                    
                    // Apply CoolProp config from solver options
                    applyCoolPropConfig(solverOpts.coolpropConfig);
                    // The block evaluation time of the profile written with the debug output (never switched
                    // off: another session may be tracing)
                    if (enableTracing) setBlockEvaluationTiming(true);
                    
                    session.addProgressEvent("{\"type\":\"progress\",\"message\":\"Parsing...\"}");
                    
                    bool success = runner.run(solverOpts, enableTracing);
                    
                    // Check for parse failure and report immediately
                    if (!runner.isParseSuccess()) {
                        const auto& parseResult = runner.getParseResult();
                        std::ostringstream errMsg;
                        errMsg << "Parse failed:";
                        for (const auto& err : parseResult.errors) {
                            errMsg << "\n  Line " << err.line << ": " << err.message;
                            if (!err.context.empty()) {
                                errMsg << "\n    > " << err.context;
                            }
                        }
                        
                        // Store a minimal result
                        {
                            std::lock_guard<std::mutex> lock(session.resultMutex);
                            session.lastResult = runner.getSolveResult();
                            session.lastTiming = runner.getTiming();
                            session.lastDiagnostics = runner.getDiagnostics();
                            session.hasResult = true;
                        }
                        
                        json resultJson = solveResultToJSON(runner.getSolveResult(), runner.getTiming(),
                                                        &runner.getDiagnostics());
                        json finalEvt;
                        finalEvt["type"] = "error";
                        finalEvt["message"] = errMsg.str();
                        finalEvt["result"] = resultJson;
                        setVerdict(false, errMsg.str());
                        session.addProgressEvent(finalEvt.dump());

                        logAttempt("parse_error", -1, -1);

                        session.solving.store(false);
                        session.solveFinished.store(true);
                        session.progressCV.notify_all();
                        return;  // Exit the solve thread early
                    }
                    
                    // Generate debug output if tracing enabled
                    if (enableTracing) {
                        auto debugPath = tmpDir / "debug_output";
                        runner.generateDebugOutput(debugPath.string(), eesSource);
                        session.debugDir = debugPath.string();
                        session.addProgressEvent("{\"type\":\"progress\",\"message\":\"Debug output generated\"}");
                    }
                    
                    // Store result
                    {
                        std::lock_guard<std::mutex> lock(session.resultMutex);
                        session.lastResult = runner.getSolveResult();
                        session.lastTiming = runner.getTiming();
                        session.lastDiagnostics = runner.getDiagnostics();
                        session.hasResult = true;
                    }

                    // Store the integral (INTEGRAL/$IntegralTable) trajectory, if any,
                    // and auto-write the CSV into the session working directory.
                    {
                        std::lock_guard<std::mutex> lock(session.integralMutex);
                        session.lastIntegralResult.clear();
                        session.lastIntegralCSV.clear();
                        session.lastIntegralCsvName.clear();
                        if (runner.hasIntegralResult()) {
                            const auto& ires = runner.getIntegralResult();
                            if (ires.success && ires.table.numRows() > 0) {
                                json ij = integralResultToJSON(runner, session.modelName);
                                session.lastIntegralResult = ij.dump();
                                session.lastIntegralCSV = ires.table.toCSV();
                                session.lastIntegralCsvName = ij["integralTable"]["csvName"];
                                // Persist the CSV next to the working .eescode copy.
                                std::string stem = session.modelName.empty()
                                                       ? std::string("model") : session.modelName;
                                try {
                                    std::ofstream csvf(tmpDir / (stem + "-integral.csv"));
                                    if (csvf.is_open()) csvf << session.lastIntegralCSV;
                                } catch (...) { /* best-effort */ }
                            }
                        }
                    }
                    
                    // Extract inference data from IR for thermodynamic diagrams
                    if (runner.isIRSuccess()) {
                        const auto& ir = runner.getIR();
                        session.inferredVariables.clear();
                        std::set<std::string> fluidSet;
                        for (const auto& [name, info] : ir.getVariables()) {
                            if (Constants::isConstant(name)) continue;
                            auto it = runner.getSolveResult().variables.find(name);
                            if (it == runner.getSolveResult().variables.end()) continue;
                            InferredVariable iv;
                            iv.name = name;
                            iv.value = it->second;
                            iv.inferredProperty = info.inferredProperty;
                            iv.inferredFluid = info.inferredFluid;
                            iv.units = info.units;
                            iv.isArray = (name.find('[') != std::string::npos);
                            session.inferredVariables.push_back(iv);
                            if (!info.inferredFluid.empty()) {
                                fluidSet.insert(info.inferredFluid);
                            }
                        }
                        session.modelFluids.assign(fluidSet.begin(), fluidSet.end());
                        // The states of the model from its property calls (docs/coolplot_integration.md §4.2)
                        json states;
                        try {
                            const auto& solved = runner.getSolveResult().variables;
                            states = diagram::statesToJson(diagram::groupStates(ir, &solved), diagram::solutionFractions(ir, &solved));
                        } catch (const std::exception&) {  // the Diagrams tab falls back to no states
                        }
                        std::lock_guard<std::mutex> lock(session.diagramMutex);
                        session.diagramStates = states;
                    }
                    
                    // Build .sol content if successful
                    if (runner.isSolveSuccess()) {
                        std::ostringstream solStream;
                        solStream << std::scientific << std::setprecision(12);
                        const auto& solveResult = runner.getSolveResult();
                        const auto& ir = runner.getIR();
                        for (const auto& [name, val] : solveResult.variables) {
                            if (solveResult.isStringVariable(name)) continue;
                            solStream << name << " = " << val;
                            const auto* info = ir.getVariable(name);
                            if (info && !info->units.empty()) {
                                solStream << " \"" << info->units << "\"";
                            }
                            solStream << "\n";
                        }
                        for (const auto& [name, val] : solveResult.stringVariables) {
                            solStream << name << " = '" << val << "'\n";
                        }
                        session.setSol(solStream.str());
                    }
                    
                    // Generate LaTeX report if enabled (lightweight string generation only)
                    if (runner.isSolveSuccess() && solverOpts.enableLatexReport) {
                        try {
                            session.latexReportContent = runner.generateLatexReportContent(session.modelName);
                            session.latexReportAvailable = !session.latexReportContent.empty();
                        } catch (const std::exception& ex) {
                            // Non-fatal: log but don't fail the solve
                            session.latexReportContent.clear();
                            session.latexReportAvailable = false;
                        }
                    }
                    
                    // Verify solution: check for CoolProp errors in final values
                    // (catches unphysical inputs that were clamped during iteration)
                    bool solutionValid = success;
                    std::string checkFatalError;   // a CALL ERROR reached by the check
                    if (runner.isSolveSuccess() && runner.isIRSuccess()) {
                        auto checkResult = checkSolution(
                            runner.getIR(),
                            runner.getSolveResult().variables,
                            runner.getSolveResult().stringVariables,
                            solverOpts.coolpropConfig,
                            1e-3,
                            &runner.getLookupTableStore());
                        checkFatalError = checkResult.fatalError;
                        if (!checkResult.allSatisfied) {
                            solutionValid = false;
                            // Merge checker diagnostics into runner diagnostics
                            // so they appear in the response
                            {
                                std::lock_guard<std::mutex> lock(session.resultMutex);
                                session.lastDiagnostics.merge(checkResult.diagnostics);
                            }
                        }
                    }
                    
                    // Build final result JSON for the done event
                    // Use session diagnostics (which may include checker diagnostics)
                    const DiagnosticCollector* diagSource = &runner.getDiagnostics();
                    DiagnosticCollector mergedDiag;
                    {
                        std::lock_guard<std::mutex> lock(session.resultMutex);
                        if (session.lastDiagnostics.size() > 0) {
                            mergedDiag = runner.getDiagnostics();
                            mergedDiag.merge(session.lastDiagnostics);
                            diagSource = &mergedDiag;
                        }
                    }
                    json resultJson = solveResultToJSON(runner.getSolveResult(), runner.getTiming(),
                                                       diagSource);
                    if (!solutionValid && runner.isSolveSuccess()) {
                        // Override success to false if solution verification failed
                        resultJson["success"] = false;
                        resultJson["status"] = "SolutionCheckFailed";
                        resultJson["errorMessage"] = checkFatalError.empty()
                            ? "Solution verification failed: CoolProp evaluation errors in final solution"
                            : checkFatalError;   // a CALL ERROR reached by the check
                    }
                    if (runner.isParseSuccess()) {
                        const auto& ir = runner.getIR();
                        resultJson["equationCount"] = ir.getEquationCount();
                        resultJson["variableCount"] = ir.getNonConstantVariableCount();
                        resultJson["isSquare"] = ir.isSquare();
                    }
                    if (runner.isAnalysisSuccess()) {
                        const auto& analysis = runner.getAnalysisResult();
                        resultJson["totalBlocks"] = analysis.totalBlocks;
                        resultJson["largestBlock"] = analysis.largestBlockSize;
                    } else if (runner.isParseSuccess()) {
                        // Analysis failed (e.g. non-square system) — include analysis error
                        const auto& analysis = runner.getAnalysisResult();
                        if (!analysis.errorMessage.empty()) {
                            resultJson["errorMessage"] = analysis.errorMessage;
                        }
                    }
                    resultJson["latexReportAvailable"] = session.latexReportAvailable;

                    // Embed the integral trajectory (if any) in the solve result
                    // so the GUI receives it with every solve — no separate fetch.
                    {
                        std::lock_guard<std::mutex> lock(session.integralMutex);
                        if (!session.lastIntegralResult.empty()) {
                            try {
                                json ij = json::parse(session.lastIntegralResult);
                                resultJson["integralTable"] = ij["integralTable"];
                                resultJson["integralCsvName"] = ij["integralCsvName"];
                            } catch (...) { /* ignore malformed */ }
                        }
                    }

                    // Send final event with embedded result
                    json finalEvt;
                    finalEvt["type"] = solutionValid ? "done" : "error";
                    finalEvt["message"] = solutionValid ? "Solve completed successfully" : "Solve failed";
                    finalEvt["result"] = resultJson;
                    if (solutionValid) {
                        setVerdict(true, "Solved in " + std::to_string(static_cast<int>(
                                             std::round(runner.getTiming().total_time_ms))) + " ms");
                    } else {
                        const std::string error = resultJson.value("errorMessage", "");
                        setVerdict(false, error.empty() ? resultJson.value("status", "") : error);
                    }
                    session.addProgressEvent(finalEvt.dump());

                    // Record the attempt in the usage log (success or failure)
                    {
                        const int eqCount = runner.isParseSuccess()
                            ? static_cast<int>(runner.getIR().getEquationCount()) : -1;
                        const int maxBlock = runner.isAnalysisSuccess()
                            ? static_cast<int>(runner.getAnalysisResult().largestBlockSize) : -1;
                        logAttempt(solutionValid ? "success" : "failed", eqCount, maxBlock);
                    }

                } catch (const std::exception& e) {
                    json errEvt;
                    errEvt["type"] = "error";
                    errEvt["message"] = std::string("Solve error: ") + e.what();
                    setVerdict(false, errEvt["message"]);
                    session.addProgressEvent(errEvt.dump());
                    logAttempt("failed", -1, -1);
                }
                
                session.solving.store(false);
                session.solveFinished.store(true);
                session.progressCV.notify_all();
                
            }).detach();
            
            json j = {{"status", "started"}};
            res.set_content(j.dump(), "application/json");
            
        } catch (const std::exception& e) {
            session.solving.store(false);
            session.solveFinished.store(true);
            res.status = 500;
            json j = {{"error", e.what()}};
            res.set_content(j.dump(), "application/json");
        }
    });
    
    // ================================================================
    // SSE progress stream (real-time chunked streaming)
    // ================================================================
    svr.Get("/api/v1/solve/stream", [&](const httplib::Request& req, httplib::Response& res) {
        auto sessionPtr = getSession(req, res);
        res.set_header("Cache-Control", "no-cache");
        res.set_header("Connection", "keep-alive");
        res.set_header("X-Accel-Buffering", "no");  // Disable nginx buffering
        
        res.set_chunked_content_provider(
            "text/event-stream",
            [sessionPtr](size_t /*offset*/, httplib::DataSink& sink) {
                auto& session = *sessionPtr;
                // Wait for events (blocks up to 100ms)
                auto events = session.waitForEvents(100);
                
                for (const auto& event : events) {
                    std::string data = "data: " + event + "\n\n";
                    sink.write(data.c_str(), data.size());
                }
                
                // If solve is finished and no more events, close the stream
                if (session.solveFinished.load() && !session.solving.load()) {
                    // Drain any remaining events
                    auto remaining = session.consumeProgressEvents();
                    for (const auto& event : remaining) {
                        std::string data = "data: " + event + "\n\n";
                        sink.write(data.c_str(), data.size());
                    }
                    sink.done();
                    return false;
                }
                
                return true;
            }
        );
    });
    
    // ================================================================
    // Get last solve result
    // ================================================================
    svr.Get("/api/v1/solve/result", [&](const httplib::Request& req, httplib::Response& res) {
        auto& session = *getSession(req, res);
        std::lock_guard<std::mutex> lock(session.resultMutex);
        if (!session.hasResult) {
            res.status = 404;
            json j = {{"error", "No solve result available"}};
            res.set_content(j.dump(), "application/json");
            return;
        }
        json j = solveResultToJSON(session.lastResult, session.lastTiming, &session.lastDiagnostics);
        // Embed the integral trajectory if this solve produced one.
        {
            std::lock_guard<std::mutex> ilock(session.integralMutex);
            if (!session.lastIntegralResult.empty()) {
                try {
                    json ij = json::parse(session.lastIntegralResult);
                    j["integralTable"] = ij["integralTable"];
                    j["integralCsvName"] = ij["integralCsvName"];
                } catch (...) { /* ignore */ }
            }
        }
        res.set_content(j.dump(), "application/json");
    });
    
    // ================================================================
    // Cancel solve
    // ================================================================
    svr.Post("/api/v1/solve/cancel", [&](const httplib::Request& req, httplib::Response& res) {
        auto& session = *getSession(req, res);
        if (!session.solving.load()) {
            res.status = 409;
            json j = {{"error", "No solve is in progress"}};
            res.set_content(j.dump(), "application/json");
            return;
        }
        session.cancelRequested.store(true);
        json j = {{"success", true}, {"message", "Cancel requested"}};
        res.set_content(j.dump(), "application/json");
    });

    // ================================================================
    // Usage log statistics (hidden dashboard at /stats)
    // ================================================================
    svr.Get("/api/v1/stats/log", [&usageLogPath](const httplib::Request&, httplib::Response& res) {
        const auto stats = computeUsageLogStats(usageLogPath);

        json daily = json::array();
        for (const auto& [date, count] : stats.daily) {
            daily.push_back({{"date", date},
                             {"attempts", count.attempts},
                             {"successes", count.successes}});
        }

        json edges = json::array();
        for (double e : stats.histogramEdges) edges.push_back(e);
        json counts = json::array();
        for (long c : stats.histogramCounts) counts.push_back(c);

        json topModels = json::array();
        for (const auto& m : stats.topModels) topModels.push_back({{"name", m.name}, {"count", m.count}});
        // Client networks, never full addresses: the dashboard is open to every GUI user
        json topNetworks = json::array();
        for (const auto& n : stats.topNetworks) topNetworks.push_back({{"name", n.name}, {"count", n.count}});

        json j = {
            {"valid", stats.valid},
            {"totalAttempts", stats.totalAttempts},
            {"successes", stats.successes},
            {"failures", stats.failures},
            {"parseErrors", stats.parseErrors},
            {"tryHarderAttempts", stats.tryHarderAttempts},
            {"uniqueIps", stats.uniqueIps},
            {"malformedLines", stats.malformedLines},
            {"meanMs", stats.totalAttempts > 0 ? stats.totalDurationMs / stats.totalAttempts : 0.0},
            {"medianMs", stats.medianMs},
            {"p95Ms", stats.p95Ms},
            {"daily", daily},
            {"outcomes",
             {{"success", stats.successes}, {"failed", stats.failures}, {"parse_error", stats.parseErrors}}},
            {"durationHistogram", {{"edges", edges}, {"counts", counts}}},
            {"topModels", topModels},
            {"topNetworks", topNetworks},
        };
        res.set_content(j.dump(), "application/json");
    });

    // ================================================================
    // Parametric study endpoint (synchronous — runs all grid points)
    // ================================================================
    svr.Post("/api/v1/parametric", [&](const httplib::Request& req, httplib::Response& res) {
        auto sessionPtr = getSession(req, res);
        auto& session = *sessionPtr;
        
        if (session.solving.load()) {
            res.status = 409;
            json j = {{"error", "A solve is already in progress"}};
            res.set_content(j.dump(), "application/json");
            return;
        }
        
        try {
            auto body = json::parse(req.body);
            
            // Required parameters
            std::string eescode = body.value("eescode", session.eescode());
            std::string initials = body.value("initials", session.initialsContent);
            std::string confContent = body.value("conf", session.confContent);
            
            // Options
            int timeoutPerPoint = body.value("timeout", 0); // seconds, 0 = no timeout
            bool updateGuesses = body.value("updateGuesses", false);

            // Swept variable(s): array of {name, values[]}
            auto sweepVars = body.at("sweepVariables");
            if (sweepVars.size() < 1 || sweepVars.size() > 2) {
                res.status = 400;
                json j = {{"error", "Provide 1 or 2 sweep variables"}};
                res.set_content(j.dump(), "application/json");
                return;
            }
            
            struct SweepVar {
                std::string name;
                std::vector<double> values;
            };
            std::vector<SweepVar> sweeps;
            for (const auto& sv : sweepVars) {
                SweepVar s;
                s.name = sv.at("name").get<std::string>();
                s.values = sv.at("values").get<std::vector<double>>();
                if (s.values.empty()) {
                    res.status = 400;
                    json j = {{"error", "Sweep variable '" + s.name + "' has no values"}};
                    res.set_content(j.dump(), "application/json");
                    return;
                }
                sweeps.push_back(s);
            }
            
            // Build grid: for 1D just the values, for 2D cartesian product
            struct GridPoint {
                std::vector<std::pair<std::string, double>> overrides;
            };
            std::vector<GridPoint> grid;
            
            if (sweeps.size() == 1) {
                for (double v : sweeps[0].values) {
                    GridPoint gp;
                    gp.overrides.push_back({sweeps[0].name, v});
                    grid.push_back(gp);
                }
            } else {
                // 2D: iterate var1 as outer, var2 as inner
                for (double v1 : sweeps[0].values) {
                    for (double v2 : sweeps[1].values) {
                        GridPoint gp;
                        gp.overrides.push_back({sweeps[0].name, v1});
                        gp.overrides.push_back({sweeps[1].name, v2});
                        grid.push_back(gp);
                    }
                }
            }
            
            // For each grid point, the constants of the swept variables are rewritten on the lines where
            // the parser found them (rewriteModelInputs, shared with POST /api/v1/inputs): parse once,
            // and refuse the study before its first point when one of them cannot be rewritten.
            auto parametricIncludes = includeResolverFor(session);
            EESParser inputParser;
            inputParser.setIncludeResolver(parametricIncludes);
            const auto parsedInputs = inputParser.parse(eescode);
            if (!parsedInputs.success) {
                res.status = 400;
                const std::string msg = parsedInputs.errors.empty() ? "Parse error" : parsedInputs.errors[0].message;
                res.set_content(json{{"error", "Cannot sweep: " + msg}}.dump(), "application/json");
                return;
            }
            const auto inputsIr = std::make_shared<const IR>(IR::fromAST(parsedInputs.program));
            auto rewritePoint = [](const std::string& source, const IR& ir,
                                   const std::vector<std::pair<std::string, double>>& overrides) {
                std::vector<InputUpdate> updates;
                for (const auto& [name, value] : overrides) updates.push_back({name, false, value, ""});
                return rewriteModelInputs(source, ir, updates);
            };
            if (const auto rw = rewritePoint(eescode, *inputsIr, grid.front().overrides); !rw.ok()) {
                res.status = 400;
                res.set_content(json{{"error", "Cannot sweep: " + rw.errors.front()}, {"errors", rw.errors}}.dump(),
                                "application/json");
                return;
            }
            
            // ---- Spiral reordering when updateGuesses is enabled ----
            // Strategy: start from the grid point closest to the original
            // imposed values, then expand outward (alternating sides for 1D,
            // BFS-by-distance for 2D).  This ensures each successive point
            // is close to an already-solved neighbour, so warm-starting from
            // the previous solution is effective.
            if (updateGuesses) {
                // Parse the original initials to find centre values
                auto parseInit = [](const std::string& text) {
                    std::map<std::string, double> m;
                    std::istringstream iss(text);
                    std::string line;
                    while (std::getline(iss, line)) {
                        auto eq = line.find('=');
                        if (eq == std::string::npos) continue;
                        std::string name = line.substr(0, eq);
                        name.erase(0, name.find_first_not_of(" \t"));
                        name.erase(name.find_last_not_of(" \t") + 1);
                        if (!name.empty() && name.back() == '$') continue;
                        std::string vs = line.substr(eq + 1);
                        auto hash = vs.find('#'); if (hash != std::string::npos) vs = vs.substr(0, hash);
                        auto sq = vs.find('\''); if (sq != std::string::npos) continue;
                        vs.erase(0, vs.find_first_not_of(" \t"));
                        vs.erase(vs.find_last_not_of(" \t") + 1);
                        try { m[name] = std::stod(vs); } catch (...) {}
                    }
                    return m;
                };
                auto initMap = parseInit(initials);

                if (sweeps.size() == 1) {
                    // 1D spiral: find index closest to initial value, then alternate L/R
                    double centre = 0.0;
                    auto it = initMap.find(sweeps[0].name);
                    if (it != initMap.end()) centre = it->second;
                    else centre = (sweeps[0].values.front() + sweeps[0].values.back()) / 2.0;

                    // grid is already sorted (linspace).  Find closest index.
                    int bestIdx = 0;
                    double bestDist = std::abs(grid[0].overrides[0].second - centre);
                    for (int k = 1; k < (int)grid.size(); ++k) {
                        double d = std::abs(grid[k].overrides[0].second - centre);
                        if (d < bestDist) { bestDist = d; bestIdx = k; }
                    }
                    std::vector<GridPoint> reordered;
                    reordered.push_back(grid[bestIdx]);
                    int lo = bestIdx - 1, hi = bestIdx + 1;
                    while (lo >= 0 || hi < (int)grid.size()) {
                        if (lo >= 0) reordered.push_back(grid[lo--]);
                        if (hi < (int)grid.size()) reordered.push_back(grid[hi++]);
                    }
                    grid = std::move(reordered);
                } else {
                    // 2D spiral: BFS ordered by Euclidean distance from centre
                    double c0 = 0.0, c1 = 0.0;
                    auto it0 = initMap.find(sweeps[0].name);
                    if (it0 != initMap.end()) c0 = it0->second;
                    else c0 = (sweeps[0].values.front() + sweeps[0].values.back()) / 2.0;
                    auto it1 = initMap.find(sweeps[1].name);
                    if (it1 != initMap.end()) c1 = it1->second;
                    else c1 = (sweeps[1].values.front() + sweeps[1].values.back()) / 2.0;

                    // Normalise axes so range spans [0,1] for distance calc
                    double range0 = sweeps[0].values.back() - sweeps[0].values.front();
                    double range1 = sweeps[1].values.back() - sweeps[1].values.front();
                    if (range0 == 0.0) range0 = 1.0;
                    if (range1 == 0.0) range1 = 1.0;

                    // Build index list sorted by distance to centre
                    std::vector<int> indices(grid.size());
                    std::iota(indices.begin(), indices.end(), 0);
                    std::sort(indices.begin(), indices.end(), [&](int a, int b) {
                        double da0 = (grid[a].overrides[0].second - c0) / range0;
                        double da1 = (grid[a].overrides[1].second - c1) / range1;
                        double db0 = (grid[b].overrides[0].second - c0) / range0;
                        double db1 = (grid[b].overrides[1].second - c1) / range1;
                        return (da0*da0 + da1*da1) < (db0*db0 + db1*db1);
                    });
                    std::vector<GridPoint> reordered;
                    reordered.reserve(grid.size());
                    for (int idx : indices) reordered.push_back(grid[idx]);
                    grid = std::move(reordered);
                }
            }
            
            // Set up temp dir and solver options
            auto tmpDir = session.tempDir / "parametric";
            fs::create_directories(tmpDir);
            
            auto tmpEes = tmpDir / "model.eescode";
            auto tmpConf = tmpDir / "coolsolve.conf";
            
            if (!confContent.empty()) {
                writeStringToFile(tmpConf.string(), confContent);
            }

            // Write lookup table CSVs for parametric runs using the
            // "model-<tableName>.csv" naming convention (see lookup_table.h).
            for (const auto& [tblName, csvContent] : session.lookupTableCSVs) {
                writeStringToFile((tmpDir / ("model-" + tblName + ".csv")).string(), csvContent);
            }
            
            // Set solving flag so UI shows progress
            session.solving.store(true);
            session.solveFinished.store(false);
            session.cancelRequested.store(false);
            {
                std::lock_guard<std::mutex> lock(session.progressMutex);
                session.progressEvents.clear();
            }
            
            // Snapshot the lookup table CSVs and the included files for safe use in the background thread
            auto parametricLookupCSVs = session.lookupTableCSVs;

            // Launch parametric study in background thread
            std::thread([sessionPtr, eescode, initials, confContent, 
                         grid, sweeps, tmpDir, tmpEes, tmpConf,
                         timeoutPerPoint, updateGuesses, parametricLookupCSVs, parametricIncludes,
                         inputsIr, rewritePoint]() {
                auto& session = *sessionPtr;
                
                session.addProgressEvent("{\"type\":\"start\",\"message\":\"Parametric study started\"}");
                
                int totalPoints = static_cast<int>(grid.size());
                json allResults = json::array();
                int successCount = 0;
                int failCount = 0;
                
                // Store the last successful solution to warm-start next point
                std::map<std::string, double, CaseInsensitiveLess> lastSolution;
                
                // Parse initials into a map for warm-starting
                auto parseInitialsStr = [](const std::string& text) {
                    std::map<std::string, double> map;
                    std::istringstream iss(text);
                    std::string line;
                    while (std::getline(iss, line)) {
                        auto eq = line.find('=');
                        if (eq == std::string::npos) continue;
                        std::string name = line.substr(0, eq);
                        // Trim
                        name.erase(0, name.find_first_not_of(" \t"));
                        name.erase(name.find_last_not_of(" \t") + 1);
                        // Skip string variables (names ending with $)
                        if (!name.empty() && name.back() == '$') continue;
                        std::string valStr = line.substr(eq + 1);
                        auto hash = valStr.find('#');
                        if (hash != std::string::npos) valStr = valStr.substr(0, hash);
                        // Remove units annotation like "[kJ/kg]" or quotes
                        auto quote = valStr.find('"');
                        if (quote != std::string::npos) valStr = valStr.substr(0, quote);
                        auto sq = valStr.find('\'');
                        if (sq != std::string::npos) continue; // skip string vars
                        valStr.erase(0, valStr.find_first_not_of(" \t"));
                        valStr.erase(valStr.find_last_not_of(" \t") + 1);
                        try {
                            map[name] = std::stod(valStr);
                        } catch (...) {}
                    }
                    return map;
                };
                
                auto baseInitials = parseInitialsStr(initials);
                
                // ============================================================
                // Performance optimisation: factor out invariant pipeline
                // stages so they run *once* rather than per-point.
                //
                //  1. Parse the original eescode → AST
                //  2. Build IR from AST
                //  3. inferVariables + initializeVariables  (~10 ms saved/pt)
                //  4. Structural analysis                   (~0.5 ms saved/pt)
                //
                // Per-point we only re-parse (constants change), re-build
                // the IR, load initials (which provides all solutionValues),
                // and solve using the *cached* analysis result.
                // ============================================================
                
                // Prepare solver options once (invariant across points)
                SolverOptions solverOpts;
                solverOpts.verbose = false;
                if (!confContent.empty() && fs::exists(tmpConf)) {
                    loadSolverOptionsFromFile(tmpConf.string(), solverOpts);
                }
                solverOpts.cancelToken = &session.cancelRequested;
                if (timeoutPerPoint > 0) {
                    solverOpts.timeoutSeconds = timeoutPerPoint;
                }
                applyCoolPropConfig(solverOpts.coolpropConfig);
                
                // One-time CoolProp warmup (first call pays library init cost)
                warmupCoolProp();
                
                // Run the full pipeline once on the original eescode to
                // obtain the structural analysis result.
                StructuralAnalysisResult cachedAnalysis;
                {
                    writeStringToFile(tmpEes.string(), eescode);
                    EESParser parser;
                    parser.setIncludeResolver(parametricIncludes);
                    auto parseResult = parser.parseFile(tmpEes.string());
                    if (parseResult.success) {
                        try {
                            auto templateIR = IR::fromAST(parseResult.program);
                            inferVariables(templateIR);
                            initializeVariables(templateIR);
                            cachedAnalysis = StructuralAnalyzer::analyze(templateIR);
                        } catch (...) {
                            // Fall through — cachedAnalysis.success stays false
                        }
                    }
                    if (!cachedAnalysis.success) {
                        std::cerr << "[Parametric] WARNING: pre-analysis failed, "
                                     "falling back to full pipeline per point\n";
                    }
                }
                
                for (int i = 0; i < totalPoints; ++i) {
                    if (session.cancelRequested.load()) {
                        session.addProgressEvent("{\"type\":\"progress\",\"message\":\"Parametric study cancelled\"}");
                        break;
                    }
                    
                    const auto& gp = grid[i];
                    
                    // Progress event
                    {
                        json evt;
                        evt["type"] = "progress";
                        std::ostringstream msg;
                        msg << "Point " << (i+1) << "/" << totalPoints << ": ";
                        for (size_t j = 0; j < gp.overrides.size(); ++j) {
                            if (j > 0) msg << ", ";
                            msg << gp.overrides[j].first << " = " << gp.overrides[j].second;
                        }
                        evt["message"] = msg.str();
                        session.addProgressEvent(evt.dump());
                    }
                    
                    // Modify the eescode: replace each imposed value
                    const std::string modifiedEescode = rewritePoint(eescode, *inputsIr, gp.overrides).eescode;
                    
                    // Write modified eescode
                    writeStringToFile(tmpEes.string(), modifiedEescode);
                    
                    // Build initial guesses
                    std::map<std::string, double, CaseInsensitiveLess> currentInitials(baseInitials.begin(), baseInitials.end());
                    if (updateGuesses && !lastSolution.empty()) {
                        // Warm-start from last solution (only when updateGuesses is on)
                        for (const auto& [name, val] : lastSolution) {
                            currentInitials[name] = val;
                        }
                    }
                    // Override sweep variables in initials too
                    for (const auto& [varName, newVal] : gp.overrides) {
                        currentInitials[varName] = newVal;
                    }
                    
                    auto tPointStart = std::chrono::high_resolution_clock::now();
                    bool success = false;
                    SolveResult pointSolveResult;
                    double parseMs = 0, irMs = 0, inferMs = 0, analysisMs = 0, solveMs = 0;
                    
                    if (cachedAnalysis.success) {
                        // ---- Fast path: reuse cached structural analysis ----
                        try {
                            auto t1 = std::chrono::high_resolution_clock::now();
                            EESParser parser;
                            parser.setIncludeResolver(parametricIncludes);
                            auto parseResult = parser.parseFile(tmpEes.string());
                            auto t2 = std::chrono::high_resolution_clock::now();
                            parseMs = std::chrono::duration<double, std::milli>(t2 - t1).count();
                            
                            if (!parseResult.success) throw std::runtime_error("parse failed");
                            
                            t1 = std::chrono::high_resolution_clock::now();
                            IR ir = IR::fromAST(parseResult.program);
                            t2 = std::chrono::high_resolution_clock::now();
                            irMs = std::chrono::duration<double, std::milli>(t2 - t1).count();
                            
                            // Skip inferVariables + initializeVariables (the big win).
                            // The initials provide solutionValue for all variables,
                            // which the Solver uses in preference to guessValue.
                            inferMs = 0;
                            analysisMs = 0;
                            
                            // Load initials directly into the IR
                            for (const auto& [name, val] : currentInitials) {
                                if (!name.empty() && name.back() == '$') continue;
                                auto* vinfo = ir.getVariableMutable(name);
                                if (vinfo) {
                                    vinfo->solutionValue = val;
                                }
                            }
                            
                            t1 = std::chrono::high_resolution_clock::now();
                            // Lookup tables of the session (the fast path bypasses the runner, which
                            // would otherwise own the store); declared before the solver that reads it.
                            LookupTableStore parametricStore;
                            for (const auto& [name, csv] : parametricLookupCSVs) {
                                try { parametricStore.add(LookupTable::fromCSV(name, csv)); }
                                catch (...) {}
                            }
                            addIncludedLookupTables(parametricStore, parseResult, nullptr);
                            Solver solver(ir, cachedAnalysis, solverOpts.coolpropConfig);
                            solver.setLookupTableStore(&parametricStore);
                            pointSolveResult = solver.solve(solverOpts, false);
                            t2 = std::chrono::high_resolution_clock::now();
                            solveMs = std::chrono::duration<double, std::milli>(t2 - t1).count();
                            
                            success = pointSolveResult.success;
                        } catch (...) {
                            success = false;
                            pointSolveResult.errorMessage = "Exception in fast-path solve";
                        }
                    } else {
                        // ---- Fallback: full pipeline via CoolSolveRunner ----
                        // Build initials string and write file
                        std::ostringstream initOss;
                        initOss << std::scientific << std::setprecision(12);
                        for (const auto& [name, val] : currentInitials) {
                            if (!name.empty() && name.back() == '$') continue;
                            initOss << name << " = " << val << "\n";
                        }
                        auto tmpInit = tmpDir / "model.initials";
                        writeStringToFile(tmpInit.string(), initOss.str());
                        
                        CoolSolveRunner runner(tmpEes.string());
                        runner.setIncludeResolver(parametricIncludes);
                        // Pre-populate lookup table store from session CSVs
                        {
                            LookupTableStore store;
                            for (const auto& [name, csv] : parametricLookupCSVs) {
                                try { store.add(LookupTable::fromCSV(name, csv)); }
                                catch (...) {}
                            }
                            runner.setLookupTableStore(std::move(store));
                        }
                        success = runner.run(solverOpts, false);
                        pointSolveResult = runner.getSolveResult();
                        
                        auto& t = runner.getTiming();
                        parseMs = t.parse_time_ms;
                        irMs = t.ir_time_ms;
                        inferMs = t.infer_time_ms;
                        analysisMs = t.analysis_time_ms;
                        solveMs = t.solve_time_ms;
                    }
                    
                    auto tPointEnd = std::chrono::high_resolution_clock::now();
                    
                    // Profiling: log per-phase timing to stderr
                    {
                        double totalMs = std::chrono::duration<double, std::milli>(tPointEnd - tPointStart).count();
                        std::cerr << "[Parametric] Point " << (i+1) << "/" << totalPoints
                                  << " total=" << std::fixed << std::setprecision(1) << totalMs << "ms"
                                  << " parse=" << parseMs
                                  << " ir=" << irMs
                                  << " infer=" << inferMs
                                  << " analysis=" << analysisMs
                                  << " solve=" << solveMs
                                  << (success ? " OK" : " FAIL") << "\n";
                    }
                    
                    json pointResult;
                    pointResult["index"] = i;
                    pointResult["success"] = success;
                    
                    // Store override values
                    json overrides = json::object();
                    for (const auto& [varName, newVal] : gp.overrides) {
                        overrides[varName] = newVal;
                    }
                    pointResult["overrides"] = overrides;
                    
                    if (success) {
                        successCount++;
                        json vars = json::object();
                        for (const auto& [name, val] : pointSolveResult.variables) {
                            if (pointSolveResult.isStringVariable(name)) continue;
                            vars[name] = val;
                        }
                        pointResult["variables"] = vars;
                        lastSolution = pointSolveResult.variables;
                    } else {
                        failCount++;
                        pointResult["errorMessage"] = pointSolveResult.errorMessage;
                        // Do NOT update lastSolution from failed runs — keep the
                        // last successful solution so the next point has good guesses.
                    }
                    
                    allResults.push_back(pointResult);
                }
                
                // Build final response
                json response;
                response["success"] = (failCount == 0);
                response["totalPoints"] = totalPoints;
                response["successCount"] = successCount;
                response["failCount"] = failCount;
                response["results"] = allResults;
                
                // Sweep variable metadata
                json sweepMeta = json::array();
                for (const auto& s : sweeps) {
                    json sm;
                    sm["name"] = s.name;
                    sm["values"] = s.values;
                    sweepMeta.push_back(sm);
                }
                response["sweepVariables"] = sweepMeta;
                
                // Send final event
                json finalEvt;
                finalEvt["type"] = failCount == 0 ? "done" : "error";
                finalEvt["message"] = "Parametric study completed: " + 
                    std::to_string(successCount) + "/" + std::to_string(totalPoints) + " points solved";
                finalEvt["result"] = response;
                session.addProgressEvent(finalEvt.dump());
                
                // Store parametric result in session
                {
                    std::lock_guard<std::mutex> lock(session.parametricMutex);
                    session.lastParametricResult = response.dump();
                }
                
                session.solving.store(false);
                session.solveFinished.store(true);
                session.progressCV.notify_all();
                
            }).detach();
            
            json j = {{"status", "started"}, {"totalPoints", static_cast<int>(grid.size())}};
            res.set_content(j.dump(), "application/json");
            
        } catch (const std::exception& e) {
            session.solving.store(false);
            session.solveFinished.store(true);
            res.status = 400;
            json j = {{"error", e.what()}};
            res.set_content(j.dump(), "application/json");
        }
    });
    
    // ================================================================
    // Get last parametric study result
    // ================================================================
    svr.Get("/api/v1/parametric/result", [&](const httplib::Request& req, httplib::Response& res) {
        auto& session = *getSession(req, res);
        std::lock_guard<std::mutex> lock(session.parametricMutex);
        if (session.lastParametricResult.empty()) {
            res.status = 404;
            json j = {{"error", "No parametric study result available"}};
            res.set_content(j.dump(), "application/json");
            return;
        }
        res.set_content(session.lastParametricResult, "application/json");
    });

    // ================================================================
    // Get last integral (INTEGRAL/$IntegralTable) solve result
    // ================================================================
    svr.Get("/api/v1/integral/result", [&](const httplib::Request& req, httplib::Response& res) {
        auto& session = *getSession(req, res);
        std::lock_guard<std::mutex> lock(session.integralMutex);
        if (session.lastIntegralResult.empty()) {
            res.status = 404;
            json j = {{"error", "No integral result available"}};
            res.set_content(j.dump(), "application/json");
            return;
        }
        res.set_content(session.lastIntegralResult, "application/json");
    });

    // ================================================================
    // Get last integral trajectory as raw CSV text
    //
    // Returns the CSV text (first column = integration variable, then the
    // $IntegralTable columns). This is the artefact that survives a ZIP
    // bundle round-trip (re-upload only restores the CSV, not the columnar
    // JSON), so the GUI tab parses it on bundle load. 404 when no integral
    // trajectory has been produced or restored yet.
    // ================================================================
    svr.Get("/api/v1/integral/csv", [&](const httplib::Request& req, httplib::Response& res) {
        auto& session = *getSession(req, res);
        std::lock_guard<std::mutex> lock(session.integralMutex);
        if (session.lastIntegralCSV.empty()) {
            res.status = 404;
            json j = {{"error", "No integral CSV available"}};
            res.set_content(j.dump(), "application/json");
            return;
        }
        res.set_content(session.lastIntegralCSV, "text/csv");
    });

    // ================================================================
    // Update guesses: copy .sol -> .initials
    // ================================================================
    svr.Post("/api/v1/update-guesses", [&](const httplib::Request& req, httplib::Response& res) {
        auto& session = *getSession(req, res);
        const std::string solution = session.sol();
        if (solution.empty()) {
            res.status = 400;
            json j = {{"error", "No solution available to use as guesses"}};
            res.set_content(j.dump(), "application/json");
            return;
        }
        session.initialsContent = solution;
        json j = {{"success", true}};
        res.set_content(j.dump(), "application/json");
    });
    
    // ================================================================
    // Variables endpoint (from last solve)
    // ================================================================
    svr.Get("/api/v1/variables", [&](const httplib::Request& req, httplib::Response& res) {
        auto& session = *getSession(req, res);
        std::lock_guard<std::mutex> lock(session.resultMutex);
        if (!session.hasResult) {
            res.status = 404;
            json j = {{"error", "No solve result available"}};
            res.set_content(j.dump(), "application/json");
            return;
        }
        
        json vars = json::array();
        for (const auto& [name, val] : session.lastResult.variables) {
            if (session.lastResult.isStringVariable(name)) continue;
            json varObj;
            varObj["name"] = name;
            varObj["value"] = val;
            varObj["isArray"] = (name.find('[') != std::string::npos);
            vars.push_back(varObj);
        }
        for (const auto& [name, val] : session.lastResult.stringVariables) {
            json varObj;
            varObj["name"] = name;
            varObj["value"] = val;
            varObj["isString"] = true;
            vars.push_back(varObj);
        }
        
        json j = {{"variables", vars}};
        res.set_content(j.dump(), "application/json");
    });
    
    // ================================================================
    // Inferred variables endpoint (for thermodynamic diagrams)
    // ================================================================
    svr.Get("/api/v1/variables/inferred", [&](const httplib::Request& req, httplib::Response& res) {
        auto& session = *getSession(req, res);
        
        json vars = json::array();
        for (const auto& iv : session.inferredVariables) {
            json varObj;
            varObj["name"] = iv.name;
            varObj["value"] = iv.value;
            varObj["inferredProperty"] = iv.inferredProperty;
            varObj["inferredFluid"] = iv.inferredFluid;
            varObj["units"] = iv.units;
            varObj["isArray"] = iv.isArray;
            vars.push_back(varObj);
        }
        
        json j = {{"variables", vars}};
        res.set_content(j.dump(), "application/json");
    });
    
    // ================================================================
    // CoolProp fluids listing
    // ================================================================
    svr.Get("/api/v1/coolprop/fluids", [&](const httplib::Request& req, httplib::Response& res) {
        auto& session = *getSession(req, res);
        
        json fluidsArr = json::array();
        auto allFluids = FluidRegistry::getAllFluids();
        // Sort by name for consistent output
        std::sort(allFluids.begin(), allFluids.end(),
            [](const auto& a, const auto& b) { return diagram::diagramFluidName(*a) < diagram::diagramFluidName(*b); });
        
        for (const auto& fluid : allFluids) {
            std::string typeStr;
            switch (fluid->getType()) {
                case FluidType::Real: typeStr = "Real"; break;
                case FluidType::IdealGas: typeStr = "IdealGas"; break;
                case FluidType::HumidAir: typeStr = "HumidAir"; break;
                case FluidType::Incompressible: typeStr = "Incompressible"; break;
                case FluidType::Mixture: typeStr = "Mixture"; break;
                // Not a CoolProp mixture: the Diagrams tab offers the "Mixture" fluids (diagram options, fluid_types)
                case FluidType::AmmoniaWater: typeStr = "AmmoniaWater"; break;
                default: typeStr = "Unknown"; break;
            }
            // a species of the NASA-Glenn data (OH, NO2, ...) has no CoolProp fluid: no CoolProp name, as for the other
            // fluids that are not evaluated by CoolProp (NH3H2O)
            const auto* idealGas = dynamic_cast<const IdealGasFluid*>(fluid.get());
            const bool coolPropFluid = !idealGas || idealGas->hasCoolPropFluid();
            json entry = {
                {"name", diagram::diagramFluidName(*fluid)},  // humid air: "AirH2O" (its registered name is Air_ha's)
                {"coolpropName", coolPropFluid ? fluid->getCoolPropName() : std::string()},
                {"type", typeStr},
                {"hasDome", fluid->getType() == FluidType::Real}
            };
            // An incompressible solution: the mass fractions CoolProp has it for (the concentration of its charts)
            const auto solution = std::dynamic_pointer_cast<IncompressibleFluid>(fluid);
            if (solution && solution->isSolution()) {
                try {
                    const auto range = diagram::solutionFractionRange(solution->getCoolPropKey());
                    entry["fractionRange"] = {range.first, range.second};
                } catch (const std::exception&) {  // CoolProp without this fluid: no range
                }
            }
            fluidsArr.push_back(entry);
        }
        
        json j;
        j["fluids"] = fluidsArr;
        j["modelFluids"] = session.modelFluids;
        res.set_content(j.dump(), "application/json");
    });
    
    // ================================================================
    // Diagrams (docs/coolplot_integration.md §3.1): charts of the model's fluid drawn by
    // coolplot-core, the lines computed by CoolProp::Plot (module src/diagram/).
    //   POST /api/v1/diagram/scene        {fluid, fractions, basis, p_Pa, spec, cycles, figure_size_pt, previous_labels}
    //   POST /api/v1/diagram/export       the same and "format" ("svg" or "pdf"): the chart as a file
    //   GET  /api/v1/diagram/options      what the Diagrams tab offers
    //   GET  /api/v1/diagram/definitions  the session's diagrams.json (§3.4)
    //   PUT  /api/v1/diagram/definitions
    //   POST /api/v1/diagram/state        {fluid, fractions, basis, p_Pa, diagram, x_SI, y_SI}: the state under the cursor
    //   GET  /api/v1/diagram/states       the states of the solved model by fluid (§4.2)
    // ================================================================
    auto diagramError = [](httplib::Response& res, int status, const std::string& message) {
        res.status = status;
        res.set_content(json{{"error", message}}.dump(), "application/json");
    };
    // The values of the session's last solve, if it succeeded (the cycles are skipped without one)
    auto lastSolution = [](Session& session) -> std::optional<diagram::SolutionValues> {
        std::lock_guard<std::mutex> lock(session.resultMutex);
        if (!session.hasResult || !session.lastResult.success) return std::nullopt;
        return diagram::SolutionValues(session.lastResult.variables.begin(), session.lastResult.variables.end());
    };

    // A chart request of the body of /diagram/scene or /diagram/export; `solution` must outlive it
    auto diagramRequest = [](const json& body, const Session& session, const std::optional<diagram::SolutionValues>& solution) {
        if (!body.is_object() || !body.contains("fluid") || !body.at("fluid").is_string())
            throw diagram::DiagramError("A chart request needs the name of its fluid (\"fluid\").");
        diagram::SceneRequest request;
        request.fluid = body.at("fluid").get<std::string>();
        request.backend = sessionCoolPropBackend(session);
        diagram::readConcentration(body, request.fractions, request.basis);
        request.p_Pa = diagram::readTotalPressure(body);  // humid air
        request.spec = body.value("spec", json::object());
        request.cycles = body.value("cycles", json::array());
        request.previousLabels = body.value("previous_labels", json());
        if (body.contains("figure_size_pt") && !body.at("figure_size_pt").is_null()) {
            const json& size = body.at("figure_size_pt");
            if (!size.is_array() || size.size() != 2 || !size.at(0).is_number() || !size.at(1).is_number())
                throw diagram::DiagramError("figure_size_pt is [width, height] in points.");
            request.figureSizePt = std::make_pair(size.at(0).get<double>(), size.at(1).get<double>());
        }
        if (solution) request.solution = &*solution;
        return request;
    };

    svr.Post("/api/v1/diagram/scene", [&](const httplib::Request& req, httplib::Response& res) {
        auto sessionPtr = getSession(req, res);
        auto& session = *sessionPtr;
        try {
            const std::optional<diagram::SolutionValues> solution = lastSolution(session);
            res.set_content(diagram::scene(diagramRequest(json::parse(req.body), session, solution)).dump(), "application/json");
        } catch (const diagram::DiagramError& e) {
            diagramError(res, 400, e.what());
        } catch (const json::exception& e) {
            diagramError(res, 400, std::string("Invalid JSON: ") + e.what());
        } catch (const std::exception& e) {
            diagramError(res, 500, std::string("Server error: ") + e.what());
        }
    });

    // The chart as a file to download: the body of /diagram/scene and "format" ("svg" or "pdf"); the PDF embeds the
    // TrueType fonts the server finds (a server without fonts answers 500: install fonts-dejavu-core)
    svr.Post("/api/v1/diagram/export", [&](const httplib::Request& req, httplib::Response& res) {
        auto sessionPtr = getSession(req, res);
        auto& session = *sessionPtr;
        try {
            const json body = json::parse(req.body);
            const json format = body.is_object() ? body.value("format", json("svg")) : json();
            if (!format.is_string()) throw diagram::DiagramError("\"format\" is \"svg\" or \"pdf\".");
            const std::optional<diagram::SolutionValues> solution = lastSolution(session);
            const diagram::SceneRequest request = diagramRequest(body, session, solution);
            const std::string file = diagram::chartFile(request, format.get<std::string>());
            // <model>_<diagram>.<format>, in characters a file name and the header can hold
            std::string name = (session.modelName.empty() ? std::string("diagram") : session.modelName) + "_" +
                               request.spec.value("diagram", std::string("chart"));
            for (char& c : name)
                if (!std::isalnum(static_cast<unsigned char>(c)) && c != '_' && c != '-' && c != '.') c = '_';
            res.set_header("Content-Disposition", "attachment; filename=\"" + name + "." + format.get<std::string>() + "\"");
            res.set_content(file, format == "pdf" ? "application/pdf" : "image/svg+xml");
        } catch (const diagram::DiagramError& e) {
            diagramError(res, 400, e.what());
        } catch (const json::exception& e) {
            diagramError(res, 400, std::string("Invalid JSON: ") + e.what());
        } catch (const std::exception& e) {
            diagramError(res, 500, std::string("Server error: ") + e.what());
        }
    });

    svr.Get("/api/v1/diagram/options", [&](const httplib::Request&, httplib::Response& res) {
        try {
            res.set_content(diagram::options().dump(), "application/json");
        } catch (const std::exception& e) {
            diagramError(res, 500, std::string("Server error: ") + e.what());
        }
    });

    svr.Post("/api/v1/diagram/state", [&](const httplib::Request& req, httplib::Response& res) {
        auto& session = *getSession(req, res);
        try {
            const json body = json::parse(req.body);
            if (!body.is_object() || !body.contains("fluid") || !body.at("fluid").is_string())
                throw diagram::DiagramError("A state request needs the name of its fluid (\"fluid\").");
            for (const char* key : {"x_SI", "y_SI"})
                if (!body.contains(key) || !body.at(key).is_number())
                    throw diagram::DiagramError(std::string("A state request needs the axis value \"") + key + "\" (a number in SI units).");
            std::vector<double> fractions;
            std::string basis;
            diagram::readConcentration(body, fractions, basis);
            const diagram::ChartFluid fluid = diagram::chartFluid(body.at("fluid").get<std::string>(), sessionCoolPropBackend(session),
                                                                  fractions, basis, diagram::readTotalPressure(body));
            const json state = diagram::stateAt(fluid, body.value("diagram", std::string("ph")), body.at("x_SI").get<double>(),
                                                body.at("y_SI").get<double>());
            res.set_content(json{{"state", state}}.dump(), "application/json");
        } catch (const diagram::DiagramError& e) {
            diagramError(res, 400, e.what());
        } catch (const json::exception& e) {
            diagramError(res, 400, std::string("Invalid JSON: ") + e.what());
        } catch (const std::exception& e) {
            diagramError(res, 500, std::string("Server error: ") + e.what());
        }
    });

    svr.Get("/api/v1/diagram/states", [&](const httplib::Request& req, httplib::Response& res) {
        auto& session = *getSession(req, res);
        bool solved = false;
        {
            std::lock_guard<std::mutex> lock(session.resultMutex);
            solved = session.hasResult && session.lastResult.success;
        }
        json states;
        if (solved) {
            std::lock_guard<std::mutex> lock(session.diagramMutex);
            states = session.diagramStates;
        }
        res.set_content((states.is_object() ? states : json{{"fluids", json::object()}}).dump(), "application/json");
    });

    svr.Get("/api/v1/diagram/definitions", [&](const httplib::Request& req, httplib::Response& res) {
        auto& session = *getSession(req, res);
        std::string text;
        {
            std::lock_guard<std::mutex> lock(session.diagramMutex);
            text = session.diagramDefinitions;
        }
        res.set_content(text.empty() ? diagram::emptyDefinitions().dump() : text, "application/json");
    });

    svr.Put("/api/v1/diagram/definitions", [&](const httplib::Request& req, httplib::Response& res) {
        auto& session = *getSession(req, res);
        try {
            const json document = json::parse(req.body);
            diagram::checkDefinitions(document);
            {
                std::lock_guard<std::mutex> lock(session.diagramMutex);
                session.diagramDefinitions = document.dump(2);
            }
            res.set_content(json{{"success", true}}.dump(), "application/json");
        } catch (const diagram::DiagramError& e) {
            diagramError(res, 400, e.what());
        } catch (const json::exception& e) {
            diagramError(res, 400, std::string("Invalid JSON: ") + e.what());
        }
    });

    // ================================================================
    // Dashboards (docs/dashboards.md, docs/plans/dashboards.md §9.5)
    // ================================================================
    // `code` is the caller's copy of the model source, so that the IR and the source it reports match
    auto parseSessionForDashboard = [&](Session& session,
                                        const std::string& code,
                                        std::unique_ptr<IR>& irOut,
                                        std::unique_ptr<ParseResult>& parseOut) {
        if (code.empty()) return;
        EESParser parser;
        parser.setIncludeResolver(includeResolverFor(session));
        auto pr = std::make_unique<ParseResult>(parser.parse(code));
        if (pr->success) {
            try {
                irOut = std::make_unique<IR>(IR::fromAST(pr->program));
                try { inferVariables(*irOut); } catch (...) {}
            } catch (...) {}
        }
        parseOut = std::move(pr);
    };

    auto buildSessionDashboardData = [&](Session& session,
                                         const std::vector<RequestedPlot>& requestedPlots,
                                         const std::string& theme,
                                         bool snapshot,  // export or results.js, not the hosted view
                                         std::vector<std::string>* warnings) -> json {
        const std::string code = session.eescode();
        std::unique_ptr<IR> irPtr;
        std::unique_ptr<ParseResult> parsePtr;
        parseSessionForDashboard(session, code, irPtr, parsePtr);

        DashboardDataInput dataIn;
        dataIn.modelName = session.modelName.empty() ? "model" : session.modelName;
        dataIn.modelTitle = session.modelTitle;  // empty: the builder takes the model name
        dataIn.libraryId = session.libraryId;
        dataIn.ir = irPtr.get();
        dataIn.sourceCode = code;
        dataIn.maxIntegralRows = snapshot ? 5000 : 0;
        dataIn.requestedPlots = requestedPlots;
        dataIn.coolpropBackend = sessionCoolPropBackend(session);
        dataIn.theme = theme;
        dataIn.embedBothThemes = snapshot && theme == "auto";
        dataIn.solvedValuesFirst = snapshot;

        // Solve result snapshot (or fallback to .sol when unsolved)
        SolveResult resultCopy;
        SolveVerdict verdict;
        bool hasRes = false;
        {
            std::lock_guard<std::mutex> lock(session.resultMutex);
            hasRes = session.hasResult;
            if (hasRes) resultCopy = session.lastResult;
            verdict = session.verdict;
        }

        std::optional<SolFileData> solParsed;
        if (hasRes) {
            dataIn.numericVarsCI = &resultCopy.variables;
            dataIn.stringVarsCI = &resultCopy.stringVariables;
        } else if (const std::string solution = session.sol(); !solution.empty()) {
            solParsed = parseSolText(solution);
            dataIn.numericVarsCI = &solParsed->variables;
            dataIn.stringVarsCI = &solParsed->stringVariables;
            dataIn.extraUnits = &solParsed->units;
        }

        if (!verdict.state.empty()) {
            dataIn.statusState = verdict.state;
            dataIn.statusMessage = verdict.message;
            dataIn.solvedAt = verdict.solvedAt;
            dataIn.canTryHarder = verdict.state == "failed" && hasRes &&
                                  resultCopy.status != SolverStatus::ParseFailed &&
                                  resultCopy.status != SolverStatus::InvalidInput;
        } else if (session.solving.load()) {
            dataIn.statusState = "solving";
            dataIn.statusMessage = "Solving...";
        } else if (solParsed) {
            dataIn.statusState = "solved";
            dataIn.statusMessage = "Loaded from .sol";
        } else {
            dataIn.statusState = "unsolved";
            dataIn.statusMessage = "Not yet solved";
        }

        // Integral table (live CSV or .sol # IntegralTable)
        std::optional<IntegralTable> integralHolder;
        {
            std::string csv;
            {
                std::lock_guard<std::mutex> lock(session.integralMutex);
                csv = session.lastIntegralCSV;
            }
            if (!csv.empty()) {
                auto parsed = parseSolText("# IntegralTable\n" + csv);
                if (parsed.integralTable && parsed.integralTable->numRows() > 0) {
                    integralHolder = std::move(parsed.integralTable);
                }
            } else if (solParsed && solParsed->integralTable && solParsed->integralTable->numRows() > 0) {
                integralHolder = solParsed->integralTable;
            }
            if (integralHolder) dataIn.integralTable = &(*integralHolder);
        }

        // Parametric study (if present)
        {
            std::string paramText;
            {
                std::lock_guard<std::mutex> lock(session.parametricMutex);
                paramText = session.lastParametricResult;
            }
            if (!paramText.empty()) {
                try {
                    auto pj = json::parse(paramText);
                    if (pj.is_object() && pj.contains("sweepVariables") && pj.contains("results") &&
                        pj["sweepVariables"].is_array() && pj["results"].is_array()) {
                        json sweep = json::array();
                        for (const auto& sv : pj["sweepVariables"]) {
                            if (sv.is_object() && sv.contains("name")) sweep.push_back(sv["name"]);
                        }
                        json runs = json::array();
                        for (const auto& pt : pj["results"]) {
                            if (!pt.is_object() || !pt.value("success", false)) continue;
                            json run = json::object();
                            if (pt.contains("variables") && pt["variables"].is_object()) {
                                for (const auto& [k, v] : pt["variables"].items()) {
                                    if (v.is_number()) run[k] = v;
                                }
                            }
                            if (pt.contains("overrides") && pt["overrides"].is_object()) {
                                for (const auto& [k, v] : pt["overrides"].items()) {
                                    if (v.is_number()) run[k] = v;
                                }
                            }
                            if (!run.empty()) runs.push_back(std::move(run));
                        }
                        if (!sweep.empty() && !runs.empty()) {
                            dataIn.parametricStudy = {{"sweep", std::move(sweep)}, {"runs", std::move(runs)}};
                        }
                    }
                } catch (...) {}
            }
        }

        // Diagrams & saved plots
        {
            std::string diagText;
            {
                std::lock_guard<std::mutex> lock(session.diagramMutex);
                diagText = session.diagramDefinitions;
            }
            if (!diagText.empty()) {
                try { dataIn.diagramDefinitions = json::parse(diagText); } catch (...) {}
            }
        }
        {
            std::string plotsText;
            {
                std::lock_guard<std::mutex> lock(session.dashboardMutex);
                plotsText = session.savedPlots;
            }
            if (!plotsText.empty()) {
                try { dataIn.savedPlots = json::parse(plotsText); } catch (...) {}
            }
        }

        return buildDashboardData(dataIn, warnings);
    };

    auto checkSessionDashboard = [&](Session& session, const std::string& html) -> DashboardCheckReport {
        const std::string code = session.eescode();
        std::unique_ptr<IR> irPtr;
        std::unique_ptr<ParseResult> parsePtr;
        parseSessionForDashboard(session, code, irPtr, parsePtr);

        DashboardCheckContext ctx;
        ctx.ir = irPtr.get();
        ctx.program = parsePtr ? &parsePtr->program : nullptr;
        ctx.sourceCode = code;
        ctx.checkAssets = true;
        {
            std::lock_guard<std::mutex> lock(session.diagramMutex);
            if (!session.diagramDefinitions.empty()) {
                try { ctx.diagramDefinitions = json::parse(session.diagramDefinitions); } catch (...) {}
            }
        }
        {
            std::lock_guard<std::mutex> lock(session.dashboardMutex);
            if (!session.savedPlots.empty()) {
                try { ctx.savedPlots = json::parse(session.savedPlots); } catch (...) {}
            }
            for (const auto& [fname, _] : session.dashboardAssets) {
                ctx.availableAssets.insert(fname);
            }
        }
        return checkDashboard(html, ctx);
    };

    svr.Get("/api/v1/dashboards", [&](const httplib::Request& req, httplib::Response& res) {
        auto& session = *getSession(req, res);
        json list = json::array();
        {
            std::lock_guard<std::mutex> lock(session.dashboardMutex);
            for (const auto& [name, html] : session.dashboards) {
                auto insp = inspectDashboardHtml(html);
                list.push_back({
                    {"name", name},
                    {"title", insp.meta.title.empty() ? name : insp.meta.title},
                    {"open", insp.meta.openMode},
                    {"windowSize", insp.meta.windowSize},
                    {"stageWidth", insp.meta.stageWidth},
                    {"stageHeight", insp.meta.stageHeight},
                    {"autosolve", insp.meta.autosolve},
                    {"bytes", html.size()},
                });
            }
        }
        json j = {{"sessionId", session.sessionId}, {"dashboards", std::move(list)}};
        res.set_content(j.dump(-1, ' ', false, json::error_handler_t::replace), "application/json");
    });

    svr.Post("/api/v1/dashboards/check", [&](const httplib::Request& req, httplib::Response& res) {
        auto& session = *getSession(req, res);
        std::string html = req.body;
        if (req.get_header_value("Content-Type").find("application/json") != std::string::npos) {
            try {
                auto body = json::parse(req.body);
                html = body.value("html", "");
            } catch (const std::exception& e) {
                res.status = 400;
                res.set_content(json{{"error", std::string("Invalid JSON: ") + e.what()}}.dump(), "application/json");
                return;
            }
        }
        auto report = checkSessionDashboard(session, html);
        // A page that is not UTF-8 puts its bytes into the messages
        res.set_content(report.toJson().dump(-1, ' ', false, json::error_handler_t::replace), "application/json");
    });

    svr.Post("/api/v1/dashboards/prompt", [&](const httplib::Request& req, httplib::Response& res) {
        auto& session = *getSession(req, res);
        try {
            json body = req.body.empty() ? json::object() : json::parse(req.body);
            const std::string code = session.eescode();
            std::unique_ptr<IR> irPtr;
            std::unique_ptr<ParseResult> parsePtr;
            parseSessionForDashboard(session, code, irPtr, parsePtr);

            DashboardPromptInput pin;
            pin.modelName = session.modelName.empty() ? "model" : session.modelName;
            pin.modelTitle = session.modelTitle.empty() ? pin.modelName : session.modelTitle;
            pin.request = body.value("request", "");
            pin.dashboardName = body.value("dashboardName", "main");
            pin.includeCode = body.value("includeCode", true);
            pin.includeValues = body.value("includeValues", true);
            pin.includeCliCommands = false;
            pin.ir = irPtr.get();
            pin.program = parsePtr ? &parsePtr->program : nullptr;
            pin.sourceCode = code;

            SolveResult resultCopy;
            bool hasRes = false;
            {
                std::lock_guard<std::mutex> lock(session.resultMutex);
                hasRes = session.hasResult;
                if (hasRes) resultCopy = session.lastResult;
            }
            std::optional<SolFileData> solParsed;
            if (hasRes) {
                pin.numericVarsCI = &resultCopy.variables;
                pin.stringVarsCI = &resultCopy.stringVariables;
            } else if (const std::string solution = session.sol(); !solution.empty()) {
                solParsed = parseSolText(solution);
                pin.numericVarsCI = &solParsed->variables;
                pin.stringVarsCI = &solParsed->stringVariables;
                pin.extraUnits = &solParsed->units;
            }

            std::optional<IntegralTable> integralHolder;
            {
                std::string csv;
                {
                    std::lock_guard<std::mutex> lock(session.integralMutex);
                    csv = session.lastIntegralCSV;
                }
                if (!csv.empty()) {
                    auto p = parseSolText("# IntegralTable\n" + csv);
                    if (p.integralTable && p.integralTable->numRows() > 0) integralHolder = std::move(p.integralTable);
                } else if (solParsed && solParsed->integralTable && solParsed->integralTable->numRows() > 0) {
                    integralHolder = solParsed->integralTable;
                }
                if (integralHolder) pin.integralTable = &(*integralHolder);
            }

            {
                std::lock_guard<std::mutex> lock(session.diagramMutex);
                if (!session.diagramDefinitions.empty()) {
                    try { pin.diagramDefinitions = json::parse(session.diagramDefinitions); } catch (...) {}
                }
            }
            {
                std::lock_guard<std::mutex> lock(session.dashboardMutex);
                if (!session.savedPlots.empty()) {
                    try { pin.savedPlots = json::parse(session.savedPlots); } catch (...) {}
                }
            }
            {
                std::string paramText;
                {
                    std::lock_guard<std::mutex> lock(session.parametricMutex);
                    paramText = session.lastParametricResult;
                }
                if (!paramText.empty()) {
                    try {
                        auto pj = json::parse(paramText);
                        if (pj.is_object() && pj.contains("sweepVariables") && pj.contains("results")) {
                            json sweep = json::array();
                            for (const auto& sv : pj["sweepVariables"]) {
                                if (sv.is_object() && sv.contains("name")) sweep.push_back(sv["name"]);
                            }
                            pin.parametricStudy = {{"sweep", std::move(sweep)}, {"runs", pj["results"]}};
                        }
                    } catch (...) {}
                }
            }

            std::string prompt = buildDashboardPrompt(pin);
            res.set_content(json{{"prompt", std::move(prompt)}}.dump(), "application/json");
        } catch (const std::exception& e) {
            res.status = 400;
            res.set_content(json{{"error", e.what()}}.dump(), "application/json");
        }
    });

    svr.Put(R"(/api/v1/dashboards/assets/([^/]+))", [&](const httplib::Request& req, httplib::Response& res) {
        auto& session = *getSession(req, res);
        const std::string file = req.matches[1].str();
        if (!isAcceptedAssetName(file)) {
            res.status = 400;
            res.set_content(json{{"error", "Invalid asset filename: " + file}}.dump(
                                -1, ' ', false, json::error_handler_t::replace), "application/json");
            return;
        }
        if (req.body.size() > kMaxDashboardAssetBytes) {
            res.status = 413;
            res.set_content(json{{"error", "Asset too large (10 MB at most): " + file}}.dump(), "application/json");
            return;
        }
        {
            std::lock_guard<std::mutex> lock(session.dashboardMutex);
            session.dashboardAssets[file] = req.body;
        }
        res.set_content(json{{"success", true}, {"file", file}, {"bytes", req.body.size()}}.dump(), "application/json");
    });

    svr.Delete(R"(/api/v1/dashboards/assets/([^/]+))", [&](const httplib::Request& req, httplib::Response& res) {
        auto& session = *getSession(req, res);
        const std::string file = req.matches[1].str();
        if (!isAcceptedAssetName(file)) {
            res.status = 400;
            res.set_content(json{{"error", "Invalid asset filename"}}.dump(), "application/json");
            return;
        }
        bool existed = false;
        {
            std::lock_guard<std::mutex> lock(session.dashboardMutex);
            existed = session.dashboardAssets.erase(file) > 0;
        }
        if (!existed) {
            res.status = 404;
            res.set_content(json{{"error", "Asset not found: " + file}}.dump(), "application/json");
            return;
        }
        res.set_content(json{{"success", true}, {"file", file}}.dump(), "application/json");
    });

    svr.Get(R"(/api/v1/dashboards/([^/]+)/standalone)", [&](const httplib::Request& req, httplib::Response& res) {
        auto& session = *getSession(req, res);
        const std::string name = req.matches[1].str();
        if (!isValidDashboardName(name)) {
            res.status = 400;
            res.set_content(json{{"error", "Invalid dashboard name"}}.dump(), "application/json");
            return;
        }
        std::string html;
        std::map<std::string, std::string> assets;
        {
            std::lock_guard<std::mutex> lock(session.dashboardMutex);
            auto it = session.dashboards.find(name);
            if (it == session.dashboards.end()) {
                res.status = 404;
                res.set_content(json{{"error", "Dashboard not found: " + name}}.dump(), "application/json");
                return;
            }
            html = it->second;
            assets = session.dashboardAssets;
        }
        auto insp = inspectDashboardHtml(html);
        std::vector<std::string> warnings;
        json data = buildSessionDashboardData(session, insp.plotRefs, insp.meta.theme, true, &warnings);
        try {
            StandaloneExportOptions expOpts;
            expOpts.assets = std::move(assets);
            std::string standalone = exportStandaloneDashboard(html, data, expOpts);
            res.set_header("Content-Disposition", "attachment; filename=\"" + name + "_standalone.html\"");
            res.set_content(standalone, "text/html; charset=utf-8");
        } catch (const std::exception& e) {
            res.status = 500;
            res.set_content(json{{"error", e.what()}}.dump(), "application/json");
        }
    });

    svr.Get(R"(/api/v1/dashboards/([^/]+))", [&](const httplib::Request& req, httplib::Response& res) {
        auto& session = *getSession(req, res);
        const std::string name = req.matches[1].str();
        if (!isValidDashboardName(name)) {
            res.status = 400;
            res.set_content(json{{"error", "Invalid dashboard name"}}.dump(), "application/json");
            return;
        }
        std::string html;
        {
            std::lock_guard<std::mutex> lock(session.dashboardMutex);
            auto it = session.dashboards.find(name);
            if (it == session.dashboards.end()) {
                res.status = 404;
                res.set_content(json{{"error", "Dashboard not found: " + name}}.dump(), "application/json");
                return;
            }
            html = it->second;
        }
        // The source, for the GUI: never a page to render on this origin
        res.set_header("X-Content-Type-Options", "nosniff");
        res.set_content(html, "text/plain; charset=utf-8");
    });

    // Re-read one dashboard and the assets from the folder of the model opened from disk (§4.5).
    // Nothing else of the session changes.
    svr.Post(R"(/api/v1/dashboards/([^/]+)/reload)", [&](const httplib::Request& req, httplib::Response& res) {
        auto& session = *getSession(req, res);
        const std::string name = req.matches[1].str();
        auto fail = [&res](int status, const std::string& message) {
            res.status = status;
            res.set_content(json{{"error", message}}.dump(), "application/json");
        };
        if (!isValidDashboardName(name)) return fail(400, "Invalid dashboard name");
        if (session.openFilePath.empty())
            return fail(409, "Nothing to reload: the model was not opened from a file on disk");
        DashboardFiles files = readDashboardFolder(fs::path(session.openFilePath).parent_path());
        const auto it = files.html.find(name);
        if (it == files.html.end())
            return fail(404, "dashboards/" + name + ".html is no longer in the model's folder, or cannot be read "
                             "as UTF-8 text");
        {
            std::lock_guard<std::mutex> lock(session.dashboardMutex);
            session.dashboards[name] = std::move(it->second);
            for (auto& [file, bytes] : files.assets) session.dashboardAssets[file] = std::move(bytes);
        }
        res.set_content(json{{"success", true}}.dump(), "application/json");
    });

    svr.Put(R"(/api/v1/dashboards/([^/]+))", [&](const httplib::Request& req, httplib::Response& res) {
        auto& session = *getSession(req, res);
        const std::string name = req.matches[1].str();
        if (!isValidDashboardName(name)) {
            res.status = 400;
            res.set_content(json{{"error", "Invalid dashboard name (use letters, digits, '_' or '-')"}}.dump(),
                            "application/json");
            return;
        }
        try {
            checkUtf8Text("dashboards/" + name + ".html", req.body);
        } catch (const ZipBundleError& e) {
            res.status = 400;
            res.set_content(json{{"error", e.what()}}.dump(), "application/json");
            return;
        }
        {
            std::lock_guard<std::mutex> lock(session.dashboardMutex);
            session.dashboards[name] = req.body;
        }
        auto insp = inspectDashboardHtml(req.body);
        auto report = checkSessionDashboard(session, req.body);
        json resp = {
            {"success", true},
            {"name", name},
            {"meta", {
                {"title", insp.meta.title.empty() ? name : insp.meta.title},
                {"open", insp.meta.openMode},
                {"windowSize", insp.meta.windowSize},
                {"stageWidth", insp.meta.stageWidth},
                {"stageHeight", insp.meta.stageHeight},
                {"autosolve", insp.meta.autosolve},
            }},
            {"check", report.toJson()},
        };
        res.set_content(resp.dump(-1, ' ', false, json::error_handler_t::replace), "application/json");
    });

    svr.Delete(R"(/api/v1/dashboards/([^/]+))", [&](const httplib::Request& req, httplib::Response& res) {
        auto& session = *getSession(req, res);
        const std::string name = req.matches[1].str();
        if (!isValidDashboardName(name)) {
            res.status = 400;
            res.set_content(json{{"error", "Invalid dashboard name"}}.dump(), "application/json");
            return;
        }
        bool existed = false;
        {
            std::lock_guard<std::mutex> lock(session.dashboardMutex);
            existed = session.dashboards.erase(name) > 0;
        }
        if (!existed) {
            res.status = 404;
            res.set_content(json{{"error", "Dashboard not found: " + name}}.dump(), "application/json");
            return;
        }
        res.set_content(json{{"success", true}, {"name", name}}.dump(), "application/json");
    });

    auto handleDashboardData = [&](const httplib::Request& req, httplib::Response& res) {
        auto& session = *getSession(req, res);
        std::vector<RequestedPlot> reqPlots;
        std::string theme = "light";
        if (req.has_param("theme")) theme = req.get_param_value("theme");
        if (req.method == "POST" && !req.body.empty()) {
            try {
                auto body = json::parse(req.body);
                if (body.is_object()) {
                    if (body.contains("theme") && body["theme"].is_string()) theme = body["theme"].get<std::string>();
                    if (body.contains("plots") && body["plots"].is_array()) {
                        for (const auto& p : body["plots"]) {
                            if (!p.is_object()) continue;
                            std::string ref = p.value("ref", "");
                            if (ref.empty()) continue;
                            double w = p.value("width", 640.0);
                            double h = p.value("height", 440.0);
                            if (!std::isfinite(w) || w <= 0) w = 640.0;
                            if (!std::isfinite(h) || h <= 0) h = 440.0;
                            reqPlots.push_back({ref, w, h});
                        }
                    }
                }
            } catch (const std::exception& e) {
                res.status = 400;
                res.set_content(json{{"error", std::string("Invalid JSON: ") + e.what()}}.dump(), "application/json");
                return;
            }
        } else if (req.has_param("plots")) {
            // Optional query syntax: ?plots=ph:640x440,ts:600x400
            std::istringstream ss(req.get_param_value("plots"));
            std::string tok;
            while (std::getline(ss, tok, ',')) {
                if (tok.empty()) continue;
                RequestedPlot rp;
                auto colon = tok.find(':');
                if (colon == std::string::npos) {
                    rp.ref = tok;
                } else {
                    rp.ref = tok.substr(0, colon);
                    auto xPos = tok.find('x', colon + 1);
                    if (xPos != std::string::npos) {
                        try {
                            rp.widthPt = std::stod(tok.substr(colon + 1, xPos - colon - 1));
                            rp.heightPt = std::stod(tok.substr(xPos + 1));
                        } catch (...) {}
                    }
                }
                if (!rp.ref.empty()) reqPlots.push_back(std::move(rp));
            }
        }
        std::vector<std::string> warnings;
        json data = buildSessionDashboardData(session, reqPlots, theme, false, &warnings);
        res.set_content(data.dump(-1, ' ', false, json::error_handler_t::replace), "application/json");
    };
    svr.Get("/api/v1/dashboard-data", handleDashboardData);
    svr.Post("/api/v1/dashboard-data", handleDashboardData);

    // Saved plots (`plots.json`, docs/plans/dashboards.md §4.1, §9.5)
    auto readSavedPlotsDoc = [&](Session& session) -> json {
        std::string txt;
        {
            std::lock_guard<std::mutex> lock(session.dashboardMutex);
            txt = session.savedPlots;
        }
        if (!txt.empty()) {
            try {
                json parsed = json::parse(txt);
                if (parsed.is_object() && parsed.contains("plots") && parsed["plots"].is_array()) {
                    return parsed;
                }
                if (parsed.is_array()) {
                    return {{"format", "coolsolve-plots"}, {"version", 1}, {"plots", parsed}};
                }
            } catch (...) {}
        }
        return {{"format", "coolsolve-plots"}, {"version", 1}, {"plots", json::array()}};
    };

    svr.Get("/api/v1/plots", [&](const httplib::Request& req, httplib::Response& res) {
        auto& session = *getSession(req, res);
        res.set_content(readSavedPlotsDoc(session).dump(), "application/json");
    });

    svr.Put("/api/v1/plots", [&](const httplib::Request& req, httplib::Response& res) {
        auto& session = *getSession(req, res);
        try {
            json body = json::parse(req.body);
            json doc;
            if (body.is_array()) {
                doc = {{"format", "coolsolve-plots"}, {"version", 1}, {"plots", body}};
            } else if (body.is_object() && body.contains("plots") && body["plots"].is_array()) {
                doc = {{"format", "coolsolve-plots"}, {"version", 1}, {"plots", body["plots"]}};
            } else {
                res.status = 400;
                res.set_content(json{{"error", "Expected {\"plots\": [...]}"}}.dump(), "application/json");
                return;
            }
            checkSavedPlots(doc);
            {
                std::lock_guard<std::mutex> lock(session.dashboardMutex);
                session.savedPlots = doc.dump(2);
            }
            res.set_content(json{{"success", true}}.dump(), "application/json");
        } catch (const std::exception& e) {
            res.status = 400;
            res.set_content(json{{"error", std::string("Invalid plots: ") + e.what()}}.dump(), "application/json");
        }
    });

    svr.Put(R"(/api/v1/plots/([^/]+))", [&](const httplib::Request& req, httplib::Response& res) {
        auto& session = *getSession(req, res);
        const std::string id = req.matches[1].str();
        if (!isValidDashboardName(id)) {
            res.status = 400;
            res.set_content(json{{"error", "Invalid plot id (use letters, digits, '_' or '-')"}}.dump(), "application/json");
            return;
        }
        try {
            json spec = json::parse(req.body);
            if (!spec.is_object()) {
                res.status = 400;
                res.set_content(json{{"error", "Plot spec must be a JSON object"}}.dump(), "application/json");
                return;
            }
            spec["id"] = id;
            checkSavedPlots(json::array({spec}));
            json doc = readSavedPlotsDoc(session);
            auto& arr = doc["plots"];
            bool updated = false;
            for (auto& item : arr) {
                if (item.is_object() && item.value("id", "") == id) {
                    item = spec;
                    updated = true;
                    break;
                }
            }
            if (!updated) arr.push_back(spec);
            {
                std::lock_guard<std::mutex> lock(session.dashboardMutex);
                session.savedPlots = doc.dump(2);
            }
            res.set_content(json{{"success", true}, {"id", id}}.dump(), "application/json");
        } catch (const std::exception& e) {
            res.status = 400;
            res.set_content(json{{"error", std::string("Invalid plot: ") + e.what()}}.dump(), "application/json");
        }
    });

    svr.Delete(R"(/api/v1/plots/([^/]+))", [&](const httplib::Request& req, httplib::Response& res) {
        auto& session = *getSession(req, res);
        const std::string id = req.matches[1].str();
        json doc = readSavedPlotsDoc(session);
        auto& arr = doc["plots"];
        json next = json::array();
        bool found = false;
        for (auto& item : arr) {
            if (item.is_object() && item.value("id", "") == id) {
                found = true;
            } else {
                next.push_back(std::move(item));
            }
        }
        if (!found) {
            res.status = 404;
            res.set_content(json{{"error", "Saved plot not found: " + id}}.dump(), "application/json");
            return;
        }
        doc["plots"] = std::move(next);
        {
            std::lock_guard<std::mutex> lock(session.dashboardMutex);
            session.savedPlots = doc.dump(2);
        }
        res.set_content(json{{"success", true}, {"id", id}}.dump(), "application/json");
    });

    // POST /api/v1/inputs — rewrite directly defined model inputs (§7.3, §9.5)
    svr.Post("/api/v1/inputs", [&](const httplib::Request& req, httplib::Response& res) {
        auto& session = *getSession(req, res);
        try {
            const json body = json::parse(req.body);
            if (!body.is_object() || !body.contains("values") || !body["values"].is_object()) {
                res.status = 400;
                res.set_content(json{{"error", "Expected JSON object with \"values\" map"}}.dump(), "application/json");
                return;
            }
            const bool hasClientCode = body.contains("eescode") && body["eescode"].is_string();
            const std::string code = hasClientCode ? body["eescode"].get<std::string>() : session.eescode();
            const bool applyToSession = body.value("applyToSession", !hasClientCode);

            if (code.empty()) {
                res.status = 400;
                res.set_content(json{{"error", "Model code is empty"}}.dump(), "application/json");
                return;
            }

            EESParser parser;
            parser.setIncludeResolver(includeResolverFor(session));
            auto pr = parser.parse(code);
            if (!pr.success) {
                std::string msg = pr.errors.empty() ? "Parse error" : pr.errors[0].message;
                res.status = 400;
                res.set_content(json{{"error", "Cannot rewrite inputs: " + msg}}.dump(), "application/json");
                return;
            }

            IR ir = IR::fromAST(pr.program);
            std::vector<InputUpdate> updates;
            for (const auto& [k, v] : body["values"].items()) {
                InputUpdate upd;
                upd.name = k;
                if (v.is_string()) {
                    upd.isString = true;
                    upd.stringValue = v.get<std::string>();
                } else if (v.is_number()) {
                    upd.isString = false;
                    upd.numericValue = v.get<double>();
                } else {
                    res.status = 400;
                    res.set_content(json{{"error", "Input \"" + k + "\" value must be a number or string"}}.dump(),
                                    "application/json");
                    return;
                }
                updates.push_back(std::move(upd));
            }

            auto rw = rewriteModelInputs(code, ir, updates);
            if (!rw.ok()) {
                res.status = 400;
                res.set_content(json{{"error", rw.errors.front()}, {"errors", rw.errors}}.dump(), "application/json");
                return;
            }

            if (applyToSession) {
                session.setEescode(rw.eescode);
            }

            json changed = json::array();
            for (const auto& ch : rw.changed) {
                changed.push_back({
                    {"name", ch.name},
                    {"line", ch.line},
                    {"old", ch.oldValue},
                    {"new", ch.newValue},
                });
            }
            res.set_content(json{
                {"success", true},
                {"eescode", rw.eescode},
                {"changed", std::move(changed)},
            }.dump(), "application/json");
        } catch (const std::exception& e) {
            res.status = 400;
            res.set_content(json{{"error", e.what()}}.dump(), "application/json");
        }
    });

    // Sandboxed dashboard document & static assets: /d/{session}/... (§9.2, §9.5)
    svr.Get(R"(/d/([0-9a-f]{32})/coolsolve-dashboard\.js)", [&](const httplib::Request& req, httplib::Response& res) {
        const std::string sid = req.matches[1].str();
        if (!isValidSessionId(sid) || !sessionMgr.find(sid)) {
            res.status = 404;
            res.set_content("Session not found", "text/plain");
            return;
        }
        auto js = getDashboardRuntimeJs();
        if (!js) {
            res.status = 404;
            res.set_content("Dashboard runtime not embedded", "text/plain");
            return;
        }
        res.set_header("X-Content-Type-Options", "nosniff");
        res.set_header("Cache-Control", "no-store");
        res.set_content(*js, "application/javascript; charset=utf-8");
    });

    svr.Get(R"(/d/([0-9a-f]{32})/plotly\.js)", [&](const httplib::Request& req, httplib::Response& res) {
        const std::string sid = req.matches[1].str();
        if (!isValidSessionId(sid) || !sessionMgr.find(sid)) {
            res.status = 404;
            res.set_content("Session not found", "text/plain");
            return;
        }
        auto js = getDashboardPlotlyJs();
        if (!js) {
            res.status = 404;
            res.set_content("Plotly bundle not embedded", "text/plain");
            return;
        }
        res.set_header("X-Content-Type-Options", "nosniff");
        res.set_header("Cache-Control", "public, max-age=3600");
        res.set_content(*js, "application/javascript; charset=utf-8");
    });

    svr.Get(R"(/d/([0-9a-f]{32})/assets/([^/]+))", [&](const httplib::Request& req, httplib::Response& res) {
        const std::string sid = req.matches[1].str();
        const std::string file = req.matches[2].str();
        if (!isValidSessionId(sid) || !isValidDashboardAssetName(file)) {
            res.status = 400;
            res.set_content("Invalid request", "text/plain");
            return;
        }
        auto sessionPtr = sessionMgr.find(sid);
        if (!sessionPtr) {
            res.status = 404;
            res.set_content("Session not found", "text/plain");
            return;
        }
        std::string bytes;
        {
            std::lock_guard<std::mutex> lock(sessionPtr->dashboardMutex);
            auto it = sessionPtr->dashboardAssets.find(file);
            if (it == sessionPtr->dashboardAssets.end()) {
                res.status = 404;
                res.set_content("Asset not found", "text/plain");
                return;
            }
            bytes = it->second;
        }
        // An SVG opened by its own address must not run its scripts on this origin
        res.set_header("Content-Security-Policy",
                       "default-src 'none'; style-src 'unsafe-inline'; img-src data:; sandbox");
        res.set_header("X-Content-Type-Options", "nosniff");
        res.set_header("Cache-Control", "no-store");
        res.set_content(bytes, getMimeType(file));
    });

    svr.Get(R"(/d/([0-9a-f]{32})/([^/]+)\.html)", [&](const httplib::Request& req, httplib::Response& res) {
        const std::string sid = req.matches[1].str();
        const std::string name = req.matches[2].str();
        if (!isValidSessionId(sid) || !isValidDashboardName(name)) {
            res.status = 400;
            res.set_content("Invalid dashboard URL", "text/plain");
            return;
        }
        auto sessionPtr = sessionMgr.find(sid);
        if (!sessionPtr) {
            res.status = 404;
            res.set_content("Session not found", "text/plain");
            return;
        }
        std::string html;
        {
            std::lock_guard<std::mutex> lock(sessionPtr->dashboardMutex);
            auto it = sessionPtr->dashboards.find(name);
            if (it == sessionPtr->dashboards.end()) {
                res.status = 404;
                res.set_content("Dashboard not found", "text/plain");
                return;
            }
            html = it->second;
        }
        // Strict CSP (§9.2): sandboxed opaque origin, no network (`connect-src 'none'`),
        // scripts/assets restricted to this session's `/d/<sid>/` path. 'self' would cover every
        // GET route of the server, so the path is named with the host (both schemes: the server
        // does not know whether a proxy speaks HTTPS). `frame-ancestors` lets the GUI frame the
        // page even behind a proxy that adds X-Frame-Options: DENY.
        // A policy cannot name an IPv6 address or a host with '_': these get 'self'.
        std::string host = forwardedHost(req);
        if (host.empty()) host = req.get_header_value("Host");
        static const std::regex policyHost(R"([A-Za-z0-9.-]+(:[0-9]+)?)");
        const std::string scopeUrls = std::regex_match(host, policyHost)
            ? "http://" + host + "/d/" + sid + "/ https://" + host + "/d/" + sid + "/"
            : "'self'";
        const std::string csp =
            "default-src 'none'; "
            "script-src " + scopeUrls + " 'unsafe-inline'; "
            "style-src " + scopeUrls + " 'unsafe-inline'; "
            "img-src " + scopeUrls + " data: blob:; "
            "font-src data:; "
            "connect-src 'none'; "
            "form-action 'none'; "
            "frame-ancestors 'self'; "
            "sandbox allow-scripts";
        res.set_header("Content-Security-Policy", csp);
        res.set_header("X-Content-Type-Options", "nosniff");
        res.set_header("Cache-Control", "no-store");
        res.set_content(html, "text/html; charset=utf-8");
    });

    // ================================================================
    // Model library: the CoolSolve Library snapshot embedded in the binary.
    //   GET  /api/v1/library/menu  verified models by taxonomy (toolbar menu) + snapshot info
    //   POST /api/v1/library/open  load a model folder into the session: {"id", "file"?}
    //   GET  /library/             the dashboard (library.html): ALL models, blocked ones too
    //   GET  /library/<path>       any embedded file of the snapshot (README figures, ...)
    // READMEs are rendered by the documentation viewer (/docs/#library/models/.../README.md).
    // ================================================================
    const LibraryStore& library = embeddedLibrary();

    svr.Get("/api/v1/library/menu", [&](const httplib::Request&, httplib::Response& res) {
        json j = library.menu();
        json snap = library.snapshot();
#ifdef COOLSOLVE_EMBEDDED_LIBRARY
        snap["commit"] = embeddedLibraryCommit();
#endif
        j["snapshot"] = snap;
        res.set_content(j.dump(), "application/json");
    });

    svr.Post("/api/v1/library/open", [&](const httplib::Request& req, httplib::Response& res) {
        auto& session = *getSession(req, res);
        try {
            auto body = json::parse(req.body);
            LibraryModel model;
            std::string error;
            if (!library.loadModel(body.value("id", ""), body.value("file", ""), model, error)) {
                res.status = library.available() ? 404 : 503;
                res.set_content(json{{"error", error}}.dump(), "application/json");
                return;
            }
            beginModel(session);
            loadLibraryModelInto(session, model);

            json j = {
                {"success", true},
                {"libraryId", model.id},
                {"title", model.title},
                {"status", model.status},
                {"file", model.file},
                {"variants", model.variants},
                {"modelName", session.modelName},
                {"hasInitials", !model.initials.empty()},
                {"hasSol", !model.sol.empty()},
                {"hasConf", !model.conf.empty()},
                {"tables", model.tables.size()}
            };
            res.set_content(j.dump(), "application/json");
        } catch (const std::exception& e) {
            res.status = 400;
            res.set_content(json{{"error", e.what()}}.dump(), "application/json");
        }
    });

    // POST /api/v1/includes/open {"name"}: open a file that the session's model includes (`$INCLUDE name`,
    // resolved as for the solve) in a NEW session, for a new browser tab: {"sessionId", "modelName"}. The tab
    // adopts the session (/?session=<id>), so the model of this tab is untouched. A library model opens
    // with its folder; a file of the project with its companion files and the same project folder.
    svr.Post("/api/v1/includes/open", [&](const httplib::Request& req, httplib::Response& res) {
        auto& session = *getSession(req, res);
        try {
            auto body = json::parse(req.body);
            std::string name, error;
            IncludedSource source;
            if (!parseIncludeName(body.value("name", ""), name, error) ||
                !includeResolverFor(session)->resolve(name, nullptr, source, error)) {
                res.status = 404;
                res.set_content(json{{"error", error}}.dump(), "application/json");
                return;
            }
            LibraryModel model;
            if (source.fromLibrary && !library.loadModel(source.libraryId, source.fileName, model, error)) {
                res.status = 404;
                res.set_content(json{{"error", error}}.dump(), "application/json");
                return;
            }
            const std::string sessionId = generateSessionId();
            auto opened = sessionMgr.getOrCreate(sessionId);
            if (source.fromLibrary) {
                loadLibraryModelInto(*opened, model);
            } else {
                opened->modelName = fs::path(source.fileName).stem().string();
                opened->loadEescode(source.content);
                if (!session.openFilePath.empty()) {
                    opened->openFilePath = (fs::path(session.openFilePath).parent_path() / source.fileName).string();
                    discoverCompanionFiles(*opened);
                } else {
                    // The same project: the other files, the including model among them, and their tables
                    opened->projectFiles = session.projectFiles;
                    opened->projectFiles.erase(source.fileName);
                    const std::string stem = session.modelName.empty() ? "model" : session.modelName;
                    opened->projectFiles[stem + ".eescode"] = session.eescode();
                    opened->lookupTableCSVs = source.tables;
                    for (const auto& [file, _] : opened->projectFiles) {
                        const std::string prefix = fs::path(file).stem().string() + "-";
                        for (const auto& [table, csv] : session.lookupTableCSVs)
                            if (table.rfind(prefix, 0) == 0) opened->lookupTableCSVs[table] = csv;
                    }
                }
            }
            res.set_content(json{{"sessionId", sessionId},
                                 {"modelName", opened->modelName},
                                 {"description", source.describe()}}.dump(),
                            "application/json");
        } catch (const std::exception& e) {
            res.status = 400;
            res.set_content(json{{"error", e.what()}}.dump(), "application/json");
        }
    });

    svr.Get("/library", [](const httplib::Request&, httplib::Response& res) {
        res.set_redirect("/library/");
    });

    // Cached standalone snapshots of library dashboards, built on the fly from the embedded
    // `.sol` (values + `# IntegralTable`) and `diagrams.json` without solving (§4.4, §9.11).
    auto libDashCacheMutex = std::make_shared<std::mutex>();
    auto libDashCache = std::make_shared<std::map<std::string, std::string>>();
    svr.Get(R"(/library/(models/.*)/dashboards/([A-Za-z0-9_-]+)\.html)",
            [&library, libDashCacheMutex, libDashCache](const httplib::Request& req, httplib::Response& res) {
        const std::string folder = req.matches[1].str();
        const std::string dashName = req.matches[2].str();
        if (folder.find("..") != std::string::npos || !isValidDashboardName(dashName)) {
            res.status = 400;
            res.set_content("Invalid dashboard path", "text/plain");
            return;
        }
        const std::string cacheKey = folder + "/" + dashName;
        std::string standaloneHtml;
        {
            std::lock_guard<std::mutex> lock(*libDashCacheMutex);
            auto it = libDashCache->find(cacheKey);
            if (it != libDashCache->end()) standaloneHtml = it->second;
        }
        if (standaloneHtml.empty()) {
            LibraryModel model;
            std::string error;
            if (!library.loadModelByFolder(folder, model, error) || !model.dashboards.count(dashName)) {
                res.status = 404;
                res.set_content("Dashboard not found in the model library", "text/plain");
                return;
            }
            try {
                standaloneHtml = renderLibraryDashboardSnapshot(model, dashName);
                std::lock_guard<std::mutex> lock(*libDashCacheMutex);
                if (libDashCache->size() >= 64) libDashCache->clear();
                (*libDashCache)[cacheKey] = standaloneHtml;
            } catch (const std::exception& e) {
                res.status = 500;
                res.set_content(std::string("Dashboard snapshot failed: ") + e.what(), "text/plain");
                return;
            }
        }
        // Strictly sandboxed standalone snapshot (§9.2, D8): no network, no cookies, no parent access
        res.set_header(
            "Content-Security-Policy",
            "default-src 'none'; script-src 'unsafe-inline'; style-src 'unsafe-inline'; "
            "img-src data: blob:; font-src data:; connect-src 'none'; form-action 'none'; "
            "sandbox allow-scripts");
        res.set_header("X-Content-Type-Options", "nosniff");
        res.set_content(standaloneHtml, "text/html; charset=utf-8");
    });

    svr.Get("/library/(.*)", [&](const httplib::Request& req, httplib::Response& res) {
        std::string path = req.matches[1].str();
        if (path.empty()) path = "library.html";
        if (path.find("..") != std::string::npos) {
            res.status = 400;
            res.set_content("Invalid path", "text/plain");
            return;
        }
#ifdef COOLSOLVE_EMBEDDED_LIBRARY
        if (const EmbeddedLibraryFile* f = getEmbeddedLibraryFile(path)) {
            res.set_content(reinterpret_cast<const char*>(f->data), f->size, f->mimeType);
            res.set_header("X-Content-Type-Options", "nosniff");
            return;
        }
        res.status = 404;
        res.set_content("Not found in the model library: " + path, "text/plain");
#else
        res.status = 404;
        res.set_content("This CoolSolve build does not embed the model library", "text/plain");
#endif
    });

    // ================================================================
    // Lookup Tables REST API
    // GET  /api/v1/tables          → list all tables (names + column headers)
    // GET  /api/v1/tables/{name}   → full CSV content for one table
    // PUT  /api/v1/tables/{name}   → create/replace a table (body = CSV text)
    // DELETE /api/v1/tables/{name} → remove a table
    // ================================================================
    svr.Get("/api/v1/tables", [&](const httplib::Request& req, httplib::Response& res) {
        auto& session = *getSession(req, res);
        json tables = json::array();
        for (const auto& [name, csvContent] : session.lookupTableCSVs) {
            json t;
            t["name"] = name;
            // Parse header row for column names
            json cols = json::array();
            if (!csvContent.empty()) {
                std::istringstream ss(csvContent);
                std::string headerLine;
                if (std::getline(ss, headerLine)) {
                    // Simple CSV split (no quote handling needed for headers)
                    std::istringstream hs(headerLine);
                    std::string col;
                    while (std::getline(hs, col, ',')) {
                        // Trim whitespace and quotes
                        col.erase(0, col.find_first_not_of(" \t\r\""));
                        col.erase(col.find_last_not_of(" \t\r\"") + 1);
                        cols.push_back(col);
                    }
                }
                // Count data rows
                int rows = 0;
                std::string line;
                while (std::getline(ss, line)) {
                    if (!line.empty()) ++rows;
                }
                t["rows"] = rows;
            }
            t["columns"] = cols;
            tables.push_back(t);
        }
        json j = {{"tables", tables}};
        res.set_content(j.dump(), "application/json");
    });

    svr.Get("/api/v1/tables/:name", [&](const httplib::Request& req, httplib::Response& res) {
        auto& session = *getSession(req, res);
        std::string name = req.path_params.at("name");
        auto it = session.lookupTableCSVs.find(name);
        if (it == session.lookupTableCSVs.end()) {
            res.status = 404;
            json j = {{"error", "Table '" + name + "' not found"}};
            res.set_content(j.dump(), "application/json");
            return;
        }
        res.set_content(it->second, "text/csv");
        res.set_header("Content-Disposition", "attachment; filename=\"" + name + ".csv\"");
    });

    svr.Put("/api/v1/tables/:name", [&](const httplib::Request& req, httplib::Response& res) {
        auto& session = *getSession(req, res);
        std::string name = req.path_params.at("name");
        // Validate table name: alphanumeric, underscore, hyphen only
        for (char c : name) {
            if (!std::isalnum(static_cast<unsigned char>(c)) && c != '_' && c != '-') {
                res.status = 400;
                json j = {{"error", "Invalid table name. Use only letters, digits, underscores, hyphens."}};
                res.set_content(j.dump(), "application/json");
                return;
            }
        }
        bool isNew = session.lookupTableCSVs.find(name) == session.lookupTableCSVs.end();
        session.lookupTableCSVs[name] = req.body;
        json j = {{"success", true}, {"name", name}, {"created", isNew}};
        res.set_content(j.dump(), "application/json");
    });

    svr.Delete("/api/v1/tables/:name", [&](const httplib::Request& req, httplib::Response& res) {
        auto& session = *getSession(req, res);
        std::string name = req.path_params.at("name");
        auto it = session.lookupTableCSVs.find(name);
        if (it == session.lookupTableCSVs.end()) {
            res.status = 404;
            json j = {{"error", "Table '" + name + "' not found"}};
            res.set_content(j.dump(), "application/json");
            return;
        }
        session.lookupTableCSVs.erase(it);
        json j = {{"success", true}, {"name", name}};
        res.set_content(j.dump(), "application/json");
    });

    // ================================================================
    // Bundle download (ZIP of all model files + debug if present)
    // ================================================================
    svr.Get("/api/v1/files/bundle", [&](const httplib::Request& req, httplib::Response& res) {
        auto& session = *getSession(req, res);
        std::string stem = session.modelName.empty() ? "model" : session.modelName;
        
        std::vector<std::pair<std::string, std::string>> files;
        const std::string code = session.eescode();
        const std::string solution = session.sol();
        if (!code.empty())
            files.push_back({stem + ".eescode", code});
        if (!session.initialsContent.empty())
            files.push_back({stem + ".initials", session.initialsContent});
        if (!solution.empty())
            files.push_back({stem + ".sol", solution});
        if (!session.confContent.empty())
            files.push_back({"coolsolve.conf", session.confContent});

        // The file of a lookup table: "<modelStem>-<tableName>.csv" (the convention of the on-disk loader,
        // lookup_table.h), except a table "<stem>-<table>" of another .eescode file of the project, which
        // keeps that name ("<stem>-<table>.csv", next to its file)
        auto tableFile = [&](const std::string& table) {
            for (const auto& [file, _] : session.projectFiles) {
                const std::string prefix = toLowerCopy(fs::path(file).stem().string() + "-");
                if (table.size() > prefix.size() && toLowerCopy(table.substr(0, prefix.size())) == prefix)
                    return table + ".csv";
            }
            return stem + "-" + table + ".csv";
        };

        // The .eescode files of the project and every file the model includes ($INCLUDE, nested ones too),
        // next to the model: the bundle runs on its own, because a file of the model folder takes precedence
        // over the library model of the same name (it keeps the library version of this build).
        {
            std::set<std::string> written = {toLowerCopy(stem + ".eescode")};
            for (const auto& [table, _] : session.lookupTableCSVs) written.insert(toLowerCopy(tableFile(table)));
            for (const auto& [file, content] : session.projectFiles)
                if (written.insert(toLowerCopy(file)).second) files.push_back({file, content});
            EESParser parser;
            parser.setIncludeResolver(includeResolverFor(session));
            const auto parsed = parser.parse(code);
            for (const auto& inc : parsed.includes) {
                if (!written.insert(toLowerCopy(inc.source.fileName)).second) continue;
                files.push_back({inc.source.fileName, inc.source.content});
                // Its tables, named for that file ("<stem>-<table>.csv"): its routines find them again
                const std::string incStem = fs::path(inc.source.fileName).stem().string();
                for (const auto& [table, csv] : inc.source.tables)
                    if (written.insert(toLowerCopy(incStem + "-" + table + ".csv")).second)
                        files.push_back({incStem + "-" + table + ".csv", csv});
            }
        }

        // Include lookup table CSVs (tableFile above) so the bundle round-trips
        // through the on-disk loader (see lookup_table.h).
        for (const auto& [tblName, csvContent] : session.lookupTableCSVs) {
            files.push_back({tableFile(tblName), csvContent});
        }
        
        // Include LaTeX report if generated
        if (session.latexReportAvailable && !session.latexReportContent.empty())
            files.push_back({stem + "_report.tex", session.latexReportContent});
        
        // Include debug files if they exist
        if (!session.debugDir.empty() && fs::exists(session.debugDir)) {
            for (const auto& entry : fs::directory_iterator(session.debugDir)) {
                if (entry.is_regular_file()) {
                    std::string content = readFileToString(entry.path().string());
                    files.push_back({"debug_output/" + entry.path().filename().string(), content});
                }
            }
        }
        
        // Include parametric study results if present
        {
            std::lock_guard<std::mutex> lock(session.parametricMutex);
            if (!session.lastParametricResult.empty()) {
                files.push_back({"parametric_studies.json", session.lastParametricResult});
            }
        }

        // The diagram definitions (diagrams.json, docs/coolplot_integration.md §3.4)
        {
            std::lock_guard<std::mutex> lock(session.diagramMutex);
            if (!session.diagramDefinitions.empty()) files.push_back({"diagrams.json", session.diagramDefinitions});
        }

        // Saved plots (`plots.json`) and dashboards (`dashboards/*.html`, `dashboards/assets/*`,
        // plus generated `coolsolve-dashboard.js` and `results.js` for standalone file:// use, §9.7)
        {
            std::string plotsJson;
            std::map<std::string, std::string> dashCopy;
            std::map<std::string, std::string> assetsCopy;
            {
                std::lock_guard<std::mutex> lock(session.dashboardMutex);
                plotsJson = session.savedPlots;
                dashCopy = session.dashboards;
                assetsCopy = session.dashboardAssets;
            }
            if (!plotsJson.empty()) files.push_back({"plots.json", plotsJson});
            for (const auto& [fname, bytes] : assetsCopy) {
                files.push_back({"dashboards/assets/" + fname, bytes});
            }
            if (!dashCopy.empty()) {
                std::vector<RequestedPlot> allPlots;
                std::set<std::string> seenPlotRefs;
                for (const auto& [dname, dhtml] : dashCopy) {
                    files.push_back({"dashboards/" + dname + ".html", dhtml});
                    auto insp = inspectDashboardHtml(dhtml);
                    for (const auto& rp : insp.plotRefs) {
                        if (seenPlotRefs.insert(rp.ref).second) allPlots.push_back(rp);
                    }
                }
                if (auto rt = getDashboardRuntimeJs()) {
                    files.push_back({"dashboards/coolsolve-dashboard.js", *rt});
                }
                // The snapshot is optional: it must never stop the model from being saved
                try {
                    std::vector<std::string> w;
                    json snapData = buildSessionDashboardData(session, allPlots, "auto", true, &w);
                    files.push_back({"dashboards/results.js",
                                     "window.COOLSOLVE_DATA = " +
                                         snapData.dump(-1, ' ', false, json::error_handler_t::replace) + ";\n"});
                } catch (const std::exception& e) {
                    std::cerr << "[Bundle] results.js left out: " << e.what() << "\n";
                }
            }
        }

        // Include the integral trajectory CSV if present
        {
            std::lock_guard<std::mutex> lock(session.integralMutex);
            if (!session.lastIntegralCSV.empty()) {
                std::string name = session.lastIntegralCsvName.empty()
                                       ? stem + "-integral.csv" : session.lastIntegralCsvName;
                files.push_back({name, session.lastIntegralCSV});
            }
        }
        
        if (files.empty()) {
            res.status = 400;
            json j = {{"error", "No files to bundle"}};
            res.set_content(j.dump(), "application/json");
            return;
        }
        std::string zip = createZipBundle(files);
        res.set_header("Content-Disposition", "attachment; filename=\"" + stem + ".zip\"");
        res.set_content(zip, "application/zip");
    });
    
    // ================================================================
    // File upload (ZIP only)
    // ================================================================
    svr.Post("/api/v1/files/upload", [&](const httplib::Request& req, httplib::Response& res) {
        auto& session = *getSession(req, res);
        
        // Find the uploaded ZIP file
        std::string zipContent;
        std::string zipFilename;
        for (const auto& [name, file] : req.files) {
            if (endsWith(toLowerCopy(file.filename), ".zip") && file.content.size() > 4) {
                zipContent = file.content;
                zipFilename = file.filename;
                break;
            }
        }

        if (zipContent.empty()) {
            res.status = 400;
            json j = {{"error", "Please upload a .zip file"}};
            res.set_content(j.dump(), "application/json");
            return;
        }

        // Nothing of the session changes until the ZIP is read and its text files are UTF-8 (the routes
        // that return them write JSON); the user model files are checked, CoolSolve writes the others.
        std::map<std::string, std::string> extracted;
        try {
            extracted = extractZipBundle(zipContent);
            for (const auto& [zname, zcontent] : extracted)
                if (endsWith(zname, ".eescode") || endsWith(zname, ".initials") || endsWith(zname, ".sol") ||
                    endsWith(zname, ".conf") || endsWith(zname, ".csv") ||
                    zname == "plots.json" || zname == "diagrams.json" ||
                    (startsWith(zname, "dashboards/") && endsWith(toLowerCopy(zname), ".html")))
                    checkUtf8Text(zname, zcontent);
        } catch (const ZipBundleError& e) {
            res.status = 400;
            json j = {{"error", "Cannot open " + zipFilename + ": " + e.what()}};
            res.set_content(j.dump(-1, ' ', false, json::error_handler_t::replace), "application/json");
            return;
        }

        // The model: the .eescode file named like the ZIP, else the one that no other file includes (a
        // file with its .initials or .sol first), else the first. The other .eescode files are project files.
        const std::string zipStem = zipFilename.empty() ? "" : fs::path(zipFilename).stem().string();
        std::string mainEescode = pickMainEescode(extracted, zipStem);
        if (mainEescode.empty()) {
            std::string found;
            for (const auto& [zname, _] : extracted) found += (found.empty() ? "" : ", ") + zname;
            res.status = 400;
            json j = {{"error", "Cannot open " + zipFilename + ": it contains no .eescode file" +
                                    (found.empty() ? std::string(" (the archive is empty)") : " (files: " + found + ")")}};
            res.set_content(j.dump(-1, ' ', false, json::error_handler_t::replace), "application/json");
            return;
        }
        
        // Save snapshot for Back button
        session.saveSnapshot();
        
        // Clear previous state
        if (!session.debugDir.empty()) {
            std::error_code ec;
            fs::remove_all(session.debugDir, ec);
        }
        session.clearModel();
        // Set model name from ZIP filename
        if (!zipFilename.empty()) {
            session.modelName = fs::path(zipFilename).stem().string();
        }
            
        // Extract files from ZIP
        json fileList = json::array();
        bool hasDebug = false;
        for (const auto& [zname, zcontent] : extracted) {
            if (startsWith(zname, "debug_output/") && zname.size() > 13) {
                // Write debug files to session temp dir
                auto debugDir = session.tempDir / "debug_output";
                fs::create_directories(debugDir);
                std::string debugFileName = zname.substr(13);
                writeStringToFile((debugDir / debugFileName).string(), zcontent);
                session.debugDir = debugDir.string();
                hasDebug = true;
            } else if (endsWith(zname, ".eescode")) {
                if (zname == mainEescode) session.loadEescode(zcontent);
                else session.projectFiles[fs::path(zname).filename().string()] = zcontent;
                fileList.push_back(zname);
            } else if (endsWith(zname, ".initials")) {
                session.initialsContent = zcontent;
                fileList.push_back(zname);
            } else if (endsWith(zname, ".sol")) {
                session.setSol(zcontent);
                fileList.push_back(zname);
            } else if (zname == "coolsolve.conf" || endsWith(zname, ".conf")) {
                session.confContent = zcontent;
                fileList.push_back(zname);
            } else if (zname == "parametric_studies.json") {
                std::lock_guard<std::mutex> lock(session.parametricMutex);
                session.lastParametricResult = zcontent;
                fileList.push_back(zname);
            } else if (zname == "diagrams.json") {
                // The diagram definitions; a document that does not read as one is left out, not an error of the upload
                try {
                    diagram::checkDefinitions(json::parse(zcontent));
                    std::lock_guard<std::mutex> lock(session.diagramMutex);
                    session.diagramDefinitions = zcontent;
                    fileList.push_back(zname);
                } catch (const std::exception&) {
                }
            } else if (zname == "plots.json") {
                if (isSavedPlotsText(zcontent)) {
                    std::lock_guard<std::mutex> lock(session.dashboardMutex);
                    session.savedPlots = zcontent;
                    fileList.push_back(zname);
                }
            } else if (startsWith(zname, "dashboards/assets/") && zname.size() > 18) {
                std::string fname = zname.substr(18);
                if (isAcceptedAssetName(fname)) {
                    std::lock_guard<std::mutex> lock(session.dashboardMutex);
                    session.dashboardAssets[fname] = zcontent;
                    fileList.push_back(zname);
                }
            } else if (startsWith(zname, "dashboards/") && zname.size() > 11) {
                std::string rel = zname.substr(11);
                // Ignore generated runtime/snapshot files (dashboards/coolsolve-dashboard.js, dashboards/results.js)
                if (rel.find('/') == std::string::npos && endsWith(toLowerCopy(rel), ".html")) {
                    std::string dname = rel.substr(0, rel.size() - 5);
                    if (isValidDashboardName(dname)) {
                        std::lock_guard<std::mutex> lock(session.dashboardMutex);
                        session.dashboards[dname] = zcontent;
                        fileList.push_back(zname);
                    }
                }
            } else if (endsWith(zname, "_report.tex")) {
                session.latexReportContent = zcontent;
                session.latexReportAvailable = true;
                fileList.push_back(zname);
            } else if (endsWith(zname, "-integral.csv")) {
                // Integral trajectory CSV: restore into the integral session
                // state (must precede the generic CSV/lookup-table branch).
                std::lock_guard<std::mutex> lock(session.integralMutex);
                session.lastIntegralCSV = zcontent;
                session.lastIntegralCsvName = zname;
                fileList.push_back(zname);
            } else if (endsWith(zname, ".csv") && !startsWith(zname, "debug_output/")) {
                // Lookup table CSV: derive table name from filename stem
                // following the "<modelStem>-<tableName>.csv" convention.
                // If the file does not match the model prefix, fall back to
                // using the full stem as the table name so user-supplied
                // CSVs are not silently dropped during ZIP round-trips.
                std::string stem = fs::path(zname).stem().string();
                std::string tableName = stem;
                if (!session.modelName.empty()) {
                    std::string prefix = session.modelName + "-";
                    if (stem.size() > prefix.size() &&
                        stem.compare(0, prefix.size(), prefix) == 0) {
                        tableName = stem.substr(prefix.size());
                    }
                }
                session.lookupTableCSVs[tableName] = zcontent;
                fileList.push_back(zname);
            }
        }
        if (hasDebug) fileList.push_back("debug_output/");
        
        json j = {{"success", true}, {"files", fileList}, {"modelName", session.modelName},
                  {"mainFile", mainEescode}};
        res.set_content(j.dump(), "application/json");
    });
    
    // ================================================================
    // Debug output files
    // ================================================================
    svr.Get("/api/v1/debug/files", [&](const httplib::Request& req, httplib::Response& res) {
        auto& session = *getSession(req, res);
        if (session.debugDir.empty() || !fs::exists(session.debugDir)) {
            json j = {{"files", json::array()}};
            res.set_content(j.dump(), "application/json");
            return;
        }
        json files = json::array();
        for (const auto& entry : fs::directory_iterator(session.debugDir)) {
            if (entry.is_regular_file()) {
                json f;
                f["name"] = entry.path().filename().string();
                f["size"] = entry.file_size();
                files.push_back(f);
            }
        }
        json j = {{"files", files}};
        res.set_content(j.dump(), "application/json");
    });
    
    svr.Get("/api/v1/debug/file", [&](const httplib::Request& req, httplib::Response& res) {
        auto& session = *getSession(req, res);
        if (session.debugDir.empty()) {
            res.status = 404;
            json j = {{"error", "No debug output available. Run a Debug Solve first."}};
            res.set_content(j.dump(), "application/json");
            return;
        }
        auto name = req.get_param_value("name");
        if (name.empty() || name.find('/') != std::string::npos ||
            name.find('\\') != std::string::npos || name.find("..") != std::string::npos) {
            res.status = 400;
            json j = {{"error", "Invalid or missing filename"}};
            res.set_content(j.dump(), "application/json");
            return;
        }
        fs::path filePath = fs::path(session.debugDir) / name;
        if (!fs::exists(filePath)) {
            res.status = 404;
            json j = {{"error", "File not found: " + name}};
            res.set_content(j.dump(), "application/json");
            return;
        }
        std::string content = readFileToString(filePath.string());
        json j = {{"name", name}, {"content", content}};
        res.set_content(j.dump(), "application/json");
    });
    
    // ================================================================
    // LaTeX report
    // ================================================================
    
    // GET /api/v1/latex/report – return the generated LaTeX source
    svr.Get("/api/v1/latex/report", [&](const httplib::Request& req, httplib::Response& res) {
        auto& session = *getSession(req, res);
        json j;
        j["available"] = session.latexReportAvailable;
        j["content"] = session.latexReportAvailable ? session.latexReportContent : "";
        res.set_content(j.dump(), "application/json");
    });
    
    // POST /api/v1/latex/compile – compile the report to PDF and return it.
    // Body JSON: { compiler?: string, plots?: [{name: string, data: string}] }
    //   compiler  - pdflatex, xelatex or lualatex (default: pdflatex, or latexCompiler
    //              from coolsolve.conf); any other value is refused (400)
    //   plots     – array of {name, data} where data is base64-encoded PNG
    //              (the data URI prefix "data:image/png;base64," is stripped automatically);
    //              name must be letters, digits or underscores followed by ".png" (else 400)
    svr.Post("/api/v1/latex/compile", [&](const httplib::Request& req, httplib::Response& res) {
        auto& session = *getSession(req, res);
        std::cerr << "[latex/compile] Request received, latexReportAvailable=" 
                  << session.latexReportAvailable 
                  << ", contentLen=" << session.latexReportContent.size() << std::endl;
        
        if (!session.latexReportAvailable || session.latexReportContent.empty()) {
            res.status = 400;
            json j = {{"error", "No LaTeX report available. Solve with enableLatexReport = true first."}};
            res.set_content(j.dump(), "application/json");
            return;
        }
        
        // Parse request body
        std::string compiler = "pdflatex";
        bool compilerFromRequest = false;
        std::string invalidPlotName;
        std::vector<std::pair<std::string, std::string>> plots; // name → decoded PNG bytes
        
        if (!req.body.empty()) {
            try {
                auto body = json::parse(req.body);
                if (body.contains("compiler") && body["compiler"].is_string()) {
                    std::string c = body["compiler"].get<std::string>();
                    if (!c.empty()) {
                        compiler = c;
                        compilerFromRequest = true;
                    }
                }
                if (body.contains("plots") && body["plots"].is_array()) {
                    for (const auto& p : body["plots"]) {
                        if (!p.contains("name") || !p.contains("data")) continue;
                        std::string name = p["name"].get<std::string>();
                        if (!isValidPlotFileName(name)) {
                            invalidPlotName = name;
                            break;
                        }
                        std::string data = p["data"].get<std::string>();
                        // Strip data URI prefix if present
                        const std::string prefix = "data:image/png;base64,";
                        if (data.size() > prefix.size() &&
                            data.compare(0, prefix.size(), prefix) == 0) {
                            data = data.substr(prefix.size());
                        }
                        std::string decoded = base64Decode(data);
                        if (!decoded.empty()) {
                            plots.push_back({name, std::move(decoded)});
                        }
                    }
                }
            } catch (...) {
                // Proceed with defaults if parsing fails
            }
        }
        
        if (!invalidPlotName.empty()) {
            res.status = 400;
            json j = {{"error", "Invalid plot name '" + invalidPlotName
                                + "': use letters, digits and underscores followed by .png"}};
            res.set_content(j.dump(), "application/json");
            return;
        }

        // Without a compiler in the request, use latexCompiler from the session's conf
        bool compilerFromConf = false;
        if (!session.confContent.empty() && !compilerFromRequest) {
            // Quick grep for latexCompiler in the conf text
            std::istringstream confStream(session.confContent);
            std::string line;
            while (std::getline(confStream, line)) {
                auto trimmed = line;
                while (!trimmed.empty() && (trimmed[0] == ' ' || trimmed[0] == '\t'))
                    trimmed.erase(trimmed.begin());
                if (trimmed.empty() || trimmed[0] == '#') continue;
                auto eq = trimmed.find('=');
                if (eq == std::string::npos) continue;
                std::string key = trimmed.substr(0, eq);
                std::string val = trimmed.substr(eq + 1);
                // Trim
                while (!key.empty() && key.back() == ' ') key.pop_back();
                while (!val.empty() && val.front() == ' ') val.erase(val.begin());
                // Trailing blanks (and the CR of a CRLF file) are not part of the name
                while (!val.empty() && (val.back() == ' ' || val.back() == '\t' || val.back() == '\r'))
                    val.pop_back();
                if (key == "latexCompiler" && !val.empty()) {
                    compiler = val;
                    compilerFromConf = true;
                }
            }
        }

        if (!isAllowedLatexCompiler(compiler)) {
            res.status = 400;
            std::string where = compilerFromConf ? " (latexCompiler in coolsolve.conf)" : "";
            json j = {{"error", "LaTeX compiler '" + compiler + "' is not allowed" + where
                                + ": use pdflatex, xelatex or lualatex"}};
            res.set_content(j.dump(), "application/json");
            return;
        }
        
        // Create temporary build directory
        auto buildDir = session.tempDir / "latex_build";
        std::error_code ec;
        fs::create_directories(buildDir, ec);
        
        // Write .tex source
        std::string texName = "report.tex";
        {
            std::ofstream f(buildDir / texName, std::ios::binary);
            if (!f.is_open()) {
                res.status = 500;
                json j = {{"error", "Failed to write .tex file"}};
                res.set_content(j.dump(), "application/json");
                return;
            }
            f << session.latexReportContent;
        }
        
        // Write plot images
        for (const auto& [name, data] : plots) {
            // name passed isValidPlotFileName above
            std::ofstream f(buildDir / name, std::ios::binary);
            if (f.is_open()) {
                f.write(data.data(), static_cast<std::streamsize>(data.size()));
            }
        }

        // The diagrams of the model as vector figures (thermo_diagrams.pdf, thermo_diagram_2.pdf, ...), drawn from its
        // diagram definitions and its last solve; the report prefers them to the raster image the GUI sends, which
        // stays for a chart the tab shows without a stored definition, or a server without fonts
        {
            std::string definitions;
            {
                std::lock_guard<std::mutex> lock(session.diagramMutex);
                definitions = session.diagramDefinitions;
            }
            // The figures of an earlier compile go: a diagram removed since must not come back
            for (size_t i = 0; i < diagram::REPORT_DIAGRAMS; ++i) fs::remove(buildDir / diagram::reportDiagramFile(i), ec);
            if (!definitions.empty()) {
                const std::optional<diagram::SolutionValues> solution = lastSolution(session);
                std::vector<std::string> warnings;
                try {
                    const auto figures = diagram::reportDiagrams(json::parse(definitions), solution ? &*solution : nullptr,
                                                                 sessionCoolPropBackend(session), warnings);
                    for (const auto& [name, pdf] : figures) writeStringToFile((buildDir / name).string(), pdf);
                } catch (const std::exception& e) {
                    warnings.push_back(e.what());
                }
                for (const std::string& warning : warnings) std::cerr << "[latex/compile] " << warning << std::endl;
            }
        }
        
        if (!isShellSafePath(buildDir.string())) {
            res.status = 500;
            json j = {{"error", "The temp folder path contains characters that cannot be passed to the "
                                "LaTeX compiler safely: " + buildDir.string()}};
            res.set_content(j.dump(), "application/json");
            return;
        }

        // Run LaTeX compiler (two passes for TOC / cross-references).
        // -no-shell-escape turns \write18 off completely, whatever the TeX installation allows
        // by default. It is a TeX Live option; MiKTeX on Windows is left at its own default.
        std::string cmd = compiler + " -interaction=nonstopmode -halt-on-error"
#ifndef _WIN32
            " -no-shell-escape"
#endif
            " -output-directory=\"" + buildDir.string() + "\""
            " \"" + (buildDir / texName).string() + "\""
            " 2>&1";
        
        std::string compilerOutput;
        for (int pass = 0; pass < 2; ++pass) {
            FILE* pipe = popen(cmd.c_str(), "r");
            if (!pipe) {
                res.status = 500;
                json j = {{"error", "Failed to run " + compiler}};
                res.set_content(j.dump(), "application/json");
                return;
            }
            compilerOutput.clear();
            char buf[4096];
            while (fgets(buf, sizeof(buf), pipe)) {
                compilerOutput += buf;
            }
            int status = pclose(pipe);
            // Only fail on the second pass (first pass may have unresolved refs)
            if (pass == 1 && status != 0) {
                // Try to extract a meaningful error from the log
                std::string errMsg = "LaTeX compilation failed";
                auto excl = compilerOutput.find('!');
                if (excl != std::string::npos) {
                    auto eol = compilerOutput.find('\n', excl);
                    errMsg = compilerOutput.substr(excl, std::min(eol - excl, size_t(200)));
                }
                res.status = 422;
                json j = {{"error", errMsg}, {"log", compilerOutput.substr(0, 4000)}};
                res.set_content(j.dump(), "application/json");
                return;
            }
        }
        
        // Read the resulting PDF
        fs::path pdfPath = buildDir / "report.pdf";
        if (!fs::exists(pdfPath)) {
            res.status = 500;
            json j = {{"error", "PDF was not generated"}, {"log", compilerOutput.substr(0, 4000)}};
            res.set_content(j.dump(), "application/json");
            return;
        }
        
        std::ifstream pdfFile(pdfPath, std::ios::binary);
        std::ostringstream pdfStream;
        pdfStream << pdfFile.rdbuf();
        std::string pdfContent = pdfStream.str();
        
        // Clean up build directory (keep it small)
        // We leave it — it's in the session temp dir, cleaned on session destruction.
        
        std::string downloadName = (session.modelName.empty() ? "model" : session.modelName) + "_report.pdf";
        std::cerr << "[latex/compile] PDF generated: " << pdfContent.size() << " bytes → " << downloadName << std::endl;
        res.set_header("Content-Disposition", "attachment; filename=\"" + downloadName + "\"");
        res.set_content(pdfContent, "application/pdf");
    });
    
    // ================================================================
    // Documentation routes — serve embedded .md files + viewer shell
    // Routes:
    //   GET /docs/          → docs.html (Markdown viewer SPA shell)
    //   GET /docs/raw/{path}→ raw Markdown/JS content for the viewer
    // ================================================================

    // Redirect /docs → /docs/
    svr.Get("/docs", [](const httplib::Request&, httplib::Response& res) {
        res.set_redirect("/docs/");
    });

    // Serve the viewer shell (docs.html)
    svr.Get("/docs/", [&options](const httplib::Request&, httplib::Response& res) {
#ifdef COOLSOLVE_EMBEDDED_ASSETS
        const EmbeddedAsset* asset = getEmbeddedAsset("/docs/docs.html");
        if (asset) {
            res.set_content(reinterpret_cast<const char*>(asset->data), asset->size, "text/html");
            return;
        }
#endif
        // Filesystem fallback (dev mode or docs not embedded)
        if (!options.docsDir.empty()) {
            auto p = fs::path(options.docsDir) / "docs.html";
            if (fs::exists(p)) {
                res.set_content(readFileToString(p.string()), "text/html");
                return;
            }
        }
        res.status = 404;
        res.set_content("Documentation not available", "text/plain");
    });

    // Serve static docs assets (marked.min.js, etc.)
    svr.Get("/docs/marked.min.js", [&options](const httplib::Request&, httplib::Response& res) {
#ifdef COOLSOLVE_EMBEDDED_ASSETS
        const EmbeddedAsset* asset = getEmbeddedAsset("/docs/marked.min.js");
        if (asset) {
            res.set_content(reinterpret_cast<const char*>(asset->data), asset->size, "application/javascript");
            res.set_header("Cache-Control", "public, max-age=86400");
            return;
        }
#endif
        if (!options.docsDir.empty()) {
            auto p = fs::path(options.docsDir) / "marked.min.js";
            if (fs::exists(p)) {
                res.set_content(readFileToString(p.string()), "application/javascript");
                return;
            }
        }
        res.status = 404;
        res.set_content("Not found", "text/plain");
    });

    // Serve raw .md file content for the viewer (docs/raw/<relative-path>)
    svr.Get("/docs/raw/(.*)", [&options](const httplib::Request& req, httplib::Response& res) {
        // req.matches[1] is the relative path, e.g. "README.md" or "docs/debugging_models.md"
        std::string relPath = req.matches[1].str();
        // Basic path sanitisation — reject any traversal attempts
        if (relPath.find("..") != std::string::npos || relPath.empty()) {
            res.status = 400;
            res.set_content("Invalid path", "text/plain");
            return;
        }

        // Allow only .md files through this route
        auto ext = fs::path(relPath).extension().string();
        if (ext != ".md") {
            res.status = 403;
            res.set_content("Only .md files may be served via this route", "text/plain");
            return;
        }

#ifdef COOLSOLVE_EMBEDDED_LIBRARY
        // Model READMEs: library/models/<category>/<model>/README.md
        if (startsWith(relPath, "library/")) {
            if (const EmbeddedLibraryFile* f = getEmbeddedLibraryFile(relPath.substr(8))) {
                res.set_content(reinterpret_cast<const char*>(f->data), f->size, "text/plain; charset=utf-8");
                return;
            }
        }
#endif
#ifdef COOLSOLVE_EMBEDDED_ASSETS
        // Embedded key: "/" + relPath (e.g. "/README.md" or "/docs/debugging_models.md")
        const EmbeddedAsset* asset = getEmbeddedAsset("/" + relPath);
        if (asset) {
            res.set_content(reinterpret_cast<const char*>(asset->data), asset->size, "text/plain; charset=utf-8");
            return;
        }
#endif
        // Filesystem fallback: look relative to the docs dir
        if (!options.docsDir.empty()) {
            // relPath could be "README.md" (project root) or "docs/xxx.md"
            // Try next to docsDir's parent first (the project root), then inside docsDir
            auto parent = fs::path(options.docsDir).parent_path();
            auto candidates = {parent / relPath, fs::path(options.docsDir) / relPath};
            for (const auto& p : candidates) {
                if (fs::exists(p)) {
                    res.set_content(readFileToString(p.string()), "text/plain; charset=utf-8");
                    return;
                }
            }
        }
        res.status = 404;
        res.set_content("Page not found: " + relPath, "text/plain");
    });

    // Serve any other static asset under /docs/ (images, fonts, etc.)
    svr.Get("/docs/(.*)", [&options](const httplib::Request& req, httplib::Response& res) {
        std::string fname = req.matches[1].str();
        if (fname.find("..") != std::string::npos || fname.empty()) {
            res.status = 400;
            res.set_content("Invalid path", "text/plain");
            return;
        }
#ifdef COOLSOLVE_EMBEDDED_ASSETS
        const EmbeddedAsset* asset = getEmbeddedAsset("/docs/" + fname);
        if (asset) {
            res.set_content(reinterpret_cast<const char*>(asset->data), asset->size, asset->mimeType);
            return;
        }
#endif
        if (!options.docsDir.empty()) {
            auto p = fs::path(options.docsDir) / fname;
            if (fs::exists(p) && !fs::is_directory(p)) {
                res.set_content(readFileToString(p.string()), "application/octet-stream");
                return;
            }
        }
        res.status = 404;
        res.set_content("Not found", "text/plain");
    });

    // ================================================================
    // Static file serving (SPA)
    // ================================================================
    
#ifdef COOLSOLVE_EMBEDDED_ASSETS
    // Embedded mode: serve assets from compiled-in data
    // Serve known static assets from embedded data
    svr.Get("/.*", [](const httplib::Request& req, httplib::Response& res) {
        std::string path = req.path;
        if (startsWith(path, "/api/")) return; // Let API handlers deal with it
        if (startsWith(path, "/docs")) return;  // Let docs handlers deal with it
        if (startsWith(path, "/library")) return;  // Let the library handlers deal with it
        
        // Try exact path match
        const EmbeddedAsset* asset = getEmbeddedAsset(path);
        
        // Serve asset if found
        if (asset) {
            res.set_content(reinterpret_cast<const char*>(asset->data), asset->size, asset->mimeType);
            // Cache hashed assets for 1 year
            if (path.find("/assets/") != std::string::npos) {
                res.set_header("Cache-Control", "public, max-age=31536000, immutable");
            }
            return;
        }
        
        // SPA fallback: serve index.html for unknown routes
        const EmbeddedAsset* index = getEmbeddedAsset("/index.html");
        if (index) {
            res.set_content(reinterpret_cast<const char*>(index->data), index->size, "text/html");
            return;
        }
    });
    std::cout << "Serving GUI from embedded assets\n";
#else
    // Filesystem mode: serve from dist directory or dev server
    std::string staticDir;
    
#ifdef COOLSOLVE_GUI_DEV_DIR
    // Dev mode: serve from filesystem
    staticDir = COOLSOLVE_GUI_DEV_DIR;
    if (!options.guiDevDir.empty()) {
        staticDir = options.guiDevDir;
    }
#endif

    if (!staticDir.empty() && fs::exists(staticDir)) {
        svr.set_mount_point("/", staticDir);
        std::cout << "Serving GUI from: " << staticDir << "\n";
    }
    
    // SPA fallback: serve index.html for any non-API, non-file route
    svr.set_error_handler([&](const httplib::Request& req, httplib::Response& res) {
        if (res.status == 404 && !startsWith(req.path, "/api/")) {
            // Try to serve index.html for SPA routing
            if (!staticDir.empty()) {
                auto indexPath = fs::path(staticDir) / "index.html";
                if (fs::exists(indexPath)) {
                    std::string content = readFileToString(indexPath.string());
                    res.set_content(content, "text/html");
                    res.status = 200;
                    return;
                }
            }
            
            // If no static files, serve a minimal redirect page
            res.set_content(R"html(<!DOCTYPE html>
<html>
<head><title>CoolSolve GUI</title></head>
<body>
<h1>CoolSolve GUI</h1>
<p>The frontend is not built yet. Run <code>cd gui && npm install && npm run build</code> first.</p>
<p>Or in dev mode: <code>cd gui && npm run dev</code> (on port 5173) while the server runs on this port.</p>
<h2>API Status</h2>
<p>The API server is running. Try <a href="/api/v1/health">/api/v1/health</a></p>
</body>
</html>)html", "text/html");
            res.status = 200;
        }
    });
#endif

    // ================================================================
    // Start server
    // ================================================================
    int port = options.port;
    
    // Try to find an available port
    bool bound = false;
    for (int attempt = 0; attempt < 10; ++attempt) {
        if (svr.bind_to_port(options.host, port)) {
            bound = true;
            break;
        }
        std::cerr << "Port " << port << " is in use, trying " << (port + 1) << "\n";
        port++;
    }
    if (!bound) {
        std::cerr << "Error: cannot listen on " << options.host << " (ports " << options.port
                  << " to " << (port - 1) << ")\n";
        return 1;
    }

    // The browser opens the server on this computer: "localhost" unless the server listens
    // on one specific address that is not a loopback or wildcard address.
    const bool loopbackHost = options.host == "127.0.0.1" || options.host == "localhost" ||
                              options.host == "::1";
    const bool wildcardHost = options.host == "0.0.0.0" || options.host == "::";
    std::string urlHost = (loopbackHost || wildcardHost) ? std::string("localhost") : options.host;
    if (urlHost.find(':') != std::string::npos) urlHost = "[" + urlHost + "]";  // IPv6 literal
    std::string url = "http://" + urlHost + ":" + std::to_string(port);
    std::cout << "\n";
    std::cout << "╔══════════════════════════════════════════╗\n";
    std::cout << "║         CoolSolve GUI Server             ║\n";
    std::cout << "╠══════════════════════════════════════════╣\n";
    std::cout << "║  URL: " << std::left << std::setw(35) << url << "║\n";
    std::cout << "║  Press Ctrl+C to stop                    ║\n";
    std::cout << "╚══════════════════════════════════════════╝\n";
    std::cout << "\n";
    if (!loopbackHost) {
        std::cerr << "[Warning] Listening on " << options.host << ", reachable from other computers. "
                     "The GUI has no authentication: put it behind a reverse proxy that has "
                     "(docs/deployment_ubuntu_apache.md)." << std::endl;
    }
    
    // Warmup CoolProp in background thread
    std::thread warmupThread([&]() {
        double ms = warmupCoolProp();
        coolpropReady.store(true);
        std::cout << "CoolProp warmed up in " << std::fixed << std::setprecision(0) << ms << " ms\n";
    });
    warmupThread.detach();
    
    // Open browser
    if (options.openBrowser) {
        // Small delay to let server start
        std::thread([url]() {
            std::this_thread::sleep_for(std::chrono::milliseconds(500));
            openBrowser(url);
        }).detach();
    }
    
    // Listen (blocking)
    svr.listen_after_bind();
    
    return 0;
}

} // namespace coolsolve

#endif // COOLSOLVE_GUI
