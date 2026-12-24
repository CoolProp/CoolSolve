#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include "coolsolve/dashboard.h"
#include "coolsolve/ir.h"
#include "coolsolve/model_inputs.h"
#include "coolsolve/parser.h"
#include "coolsolve/runner.h"
#include "coolsolve/variable_inference.h"

#include <filesystem>
#include <fstream>
#include <sstream>

namespace fs = std::filesystem;
using namespace coolsolve;

namespace {

IR parseToIR(const std::string& code, ParseResult* outParse = nullptr) {
    EESParser parser;
    auto pr = parser.parse(code);
    REQUIRE(pr.success);
    IR ir = IR::fromAST(pr.program);
    try {
        inferVariables(ir);
    } catch (...) {}
    if (outParse) *outParse = std::move(pr);
    return ir;
}

std::string readWholeFile(const fs::path& p) {
    std::ifstream in(p, std::ios::binary);
    REQUIRE(in.is_open());
    std::ostringstream ss;
    ss << in.rdbuf();
    return ss.str();
}

}  // namespace

// ============================================================================
// Model input detection & rewriting (§7)
// ============================================================================

TEST_CASE("Model inputs detection: scalars, array elements, strings, and exclusions", "[dashboard][inputs]") {
    const std::string code = R"(
"Inputs and non-inputs"
T_ev = 8 [°C]            "evaporation temperature [°C]"
Q_dot = -30E3 [W]
T[1] = 50 [°C]
P[1] = 1000E3 [Pa]
R$ = 'R134a'
$IF R$ = 'R1234yf'
  factor = 0.9
$ELSE
  factor = 1.0
$ENDIF
N = 3000 / 60
y = T_ev + T[1]
dup_var = 1
dup_var = 2
pinch = min(y, T_ev)
pinch = 10

FUNCTION helper(a)
  local_const = 42
  helper = a + local_const
END

z = helper(N)
)";

    IR ir = parseToIR(code);
    auto inputs = findModelInputs(ir, code);

    const ModelInput* tEv = findModelInputByName(inputs, "t_ev");
    REQUIRE(tEv != nullptr);
    CHECK_FALSE(tEv->isString);
    CHECK_FALSE(tEv->isArrayElement);
    CHECK(tEv->numericValue == Catch::Approx(8.0));
    CHECK(tEv->units == "°C");
    CHECK(tEv->description == "evaporation temperature [°C]");

    const ModelInput* qDot = findModelInputByName(inputs, "Q_dot");
    REQUIRE(qDot != nullptr);
    CHECK(qDot->numericValue == Catch::Approx(-30000.0));
    CHECK(qDot->units == "W");

    const ModelInput* t1 = findModelInputByName(inputs, "T[1]");
    REQUIRE(t1 != nullptr);
    CHECK(t1->isArrayElement);
    CHECK(t1->numericValue == Catch::Approx(50.0));

    const ModelInput* p1 = findModelInputByName(inputs, "P[1]");
    REQUIRE(p1 != nullptr);
    CHECK(p1->isArrayElement);
    CHECK(p1->numericValue == Catch::Approx(1e6));

    const ModelInput* rStr = findModelInputByName(inputs, "R$");
    REQUIRE(rStr != nullptr);
    CHECK(rStr->isString);
    CHECK(rStr->stringValue == "R134a");
    // Candidate options should include both R134a and R1234yf from the $IF directive
    REQUIRE(rStr->options.size() == 2);
    CHECK(rStr->options[0] == "R134a");
    CHECK(rStr->options[1] == "R1234yf");

    // Active branch of $IF is an input; disabled branch does not cause duplicate
    const ModelInput* fac = findModelInputByName(inputs, "factor");
    REQUIRE(fac != nullptr);
    CHECK(fac->numericValue == Catch::Approx(1.0));

    // The implicit form of EES: one constant, and an equation that computes the same variable
    REQUIRE(findModelInputByName(inputs, "pinch") != nullptr);
    CHECK(findModelInputByName(inputs, "pinch")->numericValue == Catch::Approx(10.0));
    const auto pinched = rewriteModelInputs(code, ir, {{"pinch", false, 5.0, ""}});
    REQUIRE(pinched.ok());
    std::string expected = code;
    expected.replace(expected.find("pinch = 10"), 10, "pinch = 5");
    CHECK(pinched.eescode == expected);  // the line of the constant only

    // Exclusions
    CHECK(findModelInputByName(inputs, "N") == nullptr);
    CHECK(findModelInputByName(inputs, "y") == nullptr);
    CHECK(findModelInputByName(inputs, "dup_var") == nullptr);
    CHECK(findModelInputByName(inputs, "local_const") == nullptr);

    // Explanations for non-inputs are actionable
    CHECK(explainNotModelInput(ir, "N").find("constant") != std::string::npos);
    CHECK(explainNotModelInput(ir, "dup_var").find("more than once") != std::string::npos);
    CHECK(explainNotModelInput(ir, "nonexistent").find("not a variable") != std::string::npos);
}

TEST_CASE("Model inputs rewrite preserves comments, units, multi-statement lines, and validates errors", "[dashboard][inputs]") {
    const std::string code =
        "  T_ev = 8 [°C] \"evap temp\"\n"
        "T[1] = 50 ; P[1] = 1000E3 [Pa]\n"
        "R$ = 'R134a' {refrigerant}\n"
        "N = 3000/60\n"
        "y = T_ev + T[1]\n";

    IR ir = parseToIR(code);

    SECTION("Batch rewrite succeeds and preserves surrounding text") {
        std::vector<InputUpdate> updates = {
            {"t_ev", false, -5.5, ""},
            {"T[1]", false, 65.0, ""},
            {"P[1]", false, 1200000.0, ""},
            {"R$", true, 0.0, "R1234yf"},
        };
        auto res = rewriteModelInputs(code, ir, updates);
        REQUIRE(res.ok());
        REQUIRE(res.changed.size() == 4);
        CHECK(res.eescode.find("  T_ev = -5.5 [°C] \"evap temp\"") != std::string::npos);
        CHECK(res.eescode.find("T[1] = 65 ; P[1] = 1200000 [Pa]") != std::string::npos);
        CHECK(res.eescode.find("R$ = 'R1234yf' {refrigerant}") != std::string::npos);
        // Re-parsed rewritten code produces the new values
        IR ir2 = parseToIR(res.eescode);
        auto in2 = findModelInputs(ir2, res.eescode);
        CHECK(findModelInputByName(in2, "T_ev")->numericValue == Catch::Approx(-5.5));
        CHECK(findModelInputByName(in2, "R$")->stringValue == "R1234yf");
    }

    SECTION("Negative cases reject non-inputs, type mismatches, and unsafe strings") {
        auto r1 = rewriteModelInputs(code, ir, {{"N", false, 50.0, ""}});
        CHECK_FALSE(r1.ok());
        CHECK(r1.eescode == code);

        auto r2 = rewriteModelInputs(code, ir, {{"T_ev", true, 0.0, "oops"}});
        CHECK_FALSE(r2.ok());

        auto r3 = rewriteModelInputs(code, ir, {{"R$", false, 1.0, ""}});
        CHECK_FALSE(r3.ok());

        auto r4 = rewriteModelInputs(code, ir, {{"R$", true, 0.0, "bad'quote"}});
        CHECK_FALSE(r4.ok());

        auto r5 = rewriteModelInputs(code, ir, {{"T_ev", false, std::numeric_limits<double>::quiet_NaN(), ""}});
        CHECK_FALSE(r5.ok());
    }
}

// ============================================================================
// .sol parser (values, units, strings, # IntegralTable)
// ============================================================================

TEST_CASE("Inputs are rewritten on their own line only", "[dashboard][inputs]") {
    const std::string code =
        "{ old\nx[1] = 3\nT = 5\n}\n"
        "DUPLICATE i=1,2\n  x[i] = 10\nEND\n"
        "T = (10)\n";
    IR ir = parseToIR(code);
    const auto inputs = findModelInputs(ir, code);
    CHECK(findModelInputByName(inputs, "x[1]") == nullptr);
    CHECK(explainNotModelInput(ir, "x[1]").find("DUPLICATE") != std::string::npos);

    for (const char* name : {"x[1]", "T"}) {
        const auto rw = rewriteModelInputs(code, ir, {{name, false, 1.0, ""}});
        CHECK_FALSE(rw.ok());
        CHECK(rw.eescode == code);  // the commented lines are not touched
    }
}

TEST_CASE("SolFileData parses numeric values, units, strings, # in names, and IntegralTable", "[dashboard]") {
    const std::string sol =
        "# header comment\n"
        "T_ev = 8.000000000000e+00 \"°C\"\n"
        "COP = 4.474500000000e+00 \"-\" # trailing comment\n"
        "Nu#_f = 6.200000000000e+00\n"
        "R$ = 'R134a'\n"
        "\n"
        "# IntegralTable\n"
        "t,y,dydt\n"
        "0,1,0.5\n"
        "0.5,1.25,0.5\n"
        "1,1.5,0.5\n";

    auto data = parseSolText(sol);
    REQUIRE(data.variables.count("t_ev") == 1);
    CHECK(data.variables.at("T_ev") == Catch::Approx(8.0));
    CHECK(data.units.at("T_ev") == "°C");
    CHECK(data.variables.at("COP") == Catch::Approx(4.4745));
    CHECK(data.variables.at("Nu#_f") == Catch::Approx(6.2));
    REQUIRE(data.stringVariables.count("R$") == 1);
    CHECK(data.stringVariables.at("R$") == "R134a");

    REQUIRE(data.integralTable.has_value());
    CHECK(data.integralTable->integrationVar() == "t");
    CHECK(data.integralTable->numRows() == 3);
    CHECK(data.integralTable->columns().size() == 3);
    CHECK(data.integralTable->column("y")[2] == Catch::Approx(1.5));
}

TEST_CASE("IntegralTable CSV with 2-D array columns reads back", "[dashboard]") {
    IntegralTable tbl("t");
    tbl.setColumns({"t", "T[1,1]", "T[1,2]", "y"});
    tbl.appendRow({0.0, 1.0, 2.0, 3.0});
    const SolFileData data = parseSolText("# IntegralTable\n" + tbl.toCSV());
    REQUIRE(data.integralTable.has_value());
    CHECK(data.integralTable->columns() == tbl.columns());
    CHECK(data.integralTable->column("T[1,2]").at(0) == 2.0);
    CHECK(data.integralTable->column("y").at(0) == 3.0);
}

// ============================================================================
// Embedded contract doc & HTML inspection
// ============================================================================

TEST_CASE("Embedded dashboard contract doc and HTML inspector", "[dashboard]") {
    std::string fullDoc = dashboardContractDoc();
    std::string contract = dashboardPromptContract();
    REQUIRE_FALSE(fullDoc.empty());
    REQUIRE_FALSE(contract.empty());
    CHECK(contract.find("<cs-stage>") != std::string::npos);
    CHECK(contract.find("<!-- prompt:begin -->") == std::string::npos);

    const std::string html = R"(<!doctype html>
<html>
<head>
  <meta name="coolsolve-dashboard" content="1">
  <title>Test Dashboard</title>
</head>
<body>
  <cs-dashboard autosolve="true" theme="dark" open="window" window-size="900x600"></cs-dashboard>
  <cs-stage width="800" height="450">
    <img src="assets/plant.svg">
    <cs-value x="100" y="50" name="T_1"></cs-value>
  </cs-stage>
  <cs-plot ref="ph" width="600" height="400"></cs-plot>
  <script src="coolsolve-dashboard.js"></script>
</body>
</html>)";

    auto insp = inspectDashboardHtml(html);
    CHECK(insp.meta.contractVersion == 1);
    CHECK(insp.meta.title == "Test Dashboard");
    CHECK(insp.meta.autosolve == true);
    CHECK(insp.meta.theme == "dark");
    CHECK(insp.meta.openMode == "window");
    CHECK(insp.meta.windowSize == "900x600");
    CHECK(insp.meta.stageWidth == 800);
    CHECK(insp.meta.stageHeight == 450);
    REQUIRE(insp.plotRefs.size() == 1);
    CHECK(insp.plotRefs[0].ref == "ph");
    CHECK(insp.plotRefs[0].widthPt == Catch::Approx(600.0));
    CHECK(insp.plotRefs[0].heightPt == Catch::Approx(400.0));
    CHECK_FALSE(insp.hasInlineColumnPlots);
    REQUIRE(insp.localAssets.size() == 1);
    CHECK(insp.localAssets[0] == "assets/plant.svg");

}

TEST_CASE("Dashboard HTML: entities, local assets, plot sizes and embedded JSON", "[dashboard]") {
    const auto insp = inspectDashboardHtml(
        "<title>A &amp; B &#8212; &#x3C;C&#62; &unknown;</title>"
        "<cs-plot ref=\"P &amp; h\" width=\"100%\" height=\"300\"></cs-plot>"
        "<div style=\"background:url(assets/bg.svg)\"></div>"
        "<img src=\"assets/img/a.gif\"><img src=\"assets/../../secret.txt\">");
    CHECK(insp.meta.title == "A & B \xE2\x80\x94 <C> &unknown;");
    REQUIRE(insp.plotRefs.size() == 1);
    CHECK(insp.plotRefs[0].ref == "P & h");
    CHECK(insp.plotRefs[0].widthPt == Catch::Approx(640.0));  // "100%" is not 100 pt
    CHECK(insp.plotRefs[0].heightPt == Catch::Approx(300.0));
    CHECK(insp.localAssets == std::vector<std::string>{"assets/bg.svg", "assets/img/a.gif"});
    // An emoji as two UTF-16 references: a surrogate has no UTF-8 form, and would make the JSON of the title throw
    CHECK(inspectDashboardHtml("<title>&#55357;&#xDD25; &#x1F525;</title>").meta.title ==
          "\xEF\xBF\xBD\xEF\xBF\xBD \xF0\x9F\x94\xA5");

    // The embedded data must parse back, whatever its strings hold (and Latin-1 bytes must not throw)
    nlohmann::json data = {{"text", "<!-- note --> </script> <script>"}, {"latin1", "temp\xE9rature"}};
    StandaloneExportOptions opts;
    opts.runtimeJsOverride = "/*RUNTIME*/";
    const std::string out = exportStandaloneDashboard("<body></body>", data, opts);
    const std::string open = "id=\"coolsolve-data\">\n";
    const size_t begin = out.find(open) + open.size();
    const std::string json = out.substr(begin, out.find("\n</script>", begin) - begin);
    CHECK(json.find('<') == std::string::npos);
    CHECK(nlohmann::json::parse(json)["text"] == data["text"]);
}

TEST_CASE("Dashboard export: assets whose reference is written with entities are inlined", "[dashboard]") {
    StandaloneExportOptions opts;
    opts.runtimeJsOverride = "/*RUNTIME*/";
    opts.assets = {{"q.svg", "<svg>q</svg>"}, {"a&b.svg", "<svg>ab</svg>"}};
    const std::string out = exportStandaloneDashboard(
        "<body><div title=\"R&amp;D\" style=\"color:red;background:url(&quot;assets/q.svg&quot;)\"></div>"
        "<img src=\"assets/a&amp;b.svg\"><img src='./assets/a&#x26;b.svg'><img src=\"assets/q.svg\"></body>",
        nlohmann::json::object(), opts);
    const std::string q = "data:image/svg+xml;base64,PHN2Zz5xPC9zdmc+";
    const std::string ab = "data:image/svg+xml;base64,PHN2Zz5hYjwvc3ZnPg==";
    CHECK(out.rfind("<body><div title=\"R&amp;D\" style=\"color:red;background:url(&quot;" + q + "&quot;)\"></div>"
                    "<img src=\"" + ab + "\"><img src='" + ab + "'><img src=\"" + q + "\">", 0) == 0);
}

TEST_CASE("Dashboard data builder: snapshots show the solved value of an edited input", "[dashboard]") {
    const std::string code = "x = 10\nR$ = 'R134a'\ny = 8 * x\n";
    IR ir = parseToIR(code);
    const SolFileData sol = parseSolText("x = 2\ny = 16\nR$ = 'Water'\nb$ = 'loop #1'  # comment\n");
    CHECK(sol.stringVariables.at("b$") == "loop #1");

    DashboardDataInput in;
    in.ir = &ir;
    in.sourceCode = code;
    in.numericVarsCI = &sol.variables;
    in.stringVarsCI = &sol.stringVariables;

    // Hosted: the inputs follow the editor
    std::vector<std::string> warnings;
    auto doc = buildDashboardData(in, &warnings);
    CHECK(doc["variables"]["x"]["value"] == 10.0);
    CHECK(doc["variables"]["R$"]["value"] == "R134a");
    CHECK(warnings.empty());

    in.solvedValuesFirst = true;
    doc = buildDashboardData(in, &warnings);
    CHECK(doc["variables"]["x"]["value"] == 2.0);
    CHECK(doc["variables"]["R$"]["value"] == "Water");
    REQUIRE(warnings.size() == 1);
    CHECK(warnings[0].find("R$, x:") != std::string::npos);
    CHECK(doc["status"]["warning"] == warnings[0]);

    // Saved plots written by hand: an id or title that is not a string is skipped, not thrown
    in.savedPlots = nlohmann::json::parse(R"({"plots":[{"id":1,"title":"one"},{"id":2,"title":3}]})");
    in.includeAllPlots = true;
    CHECK(buildDashboardData(in)["plots"].contains("one"));

    CHECK(formatUtcTimestamp(0) == "1970-01-01T00:00:00Z");
}

TEST_CASE("Variable units come from the defining statement and look like units", "[dashboard][inputs]") {
    const std::string code =
        "P_d = 7 ; T_d = 30 \"[C]\"\n"
        "r = 5 \"ratio [0-1]\"\n"
        "s = 6 \"see [Ref 2] [m]\"\n"
        "a = 1 \"incidence angle [deg] (10 deg in the original)\"\n";
    IR ir = parseToIR(code);
    const auto inputs = findModelInputs(ir, code);
    CHECK(findModelInputByName(inputs, "P_d")->units == "");
    CHECK(findModelInputByName(inputs, "T_d")->units == "°C");
    CHECK(findModelInputByName(inputs, "r")->units == "");
    CHECK(findModelInputByName(inputs, "s")->units == "m");
    CHECK(findModelInputByName(inputs, "a")->units == "deg");
}

// ============================================================================
// Data builder (live, decimation, CoolPlot diagram)
// ============================================================================

TEST_CASE("Dashboard data builder: variables, decimation, and CoolPlot diagram", "[dashboard]") {
    const std::string code =
        "T_1 = 20 [°C] \"inlet temperature\"\n"
        "P_1 = 5e5 [Pa]\n"
        "h_1 = enthalpy(R134a, T=T_1, P=P_1)\n";
    IR ir = parseToIR(code);

    std::map<std::string, double> vars = {
        {"T_1", 20.0},
        {"P_1", 5e5},
        {"h_1", 412000.0},
    };

    IntegralTable tbl("t");
    tbl.setColumns({"t", "y"});
    for (int i = 0; i < 100; ++i) {
        tbl.appendRow({static_cast<double>(i), static_cast<double>(i * 2)});
    }

    DashboardDataInput in;
    in.modelName = "mini";
    in.modelTitle = "Mini model";
    in.ir = &ir;
    in.sourceCode = code;
    in.numericVars = &vars;
    in.integralTable = &tbl;
    in.maxIntegralRows = 10;

    auto doc = buildDashboardData(in);
    CHECK(doc["schema"] == "coolsolve-dashboard-data/1");
    CHECK(doc["model"]["name"] == "mini");
    CHECK(doc["variables"]["T_1"]["value"] == Catch::Approx(20.0));
    CHECK(doc["variables"]["T_1"]["input"] == true);
    CHECK(doc["variables"]["T_1"]["units"] == "°C");
    CHECK(doc["variables"]["h_1"]["input"] == false);
    CHECK(doc["variables"]["h_1"]["units"] == "J/kg");

    // Decimation: exactly 10 rows, keeping first (0) and last (99)
    REQUIRE(doc.contains("integral"));
    const auto& tCol = doc["integral"]["columns"]["t"];
    REQUIRE(tCol.size() == 10);
    CHECK(tCol.front().get<double>() == Catch::Approx(0.0));
    CHECK(tCol.back().get<double>() == Catch::Approx(99.0));
}

// ============================================================================
// Static checker: positive and negative tests (§10.4)
// ============================================================================

TEST_CASE("Dashboard static checker catches errors, warnings, and info", "[dashboard]") {
    const std::string code = R"(
T_ev = 8 [°C]
T_cond = 60 [°C]
R$ = 'R134a'
$IF R$ = 'R1234yf'
  k = 1
$ELSE
  k = 2
$ENDIF
N = 3000 / 60
COP = T_cond / (T_cond - T_ev)
)";
    ParseResult pr;
    IR ir = parseToIR(code, &pr);

    DashboardCheckContext ctx;
    ctx.ir = &ir;
    ctx.program = &pr.program;
    ctx.sourceCode = code;
    ctx.diagramDefinitions = nlohmann::json::parse(R"({
        "format": "coolsolve-diagrams",
        "version": 1,
        "diagrams": [{"name": "ph", "fluid": "R134a", "spec": {"diagram": "ph"}}]
    })");
    ctx.checkAssets = true;
    ctx.availableAssets = {"ok.svg"};

    SECTION("Clean valid dashboard has zero errors and warnings") {
        const std::string goodHtml = R"(<!doctype html>
<html>
<head><meta name="coolsolve-dashboard" content="1"><title>Good</title></head>
<body>
  <cs-stage width="600" height="400">
    <img src="assets/ok.svg">
    <cs-value x="50" y="50" name="COP" decimals="2"></cs-value>
    <cs-value x="50" y="80" expr="100 * COP / k"></cs-value>
  </cs-stage>
  <cs-input name="T_ev"></cs-input>
  <cs-input name="R$" widget="radio" options="R134a,R1234yf"></cs-input>
  <cs-button action="solve"></cs-button>
  <button data-cs-set="T_ev = -5; R$ = 'R1234yf'" data-cs-action="solve">Cold</button>
  <cs-plot ref="ph"></cs-plot>
  <script src="coolsolve-dashboard.js"></script>
  <script>CoolSolve.onFrame((ctx) => { const c = ctx.get('COP'); });</script>
</body>
</html>)";
        auto rep = checkDashboard(goodHtml, ctx);
        CHECK_FALSE(rep.hasErrors());
        CHECK(rep.warningCount() == 0);
        CHECK(rep.infoCount() == 0);
    }

    SECTION("Negative cases produce errors, warnings, suggestions, and fixup prompt") {
        const std::string badHtml = R"(<!doctype html>
<html>
<head><title>Bad</title></head>
<body>
  <cs-stage width="600" height="400">
    <div>missing xy</div>
    <img src="assets/missing.svg">
    <img src="https://example.com/blocked.png">
    <cs-value x="10" y="10" name="T_evv"></cs-value>
    <cs-value x="10" y="20" expr="COP + * 2"></cs-value>
    <cs-bogus x="10" y="30"></cs-bogus>
  </cs-stage>
  <cs-input name="N"></cs-input>
  <cs-input name="R$"></cs-input>
  <cs-button action="launch-missiles"></cs-button>
  <button data-cs-set="COP = 5; T_ev = 'notanumber'" data-cs-typo="1">Bad preset</button>
  <cs-plot ref="ts"></cs-plot>
  <cs-player></cs-player>
  <script>CoolSolve.onFrame((ctx) => { ctx.get('unknown_var'); });</script>
</body>
</html>)";
        auto rep = checkDashboard(badHtml, ctx);
        CHECK(rep.hasErrors());
        CHECK(rep.errorCount() >= 7);
        CHECK(rep.warningCount() >= 4);
        CHECK(rep.infoCount() >= 3);  // missing meta, stage child without x/y, R$ without options

        const std::string md = rep.toMarkdown();
        CHECK(md.find("T_ev") != std::string::npos);        // suggestion for T_evv
        CHECK(md.find("constant") != std::string::npos);    // explanation for N = 3000/60
        CHECK(md.find("Available refs: ph") != std::string::npos);
        CHECK(md.find("launch-missiles") != std::string::npos);
        CHECK(md.find("unknown_var") != std::string::npos);
        CHECK(md.find("external network URL") != std::string::npos);
        CHECK(md.find("missing local asset") != std::string::npos);

        const auto j = rep.toJson();
        CHECK(j["ok"] == false);
        CHECK(j["errors"].get<int>() == rep.errorCount());
        CHECK_FALSE(rep.toFixupPrompt().empty());
    }

    SECTION("Valid HTML entities, lists with commas and names are not errors") {
        const std::string arrayCode = "T[1,2] = 3\nT[2,2] = 4\ny = T[1,2] + T[2,2]\n";
        ParseResult apr;
        IR air = parseToIR(arrayCode, &apr);
        DashboardCheckContext actx;
        actx.ir = &air;
        actx.program = &apr.program;
        actx.sourceCode = arrayCode;
        actx.diagramDefinitions = nlohmann::json::parse(R"({"diagrams": [{"name": "P & h"}]})");
        const auto rep = checkDashboard(
            "<meta name=\"coolsolve-dashboard\" content=\"1\">"
            "<div data-cs-show=\"y &lt; 10 &amp;&amp; y &gt; 1\"></div>"
            "<div data-cs-translate=\"min(y, 10), T[1,2]\"></div>"
            "<cs-value expr=\".5e-3*y\"></cs-value>"
            "<cs-plot ref=\"P &amp; h\" cursor=\"T[1,2], T[2,2]\"></cs-plot>"
            "<cs-input name=\"T[1,2]\" widget=\"select\" options=\"2,4\"></cs-input>",
            actx);
        INFO(rep.toMarkdown());
        CHECK(rep.issues.empty());
    }

    SECTION("Elements, asset paths, sizes and options the page cannot use") {
        const auto rep = checkDashboard(
            "<cs-table></cs-table><cs-log></cs-log>\n"
            "<img src=\"assets/../../secret.txt\">\n"
            "<div style=\"background:url(assets/none.svg) , url(https://example.com/a.png)\"></div>\n"
            "<cs-plot ref=\"ph\" width=\"100%\"></cs-plot>\n"
            "<cs-input name=\"T_ev\" widget=\"select\" options=\"low,high\"></cs-input>\n"
            "<cs-input name=\"T_cond\" widget=\"radio\"></cs-input>\n"
            "<div data-cs-translate=\"1, 2, 3\"></div>\n"
            "<div data-cs-show=\"COP \xE2\x89\xA5 0\"></div>\n",
            ctx);
        const std::string md = rep.toMarkdown();
        INFO(md);
        CHECK(md.find("<cs-table>") != std::string::npos);
        CHECK(md.find("<cs-log>") != std::string::npos);
        CHECK(md.find("leaves the assets folder") != std::string::npos);
        CHECK(md.find("assets/none.svg") != std::string::npos);
        CHECK(md.find("https://example.com/a.png") != std::string::npos);
        CHECK(md.find("width=\"100%\"") != std::string::npos);
        CHECK(md.find("select of the numeric input \"T_ev\"") != std::string::npos);
        CHECK(md.find("radio of the numeric input \"T_cond\"") != std::string::npos);
        CHECK(md.find("expects \"x, y\"") != std::string::npos);
        CHECK_NOTHROW(rep.toJson().dump());  // no truncated UTF-8 character in a message
    }

    SECTION("INTEGRAL model missing column suggests $IntegralTable") {
        const std::string dynCode = R"(
y = 1 + INTEGRAL(dydt, t, 0, 1)
dydt = -y
extra = 2 * y
)";
        ParseResult dpr;
        IR dir = parseToIR(dynCode, &dpr);
        DashboardCheckContext dctx;
        dctx.ir = &dir;
        dctx.program = &dpr.program;
        dctx.sourceCode = dynCode;

        const std::string dynHtml = R"(<!doctype html>
<html><head><meta name="coolsolve-dashboard" content="1"></head>
<body>
  <cs-plot x="t" y="extra" cursor></cs-plot>
  <cs-player></cs-player>
</body></html>)";
        auto rep = checkDashboard(dynHtml, dctx);
        CHECK(rep.hasErrors());
        CHECK(rep.toMarkdown().find("$IntegralTable t extra") != std::string::npos);
    }
}

// ============================================================================
// Standalone exporter & end-to-end example model test
// ============================================================================

TEST_CASE("Standalone exporter: determinism, Plotly gating, asset inlining, and example cycle", "[dashboard]") {
    const fs::path exDir = fs::path(__FILE__).parent_path().parent_path() / "examples" / "dashboards";
    const fs::path modelPath = exDir / "simple_cycle.eescode";
    const fs::path diagPath = exDir / "diagrams.json";
    const fs::path htmlPath = exDir / "dashboards" / "main.html";
    REQUIRE(fs::exists(modelPath));
    REQUIRE(fs::exists(diagPath));
    REQUIRE(fs::exists(htmlPath));

    CoolSolveRunner runner(modelPath.string());
    SolverOptions opts;
    opts.verbose = false;
    REQUIRE(runner.run(opts));
    REQUIRE(runner.isSolveSuccess());

    const std::string html = readWholeFile(htmlPath);
    const std::string code = readWholeFile(modelPath);
    const nlohmann::json diagDoc = nlohmann::json::parse(readWholeFile(diagPath));

    // Checker passes with zero errors and zero warnings on the example dashboard
    DashboardCheckContext cctx;
    cctx.ir = &runner.getIR();
    cctx.program = &runner.getParseResult().program;
    cctx.sourceCode = code;
    cctx.diagramDefinitions = diagDoc;
    cctx.dashboardDir = htmlPath.parent_path().string();
    auto checkRep = checkDashboard(html, cctx);
    INFO(checkRep.toMarkdown());
    CHECK_FALSE(checkRep.hasErrors());
    CHECK(checkRep.warningCount() == 0);

    // Build dashboard data with CoolPlot diagram
    auto insp = inspectDashboardHtml(html);
    DashboardDataInput dIn;
    dIn.modelName = "simple_cycle";
    dIn.modelTitle = "R134a heat pump cycle";
    dIn.ir = &runner.getIR();
    dIn.sourceCode = code;
    dIn.statusState = "solved";
    dIn.statusMessage = "Solved";
    dIn.numericVarsCI = &runner.getSolveResult().variables;
    dIn.stringVarsCI = &runner.getSolveResult().stringVariables;
    dIn.diagramDefinitions = diagDoc;
    dIn.requestedPlots = insp.plotRefs;
    dIn.theme = "auto";
    dIn.embedBothThemes = true;

    std::vector<std::string> warnings;
    auto data = buildDashboardData(dIn, &warnings);
    REQUIRE(data["plots"].contains("ph"));
    CHECK(data["plots"]["ph"]["kind"] == "diagram");
    CHECK(data["plots"]["ph"]["svg"].get<std::string>().find("<svg") != std::string::npos);
    CHECK(data["plots"]["ph"].contains("svgDark"));
    CHECK(data["plots"]["ph"]["axes"]["x"]["key"] == "h");
    CHECK(data["plots"]["ph"]["axes"]["x"]["scale"].get<double>() == Catch::Approx(1e-3));
    CHECK(data["plots"]["ph"]["axes"]["y"]["key"] == "p");
    CHECK(data["plots"]["ph"]["axes"]["y"]["scale"].get<double>() == Catch::Approx(1e-5));
    CHECK(data["plots"]["ph"]["states"].size() == 4);

    // Standalone export of diagram-only dashboard: deterministic & does NOT inline Plotly
    StandaloneExportOptions eOpts;
    eOpts.dashboardDir = htmlPath.parent_path().string();
    eOpts.runtimeJsOverride = "/*RUNTIME_MARKER*/";
    eOpts.plotlyJsOverride = "/*PLOTLY_MARKER*/";

    const std::string out1 = exportStandaloneDashboard(html, data, eOpts);
    const std::string out2 = exportStandaloneDashboard(html, data, eOpts);
    CHECK(out1 == out2);  // deterministic
    CHECK(out1.find("id=\"coolsolve-data\"") != std::string::npos);
    CHECK(out1.find("/*RUNTIME_MARKER*/") != std::string::npos);
    CHECK(out1.find("/*PLOTLY_MARKER*/") == std::string::npos);  // diagrams need no Plotly!
    CHECK(out1.find("<script src=\"coolsolve-dashboard.js\">") == std::string::npos);

    // Inline column plot dashboard DOES inline Plotly and local SVG assets
    const std::string plotHtml =
        "<!doctype html><html><body>"
        "<img src=\"assets/logo.svg\">"
        "<cs-plot x=\"t\" y=\"y\"></cs-plot>"
        "<script src=\"coolsolve-dashboard.js\"></script></body></html>";
    StandaloneExportOptions eOpts2 = eOpts;
    eOpts2.assets["logo.svg"] = "<svg></svg>";
    const std::string outPlot = exportStandaloneDashboard(plotHtml, data, eOpts2);
    CHECK(outPlot.find("/*PLOTLY_MARKER*/") != std::string::npos);
    CHECK(outPlot.find("data:image/svg+xml;base64,") != std::string::npos);
}

TEST_CASE("Dashboard LLM prompt builder includes contract, variables, diagrams, and CLI commands", "[dashboard]") {
    const std::string code =
        "T_ev = 8 [°C] \"evaporation temp\"\n"
        "T_cond = 60 [°C]\n"
        "COP = T_cond / (T_cond - T_ev)\n"
        "P[1] = 5e5\n"
        "P[2] = 15e5\n";
    ParseResult pr;
    IR ir = parseToIR(code, &pr);

    std::map<std::string, double, CaseInsensitiveLess> solved = {
        {"T_ev", 8.0}, {"T_cond", 60.0}, {"COP", 1.1538}, {"P[1]", 5e5}, {"P[2]", 15e5},
    };
    DashboardPromptInput pin;
    pin.modelName = "hp_demo";
    pin.modelFilePath = "hp_demo.eescode";
    pin.request = "Show COP in big and a slider for T_ev";
    pin.includeCode = true;
    pin.includeValues = true;
    pin.includeCliCommands = true;
    pin.ir = &ir;
    pin.program = &pr.program;
    pin.sourceCode = code;
    pin.numericVarsCI = &solved;
    pin.diagramDefinitions = nlohmann::json::parse(R"({
        "format": "coolsolve-diagrams",
        "version": 1,
        "diagrams": [{"name": "ph", "fluid": "R134a", "spec": {"diagram": "ph"}}]
    })");

    const std::string prompt = buildDashboardPrompt(pin);
    CHECK(prompt.find("Show COP in big and a slider for T_ev") != std::string::npos);
    CHECK(prompt.find("<cs-stage>") != std::string::npos);  // embedded contract from docs/dashboards.md
    CHECK(prompt.find("`T_ev`") != std::string::npos);
    CHECK(prompt.find("evaporation temp") != std::string::npos);
    CHECK(prompt.find("`P[1..2]`") != std::string::npos);
    CHECK(prompt.find("ref=\"ph\"") != std::string::npos);
    CHECK(prompt.find("```ees") != std::string::npos);
    CHECK(prompt.find("coolsolve --dashboard-check") != std::string::npos);

    // --no-code omits the model source block
    pin.includeCode = false;
    const std::string noCode = buildDashboardPrompt(pin);
    CHECK(noCode.find("```ees") == std::string::npos);
}
