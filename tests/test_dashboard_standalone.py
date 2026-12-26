#!/usr/bin/env python3
"""
test_dashboard_standalone.py — End-to-end CLI and headless Chromium test of
Phase 1 dashboards (`--dashboard-check`, `--dashboard-export`, `--from-sol`,
and the built TypeScript dashboard runtime).

Verifies:
  1. `--dashboard-check` passes (exit 0) on the example dashboard and fails
     (exit 1) with JSON errors & fixup prompt on a broken dashboard.
  2. `--dashboard-export` on `examples/dashboards/simple_cycle.eescode` builds
     a deterministic standalone HTML file (diagram-only: no Plotly inlined),
     opens in headless Chromium with zero binding problems, displays COP &
     state values, CoolPlot p-h SVG diagram with state tooltips, disabled
     controls in standalone mode, and keeps labels placed on `<cs-stage>`
     from 1280 px down to 375 px without horizontal overflow.
  3. `--dashboard-export --from-sol` exports identically from `.sol` without
     solving.
  4. Dynamic `INTEGRAL` model exported with `--dashboard-export`: Plotly IS
     inlined, renders a real Plotly chart in Chromium, and `<cs-player>` /
     `CoolSolve.player.seek()` advances values, bindings, and the plot cursor.
  5. The hand-written dashboards `tests/fixtures/dashboards/heat_pump.html` and
     `engine.html` run cleanly with the compiled `coolsolve-dashboard.js`
     runtime and zero binding problems.
  6. Runtime behaviour on hand-written data, standalone and hosted by a test
     page (units, lists, player, keyboard, inputs, rebuild on new data).

Usage:
    python3 tests/test_dashboard_standalone.py [path/to/coolsolve]
"""

import asyncio
import functools
import http.server
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
import threading
import time
import urllib.request
from pathlib import Path

DEVTOOLS_PORT = 18639
passed = 0
failed = 0
errors: list[str] = []


def check(name: str, cond: bool, detail: str = ""):
    global passed, failed
    if cond:
        passed += 1
        print(f"  PASS  {name}")
    else:
        failed += 1
        errors.append(name)
        print(f"  FAIL  {name}" + (f"  ({detail})" if detail else ""))


def find_browser():
    for name in (os.environ.get("CHROME"), "chromium", "chromium-browser", "google-chrome", "chrome"):
        if name and shutil.which(name):
            return shutil.which(name)
    return None


def find_binary(repo_root: Path) -> Path:
    if len(sys.argv) > 1 and not sys.argv[1].startswith("-"):
        return Path(sys.argv[1]).resolve()
    for cand in (
        repo_root / "build" / "coolsolve",
        Path("./coolsolve"),
        Path("./build/coolsolve"),
    ):
        if cand.is_file():
            return cand.resolve()
    raise FileNotFoundError("coolsolve binary not found; pass its path or build in build/")


class Page:
    """Minimal Chrome DevTools Protocol client for one browser tab."""

    def __init__(self, ws):
        self.ws = ws
        self.next_id = 0
        self.pending: dict[int, asyncio.Future] = {}
        self.console_errors: list[str] = []
        self.reader = asyncio.ensure_future(self._read())

    async def _read(self):
        async for message in self.ws:
            msg = json.loads(message)
            if "id" in msg and msg["id"] in self.pending:
                self.pending.pop(msg["id"]).set_result(msg)
            elif msg.get("method") == "Runtime.exceptionThrown":
                desc = msg["params"]["exceptionDetails"].get("text", "exception")
                self.console_errors.append(desc)

    async def send(self, method: str, params: dict | None = None):
        self.next_id += 1
        cid = self.next_id
        fut = asyncio.get_running_loop().create_future()
        self.pending[cid] = fut
        await self.ws.send(json.dumps({"id": cid, "method": method, "params": params or {}}))
        res = await fut
        if "error" in res:
            raise RuntimeError(f"CDP {method} failed: {res['error']}")
        return res.get("result", {})

    async def eval(self, expr: str):
        res = await self.send("Runtime.evaluate", {"expression": expr, "returnByValue": True, "awaitPromise": True})
        if "exceptionDetails" in res:
            raise RuntimeError(f"JS exception: {res['exceptionDetails']}")
        return res.get("result", {}).get("value")

    async def wait_for(self, expr: str, timeout: float = 10.0):
        deadline = time.monotonic() + timeout
        while time.monotonic() < deadline:
            val = await self.eval(expr)
            if val:
                return val
            await asyncio.sleep(0.05)
        raise TimeoutError(f"Timed out waiting for: {expr}")

    async def goto(self, url: str):
        self.console_errors.clear()
        await self.send("Page.navigate", {"url": url})
        await self.wait_for("document.readyState === 'complete'")

    async def set_viewport(self, width: int, height: int):
        await self.send(
            "Emulation.setDeviceMetricsOverride",
            {"width": width, "height": height, "deviceScaleFactor": 1, "mobile": False},
        )
        await self.eval("new Promise(r => requestAnimationFrame(() => requestAnimationFrame(r)))")
        await asyncio.sleep(0.15)

    async def close(self):
        self.reader.cancel()


def check_llm_answers(repo_root: Path):
    """The page pasted from an LLM answer (templates.ts, run by node without a build)."""
    node = shutil.which("node")
    if not node:
        print("  SKIP  LLM answer extraction (node not found)")
        return
    page = "<!doctype html>\n<html></html>"
    answers = [
        f"CSS first:\n```css\nb {{}}\n```\nand the page:\n```html\n{page}\n```",
        f"Sure!\n```html\n{page}",
        f"Here it is:\n{page}",
        f"```\n{page}\n```",
        page,
    ]
    src = (repo_root / "gui" / "src" / "dashboard" / "templates.ts").as_uri()
    script = (
        f"import {{ extractHtmlFromLlmAnswer as f }} from {json.dumps(src)};"
        f"console.log(JSON.stringify({json.dumps(answers)}.map(f)));"
    )
    r = subprocess.run(
        [node, "--experimental-strip-types", "--input-type=module", "-e", script], capture_output=True, text=True
    )
    got = json.loads(r.stdout) if r.returncode == 0 else []
    check("LLM answer: the HTML page is extracted", got == [page] * len(answers), str(got) + r.stderr[-300:])


HOST_PAGE = """<!doctype html><html><body><iframe id="frame" width="1100" height="800"></iframe><script>
let data, delay;
const msgs = [];
const frame = document.getElementById('frame');
const toFrame = (m) => frame.contentWindow.postMessage({ source: 'coolsolve-host', ...m }, '*');
const send = (d) => { data = d; toFrame({ type: 'data', data: d }); };
function open_(page, d, ms) { data = d; delay = ms; msgs.length = 0; frame.src = page; }
window.addEventListener('message', (e) => {
  if (!e.data || e.data.source !== 'coolsolve-dashboard') return;
  msgs.push(e.data);
  if (e.data.type === 'ready') setTimeout(() => send(data), delay);
});
</script></body></html>"""


def dashboard_page(body: str) -> str:
    return (
        '<!doctype html><html><head><meta charset="utf-8"><meta name="coolsolve-dashboard" content="1"></head><body>'
        f'{body}<script src="coolsolve-dashboard.js"></script></body></html>'
    )


def data_doc(variables: dict, state: str = "solved", **extra) -> dict:
    return {"schema": "coolsolve-dashboard-data/1", "status": {"state": state}, "variables": variables, **extra}


def var(value, units="", is_input=False) -> dict:
    rec = {"value": value, "units": units, "input": is_input}
    if isinstance(value, str):
        rec["type"] = "string"
    return rec


class QuietHandler(http.server.SimpleHTTPRequestHandler):
    def log_message(self, *args):
        pass


async def run_runtime_checks(page: Page, dist: Path, folder: Path):
    """Runtime behaviour on hand-written data: standalone pages, then pages driven by a host."""
    shutil.copy(dist / "coolsolve-dashboard.js", folder)
    shutil.copy(dist / "plotly.js", folder)
    server = http.server.ThreadingHTTPServer(
        ("127.0.0.1", 0), functools.partial(QuietHandler, directory=str(folder))
    )
    threading.Thread(target=server.serve_forever, daemon=True).start()
    base = f"http://127.0.0.1:{server.server_port}"

    async def standalone(name: str, body: str, doc: dict):
        (folder / f"{name}.results.js").write_text(f"window.COOLSOLVE_DATA = {json.dumps(doc)};\n", encoding="utf-8")
        head = f'<cs-dashboard results="{name}.results.js"></cs-dashboard><script src="plotly.js"></script>'
        (folder / f"{name}.html").write_text(dashboard_page(head + body), encoding="utf-8")
        await page.goto(f"{base}/{name}.html")
        await page.wait_for("document.documentElement.classList.contains('cs-standalone')")
        await asyncio.sleep(0.15)

    problems = "[...document.querySelectorAll('.cs-problems li')].map(e => e.textContent)"
    try:
        # A snapshot taken after a code change says so
        stale = data_doc({"x": var(2)})
        stale["status"]["warning"] = "the code differs from the solution for x"
        await standalone("stale", "<cs-status></cs-status>", stale)
        shown = await page.eval("document.querySelector('cs-status').textContent")
        check("<cs-status> of a snapshot shows its warning", "differs from the solution for x" in shown, shown)

        # Values, units, names and bindings
        doc = data_doc(
            {
                "y": var(40, "C"),
                "c_p": var(1200, "J/kg-K"),
                "T|max": var(7),
                "R$": var("R245fa"),
                "T[1,2]": var(3, "C"),
                "P": var(500000, "Pa"),
            },
            integral={
                "var": "t",
                "units": {"t": "s", "P": "Pa", "Tb": "C", "gap": ""},
                "columns": {
                    "t": [1.0, 10.0, 100.0],
                    "P": [100000.0, 200000.0, 300000.0],
                    "Tb": [20.0, 25.0, 30.0],
                    "gap": [10.0, None, 30.0],
                },
            },
        )
        await standalone(
            "bindings",
            '<cs-value id="k" name="y" unit="K"></cs-value><cs-value id="degc" name="y" unit="degC"></cs-value>'
            '<cs-value id="cp" name="c_p" unit="kJ/kg·K"></cs-value><cs-value id="odd" name="T|max"></cs-value>'
            '<cs-value id="num" expr=".5e-3*2000"></cs-value><cs-value id="gap" name="gap"></cs-value>'
            '<svg width="100" height="100"><text id="fluid" data-cs-value="R$">?</text>'
            '<rect id="a" data-cs-translate="min(y, 10), 5"/><rect id="b" data-cs-translate="T[1,2], 0"/></svg>'
            '<cs-plot id="yy" x="t" y="P, Tb" y-unit="bar" x-range="0; 120"></cs-plot>'
            '<cs-plot id="log" x="t" y="gap" log-x band-x="10; 20" band-label="boil"></cs-plot>'
            '<cs-player></cs-player>',
            doc,
        )
        got = await page.eval(
            """(() => {
              const q = (s) => document.querySelector(s);
              const text = (id) => q('#' + id + ' .cs-num').textContent;
              const unit = (id) => q('#' + id + ' .cs-unit')?.textContent;
              window.CoolSolve.player.seek(10);
              const yy = q('#yy .js-plotly-plot'), log = q('#log .js-plotly-plot');
              return {
                units: [unit('k'), text('k'), unit('cp'), text('cp')],
                odd: text('odd'), num: text('num'), gap: text('gap'),
                fluid: q('#fluid').textContent,
                tr: [q('#a').getAttribute('transform'), q('#b').getAttribute('transform')],
                temp: yy.data[1].y, pres: yy.data[0].y,
                ytitle: yy.layout.yaxis.title.text, xrange: yy.layout.xaxis.range,
                gapTrace: log.data[0].y.map((v) => Number.isNaN(v)),
                decades: log._fullLayout.xaxis.range,
              };
            })()"""
        )
        probs = await page.eval(problems)
        check(
            "units: an unconvertible unit keeps the model's one; degC and kJ/kg·K are known",
            got["units"] == ["°C", "40", "kJ/kg·K", "1.2"] and len(probs) == 2 and '"K" of y' in probs[0] and '"bar" of Tb' in probs[1],
            f"{got['units']} {probs}",
        )
        check("name= is one variable, whatever its characters; .5e-3 is a number", [got["odd"], got["num"]] == ["7", "1"], str(got))
        check("data-cs-value shows a string variable", got["fluid"] == "R245fa", got["fluid"])
        check(
            "lists are split at top-level commas only",
            got["tr"] == ["translate(10 5)", "translate(3 0)"],
            str(got["tr"]),
        )
        check(
            "non-finite integral cells are gaps, not zeros",
            got["gap"] == "—" and got["gapTrace"] == [False, True, False],
            f"{got['gap']} {got['gapTrace']}",
        )
        check(
            "y-unit converts each column by its own unit",
            got["temp"] == [20, 25, 30] and [round(p, 9) for p in got["pres"]] == [1, 2, 3] and got["ytitle"] == "P [bar], Tb [°C]",
            f"{got['temp']} {got['pres']} {got['ytitle']}",
        )
        check("x-range accepts \"lo; hi\"", got["xrange"] == [0, 120], str(got["xrange"]))
        check("band label on a log axis keeps the range", got["decades"][1] < 5, str(got["decades"]))

        # The example of the AI prompt (docs/dashboards.md): its schematic, its table and its styles
        guide = (Path(__file__).parent.parent / "docs" / "dashboards.md").read_text(encoding="utf-8")
        example = re.search(r"<!-- prompt:begin -->.*?<body>(.*?)<script", guide, re.S).group(1)
        example = re.sub(r"<cs-dashboard.*?</cs-dashboard>|<cs-plot.*?</cs-plot>", "", example)
        cycle = {f"{q}[{i}]": var(v, u) for q, u, vals in (
            ("T", "", (5, 80, 45, 0)), ("P", "Pa", (3e5, 1.6e6, 1.6e6, 3e5)),
            ("h", "J/kg", (4.0e5, 4.5e5, 2.6e5, 2.6e5)), ("s", "J/kg-K", (1730, 1760, 1210, 1230)),
        ) for i, v in enumerate(vals, 1)}
        for i in range(1, 5):
            cycle[f"T[{i}]"]["units"] = "°C"
        others = {n: var(v, u, n in ("T_ev", "T_cd")) for n, v, u in (
            ("COP", 3.8, ""), ("Q_dot_cd", 9500, "W"), ("Q_dot_ev", 7000, "W"), ("W_dot_cp", 2500, "W"), ("eta_s", 0.7, "-"),
            ("T_ev", 0, "°C"), ("T_cd", 50, "°C"), ("T_w_su", 35, "°C"), ("T_w_ex", 45, "°C"), ("M_dot_w", 0.227, "kg/s"))}
        await page.set_viewport(1280, 1400)
        await standalone("example", example, data_doc({**cycle, **others}))
        got = await page.eval(
            """(() => {
              const box = (e) => { const r = e.getBoundingClientRect(); return [r.left, r.top, r.right, r.bottom]; };
              const all = (s) => [...document.querySelectorAll('cs-schematic ' + s)];
              const hit = (a, b, d = 1) => a[0] < b[2] - d && b[0] < a[2] - d && a[1] < b[3] - d && b[1] < a[3] - d;
              const bodies = all('.cs-body').map(box);
              const labels = [...all('.cs-chip'), ...all('.cs-note')].map(box);
              const over = [];
              labels.forEach((a, i) => {
                bodies.forEach((b) => { if (hit(a, b, 3)) over.push('label ' + i + ' on a unit'); });
                labels.forEach((b, j) => { if (j > i && hit(a, b, 3)) over.push('label ' + i + ' on label ' + j); });
              });
              // Along a pipe: how many units it goes through
              const through = all('.cs-line').map((p) => {
                const m = p.getScreenCTM(), n = p.getTotalLength(), seen = new Set();
                for (let l = 0; l <= n; l += 3) {
                  const q = p.getPointAtLength(l).matrixTransform(m);
                  bodies.forEach((b, k) => { if (q.x > b[0] && q.x < b[2] && q.y > b[1] && q.y < b[3]) seen.add(k); });
                }
                return seen.size;
              });
              const cards = [...document.querySelectorAll('.cs-card')].map(box);
              return {
                counts: [bodies.length, through.length, all('.cs-badge').length], over, through,
                chip: all('.cs-chip .cs-num').slice(3, 6).map((e) => e.textContent),
                head: [...document.querySelectorAll('.cs-table thead th')].map((e) => e.textContent),
                row: [...document.querySelectorAll('.cs-table tbody tr')[1].cells].map((e) => e.textContent.trim()),
                sameRow: cards[0][1] === cards[1][1] && cards[0][2] < cards[1][0],
                wide: document.documentElement.scrollWidth <= innerWidth,
              };
            })()"""
        )
        probs = await page.eval(problems)
        check("prompt example: no binding problem", probs == [], str(probs))
        check("prompt example: 6 units, 6 pipes and 4 states are drawn", got["counts"] == [6, 6, 4], str(got["counts"]))
        check("prompt example: no label covers a unit or another label", got["over"] == [], str(got["over"]))
        check("prompt example: a pipe touches its two units only", got["through"] == [2] * 6, str(got["through"]))
        check("prompt example: values in engineering units", got["chip"] == ["80 °C", "16 bar", "450 kJ/kg"], str(got["chip"]))
        check(
            "prompt example: <cs-table> has the unit in its head, its rows are named by the pipes",
            got["head"] == ["", "T [°C]", "P [bar]", "h [kJ/kg]", "s [kJ/kg-K]"]
            and got["row"] == ["2 Compressor → Condenser", "80", "16", "450", "1.76"],
            f"{got['head']} {got['row']}",
        )
        fits = await page.eval("(() => { const t = document.querySelector('cs-table'); return [t.scrollWidth, t.clientWidth]; })()")
        check("prompt example: the table fits in a half card", fits[0] <= fits[1], str(fits))
        check("prompt example: cards side by side on a wide screen", got["sameRow"] and got["wide"], str(got))
        await page.set_viewport(400, 900)
        narrow = await page.eval(
            "[document.documentElement.scrollWidth <= innerWidth,"
            " document.querySelector('cs-schematic').scrollWidth > document.querySelector('cs-schematic').clientWidth]"
        )
        check("prompt example: on a phone the schematic scrolls, not the page", narrow == [True, True], str(narrow))

        # What a language model gets wrong: the page still shows the rest
        await standalone(
            "sloppy",
            '<p><cs-value id="a" name="x"/> <b id="after">text</b></p><cs-button action="solve"/><div id="d">kept</div>'
            '<cs-schematic><cs-unit id="u" type="rocket" label="U"/><cs-unit id="v" at="1,1"/>'
            '<cs-pipe from="u" to="v"/><cs-pipe from="u" to="w"/></cs-schematic>'
            '<cs-list id="l"><cs-value name="x"></cs-value><cs-value name="x"></cs-value></cs-list>',
            data_doc({"x": var(2)}),
        )
        got = await page.eval(
            "[document.querySelector('#a .cs-num').textContent, document.getElementById('after')?.textContent,"
            " document.getElementById('d')?.textContent, document.querySelectorAll('cs-schematic .cs-body').length,"
            " document.querySelectorAll('cs-schematic .cs-line').length, getComputedStyle(document.getElementById('l')).display]"
        )
        probs = await page.eval(problems)
        check("self-closed elements do not swallow what follows", got[:3] == ["2", "text", "kept"], str(got))
        check(
            "a schematic with errors draws what it can and names the errors",
            got[3:5] == [2, 1] and len(probs) == 3 and any('"rocket"' in p for p in probs) and any('no unit "w"' in p for p in probs),
            f"{got} {probs}",
        )
        check("<cs-list> stands for <div class='cs-list'>", got[5] == "grid", str(got[5]))

        # Cells: column 0, and a second unit in a cell goes beside it; the generator of an absorption machine
        await standalone(
            "cells",
            '<cs-schematic><cs-unit id="a" type="absorber" at="1,1"></cs-unit><cs-unit id="g" type="generator" at="2,1"></cs-unit>'
            '<cs-unit id="s" type="source" at="0,1"></cs-unit><cs-unit id="b" type="box" at="2,1"></cs-unit>'
            '<cs-pipe from="s" to="a" color="heat"></cs-pipe><cs-pipe from="a" to="g"></cs-pipe><cs-pipe from="g" to="b"></cs-pipe></cs-schematic>',
            data_doc({"x": var(2)}),
        )
        got = await page.eval(
            """(() => {
              const box = [...document.querySelectorAll('cs-schematic .cs-body')].map((e) => e.getBoundingClientRect());
              const [a, g, s, b] = box.map((r) => [r.left + r.width / 2, r.top + r.height / 2]);
              return { order: s[0] < a[0] && a[0] < g[0], apart: [Math.abs(b[0] - g[0]), Math.abs(b[1] - g[1])],
                       same: box[0].height === box[1].height,
                       dashed: [...document.querySelectorAll('.cs-line')].map((e) => getComputedStyle(e).strokeDasharray !== 'none') };
            })()"""
        )
        probs = await page.eval(problems)
        check("column 0 is left of column 1", got["order"], str(got))
        near, far = sorted(got["apart"])
        check("the second unit of a cell goes to a free cell beside it", near < 1 and 50 < far < 300 and len(probs) == 1, f"{got} {probs}")
        check("a heat arrow is dashed, a pipe is not", got["dashed"] == [True, False, False], str(got))
        check("a generator with an absorber is a vessel", got["same"], str(got))

        # Units: a variable without one is in SI; ratios of kg; constants among the curves
        await standalone(
            "si",
            '<cs-value id="q" name="Q" unit="kW"></cs-value><cs-value id="m" name="M" unit="kg/s"></cs-value>'
            '<cs-value id="w" name="w" unit="kg/kg" decimals="4"></cs-value><cs-value id="g" name="Ma" unit="g/s"></cs-value><cs-value id="z" name="Q" unit="furlong"></cs-value>'
            '<cs-value id="u" name="UA" unit="W/K"></cs-value><cs-value id="x" name="x" unit="%" decimals="1"></cs-value><cs-value id="c" name="T"></cs-value>'
            '<cs-table rows="1..2" columns="a_x[i], a_y[i] in kW" names="first; second"></cs-table>'
            '<cs-plot id="p" x="t" y="T, T_amb"></cs-plot>',
            data_doc(
                {"Q": var(3109409.1), "M": var(3.5), "UA": var(20, "W/C"), "x": var(58.31, "mass %"),
                 "a_x[1]": var(1, "J"), "a_x[2]": var(2, "J"), "a_y[1]": var(1000, "W"), "a_y[2]": var(2000, "W"), "w": var(0.0095, "kg water/kg dry air"), "Ma": var(0.5, "kg/s dry air"), "T_amb": var(20, "C", True), "T": var(30, "C")},
                integral={"var": "t", "units": {"t": "s", "T": "C"}, "columns": {"t": [0.0, 1.0, 2.0], "T": [10.0, 20.0, 30.0]}},
            ),
        )
        got = await page.eval(
            "[['q', 'm', 'w', 'g'].map((i) => document.querySelector('#' + i + ' .cs-num').textContent + ' '"
            " + document.querySelector('#' + i + ' .cs-unit').textContent),"
            " document.querySelector('#p .js-plotly-plot').data.slice(0, 2).map((d) => [d.name, ...d.y]),"
            " document.querySelector('#p .js-plotly-plot').layout.yaxis.title.text]"
        )
        probs = await page.eval(problems)
        got = [*got[0], *got[1:]]
        shown = await page.eval(
            "[document.querySelector('#x').textContent.trim(), ...['u', 'c'].map((i) => document.querySelector('#' + i + ' .cs-unit').textContent),"
            " ...[...document.querySelectorAll('.cs-table thead th')].map((e) => e.textContent), document.querySelector('.cs-table tbody th').textContent]"
        )
        check("mass % is %, W/C is W/K, C is shown as °C, a column has the name of its array", shown == ["58.3%", "W/K", "°C", "", "a_x [J]", "a_y [kW]", "1 first"], str(shown))
        check("a variable without a unit is in SI", got[:2] == ["3109 kW", "3.5 kg/s"] and len(probs) == 1 and "furlong" in probs[0], f"{got} {probs}")
        check("kg water/kg dry air is kg/kg, kg/s dry air is kg/s", got[2:4] == ["0.0095 kg/kg", "500 g/s"], str(got[2:4]))
        check("an input among the curves is a horizontal line", got[4] == [["T", 10, 20, 30], ["T_amb", 20, 20, 20]] and got[5] == "°C", str(got[4:]))

        # Placement, player, keyboard, layout helper
        await page.set_viewport(600, 400)
        await standalone(
            "stage",
            '<div><cs-stage id="s1" width="1000" height="500" fit="contain">'
            '<div id="p" x="100" y="100" anchor="center" style="width:40px;height:40px"></div>'
            '<div id="r" x="100" y="100" anchor="center" style="width:40px;height:40px" data-cs-rotate="0*th"></div>'
            '</cs-stage></div>'
            '<cs-input name="N" widget="number" label="n"></cs-input>',
            data_doc({"th": var(30), "N": var(1500, "rpm", True)}),
        )
        anchored = await page.eval(
            "['p', 'r'].map(i => Math.round(document.getElementById(i).getBoundingClientRect().left))"
        )
        check("a transform binding keeps the anchor of a placed element", anchored[0] == anchored[1], str(anchored))
        small = await page.eval("+document.getElementById('s1').dataset.scale")
        await page.set_viewport(1400, 900)
        big = await page.eval("+document.getElementById('s1').dataset.scale")
        check("fit=contain stage grows again in an auto-height parent", big > 1.2 > small, f"{small} -> {big}")
        sides = await page.eval(
            "[document.querySelector('cs-input input').getBoundingClientRect().right,"
            " document.querySelector('cs-input .cs-unit').getBoundingClientRect().left]"
        )
        check("the number box of <cs-input> does not cover its unit", sides[0] <= sides[1], str(sides))
        await page.set_viewport(1400, 300)
        await standalone(
            "padded",
            '<div style="padding:10px"><h1>Title</h1><cs-stage width="1000" height="500" fit="contain"></cs-stage></div>',
            data_doc({}),
        )
        height = await page.eval("document.querySelector('cs-stage').getBoundingClientRect().height")
        check("fit=contain stage fits a short window", 100 < height <= 300, str(height))
        await page.set_viewport(1280, 900)

        integral = {"var": "t", "units": {"t": "s"}, "columns": {"t": [0.0, 100.0]}}
        await standalone(
            "players",
            '<cs-player realtime></cs-player><cs-player realtime></cs-player><button id="btn">b</button>'
            '<cs-stage width="100" height="50"><cs-value x="10" y="10" name="t"></cs-value></cs-stage>',
            data_doc({"t": var(0, "s")}, integral=integral),
        )
        space = "document.querySelector('%s').dispatchEvent(new KeyboardEvent('keydown', {key: ' ', bubbles: true, cancelable: true}))"
        not_prevented = await page.eval(space % "#btn")
        playing = await page.eval("window.CoolSolve.player.playing")
        check("Space on a focused button is left to the button", not_prevented and not playing, f"{not_prevented} {playing}")
        await page.eval(space % "body")
        t0 = await page.eval("window.CoolSolve.player.t")
        await asyncio.sleep(0.8)
        t1 = await page.eval("window.CoolSolve.player.t")
        check(
            "two players: one keyboard handler and one clock",
            await page.eval("window.CoolSolve.player.playing") and 0.4 < t1 - t0 < 1.3,
            f"advance={t1 - t0}",
        )
        tips = await page.eval(
            """(() => {
              location.hash = '';
              document.dispatchEvent(new KeyboardEvent('keydown', {key: 'l', bubbles: true}));
              const drag = () => {
                const el = document.querySelector('.cs-placed');
                el.dispatchEvent(new PointerEvent('pointerdown', {bubbles: true}));
                el.dispatchEvent(new PointerEvent('pointerup', {bubbles: true}));
                return document.querySelector('.cs-layout-tip').textContent;
              };
              document.execCommand = () => true;
              const ok = drag();
              document.execCommand = () => false;
              return [ok, drag()];
            })()"""
        )
        check(
            "layout helper says 'copied' only when the copy worked",
            tips[0].endswith("— copied") and tips[1].endswith("— select and copy"),
            str(tips),
        )

        # ---- hosted pages: the test is the host
        (folder / "host.html").write_text(HOST_PAGE, encoding="utf-8")
        await page.goto(f"{base}/host.html")
        doc_of = "frame.contentDocument"
        api_of = "frame.contentWindow.CoolSolve"

        await page.wait_for("typeof open_ === 'function'")

        async def open_hosted(name: str, body: str, doc: dict, delay: int = 0):
            (folder / f"{name}.html").write_text(dashboard_page(body), encoding="utf-8")
            await page.eval(f"open_('{name}.html', {json.dumps(doc)}, {delay})")
            await page.wait_for(f"frame.contentWindow.location.pathname === '/{name}.html' && "
                                f"{doc_of}.documentElement?.classList.contains('cs-hosted')")
            await asyncio.sleep(0.2)

        frame_problems = f"[...{doc_of}.querySelectorAll('.cs-problems li')].map(e => e.textContent)"
        body = (
            '<cs-value name="P" unit="bar" decimals="1"></cs-value><cs-input name="P"></cs-input>'
            '<cs-plot x="t" y="y" cursor></cs-plot><cs-player duration="4"></cs-player>'
        )
        unsolved = data_doc({"P": var(500000, "Pa", True), "y": var(0)}, state="unsolved")
        await open_hosted("first", body, unsolved, delay=900)
        probs = await page.eval(frame_problems)
        check("slow host data, before the first solve: no problem badge", probs == [], str(probs))

        solved = data_doc(
            {"P": var(500000, "Pa", True), "y": var(1)},
            integral={"var": "t", "units": {"t": "s"}, "columns": {"t": [0.0, 100.0], "y": [1.0, 2.0]}},
        )
        await open_hosted("second", body, data_doc({"y": var(0)}, state="unsolved"))
        await page.eval(f"send({json.dumps(solved)})")
        await page.wait_for(f"!!{doc_of}.querySelector('.js-plotly-plot') && !!{doc_of}.querySelector('cs-player button')")
        await asyncio.sleep(0.2)
        got = await page.eval(
            f"""[{doc_of}.querySelector('cs-value').textContent, {doc_of}.querySelector('cs-input input').disabled,
                 {frame_problems}]"""
        )
        check(
            "data of a new shape rebuild the page: units, inputs and problems",
            got == ["5.0bar", False, []],
            str(got),
        )
        await page.eval(f"{doc_of}.querySelector('.js-plotly-plot').dataset.mark = '1'; send({json.dumps(solved)})")
        await asyncio.sleep(0.3)
        await page.eval(f"{api_of}.player.pause(); {doc_of}.querySelector('.cs-play').click()")
        got = await page.eval(
            f"[{api_of}.player.playing, {doc_of}.querySelector('.js-plotly-plot').dataset.mark]"
        )
        check("player appearing after the first solve: Play plays", got[0] is True, str(got))
        check("data updates keep the Plotly chart", got[1] == "1", str(got))

        await open_hosted(
            "inputs",
            '<cs-input name="Q" widget="number" min="0" max="10"></cs-input>'
            '<cs-input name="N" widget="select" options="2,4,6"></cs-input>'
            '<cs-input name="R$" options="R134a,R1234yf"></cs-input>'
            '<cs-button action="solve">Calculate</cs-button>',
            data_doc({"Q": var(5, "", True), "N": var(4, "", True), "R$": var("R245fa", "", True)}),
        )
        got = await page.eval(
            f"""(() => {{
              const box = {doc_of}.querySelector('input[type=number]');
              const [n, fluid] = {doc_of}.querySelectorAll('select');
              box.value = '';
              box.dispatchEvent(new Event('change'));
              const before = [n.value, fluid.value];
              n.value = '6';
              n.dispatchEvent(new frame.contentWindow.Event('change'));
              return [box.value, ...before];
            }})()"""
        )
        await asyncio.sleep(0.1)
        sent = await page.eval("msgs.filter(m => m.type === 'set-input').map(m => m.values)")
        check("an emptied number box writes nothing into the model", got[0] == "5" and all("Q" not in v for v in sent), f"{got} {sent}")
        check("a selector shows the model's value, also outside its options", got[1:] == ["4", "R245fa"], str(got))
        check("a numeric selector sends a number", sent == [{"N": 6}], str(sent))

        await page.eval("toFrame({type: 'status', status: {state: 'failed', canTryHarder: true}})")
        await asyncio.sleep(0.1)
        label = await page.eval(f"{doc_of}.querySelector('cs-button button').textContent")
        check("a labelled solve button turns into Try Harder", label == "Try Harder", label)

        key = (
            "frame.contentDocument.body.dispatchEvent(new frame.contentWindow.KeyboardEvent('keydown',"
            " {{key: '{}', ctrlKey: {}, bubbles: true, cancelable: true}}))"
        )
        await page.eval("msgs.length = 0; toFrame({type: 'status', status: {state: 'solved'}})")
        await asyncio.sleep(0.1)
        for k, ctrl in (("F2", "false"), ("Enter", "true"), ("Escape", "false")):
            await page.eval(key.format(k, ctrl))
        await page.eval("toFrame({type: 'status', status: {state: 'solving'}})")
        await asyncio.sleep(0.1)
        await page.eval(key.format("Escape", "false"))
        await asyncio.sleep(0.1)
        actions = await page.eval("msgs.filter(m => m.type === 'action').map(m => m.action)")
        check("F2, Ctrl+Enter and Escape reach the GUI from a dashboard", actions == ["solve", "solve", "stop"], str(actions))
    finally:
        server.shutdown()


async def run_browser_checks(
    steady_html: Path,
    dyn_html: Path,
    ice_html: Path,
    tank_html: Path,
    orc_html: Path,
    repo_root: Path,
):
    import websockets

    browser = find_browser()
    if not browser:
        print("  SKIP  browser checks (Chromium/Chrome not found)")
        return

    with tempfile.TemporaryDirectory(prefix="coolsolve_dash_chrome_", ignore_cleanup_errors=True) as profile:
        proc = subprocess.Popen(
            [
                browser,
                "--headless=new",
                "--no-sandbox",
                "--disable-gpu",
                f"--remote-debugging-port={DEVTOOLS_PORT}",
                f"--user-data-dir={profile}",
                "--window-size=1280,900",
                "about:blank",
            ],
            stdout=subprocess.DEVNULL,
            stderr=subprocess.DEVNULL,
        )
        try:
            ws_url = None
            for _ in range(80):
                try:
                    with urllib.request.urlopen(f"http://127.0.0.1:{DEVTOOLS_PORT}/json/list", timeout=1) as r:
                        targets = json.loads(r.read().decode())
                        for t in targets:
                            if t.get("type") == "page" and "webSocketDebuggerUrl" in t:
                                ws_url = t["webSocketDebuggerUrl"]
                                break
                    if ws_url:
                        break
                except Exception:
                    await asyncio.sleep(0.1)
            if not ws_url:
                raise RuntimeError("Chromium DevTools endpoint did not start")

            async with websockets.connect(ws_url, max_size=32 * 1024 * 1024) as ws:
                page = Page(ws)
                await page.send("Page.enable")
                await page.send("Runtime.enable")

                # 1. Steady cycle standalone export (with CoolPlot diagram, no Plotly)
                await page.set_viewport(1280, 900)
                await page.goto(steady_html.as_uri())
                await page.wait_for("document.documentElement.classList.contains('cs-standalone')")

                probs = await page.eval("document.querySelectorAll('.cs-problems li').length")
                check("steady standalone: zero binding problems", probs == 0, f"problems={probs}")
                check("steady standalone: no JS exceptions", len(page.console_errors) == 0, str(page.console_errors))

                cop_text = await page.eval("document.querySelector('cs-value[name=\"COP\"] .cs-num')?.textContent")
                cop_val = float(cop_text) if cop_text and cop_text != "—" else 0.0
                check("steady standalone: COP rendered (> 3)", cop_val > 3.0, f"COP={cop_text}")

                diag_states = await page.eval("document.querySelectorAll('cs-plot[ref=\"ph\"] .cs-diagram-state').length")
                check("steady standalone: CoolPlot diagram SVG + 4 state tooltips", diag_states == 4, f"states={diag_states}")

                all_disabled = await page.eval(
                    "[...document.querySelectorAll('cs-input input, cs-button button')].every(e => e.disabled)"
                )
                check("steady standalone: inputs & buttons disabled", bool(all_disabled))

                # Responsive placement check: 1280 px -> 375 px
                def stage_rel_expr():
                    return """(() => {
                      const stage = document.querySelector('cs-stage');
                      const sr = stage.getBoundingClientRect();
                      const cop = document.querySelector('cs-stage cs-value[name="COP"]').getBoundingClientRect();
                      return {
                        rx: (cop.left + cop.width / 2 - sr.left) / sr.width,
                        ry: (cop.top + cop.height / 2 - sr.top) / sr.height,
                        overflow: document.documentElement.scrollWidth > window.innerWidth + 2
                      };
                    })()"""

                pos_wide = await page.eval(stage_rel_expr())
                await page.set_viewport(375, 812)
                pos_narrow = await page.eval(stage_rel_expr())
                dx = abs(pos_wide["rx"] - pos_narrow["rx"])
                dy = abs(pos_wide["ry"] - pos_narrow["ry"])
                check(
                    "steady standalone: <cs-stage> label stays placed from 1280 px to 375 px",
                    dx < 0.02 and dy < 0.02 and not pos_narrow["overflow"],
                    f"dx={dx:.4f}, dy={dy:.4f}, overflow={pos_narrow['overflow']}",
                )

                # 2. Dynamic INTEGRAL standalone export (Plotly inlined + player + cursor)
                await page.set_viewport(1280, 900)
                await page.goto(dyn_html.as_uri())
                await page.wait_for("document.documentElement.classList.contains('cs-standalone')")
                await page.wait_for("!!document.querySelector('.js-plotly-plot')")

                dprobs = await page.eval("document.querySelectorAll('.cs-problems li').length")
                check("dynamic standalone: zero binding problems", dprobs == 0, f"problems={dprobs}")
                has_plotly = await page.eval("typeof window.Plotly === 'object' && !!document.querySelector('.js-plotly-plot')")
                check("dynamic standalone: Plotly chart rendered in Chromium", bool(has_plotly))

                y0 = await page.eval("window.CoolSolve.value('y')")
                await page.eval("window.CoolSolve.player.seek(0.5)")
                await asyncio.sleep(0.1)
                y_mid = await page.eval("window.CoolSolve.value('y')")
                t_text = await page.eval("document.querySelector('.cs-player-time')?.textContent")
                check(
                    "dynamic standalone: player.seek(0.5) interpolates values",
                    abs(y0 - 1.0) < 1e-3 and y_mid < y0 and "0.5" in (t_text or ""),
                    f"y0={y0}, y_mid={y_mid}, label={t_text}",
                )

                # 3. Verify all 3 showcase example dashboards in Chromium (ice_engine, tank_charging, orc_r245fa)
                await page.goto(ice_html.as_uri())
                await page.wait_for("document.documentElement.classList.contains('cs-standalone')")
                await page.wait_for("!!document.querySelector('.js-plotly-plot')")
                await page.eval("window.CoolSolve.player.pause(); window.CoolSolve.player.seek(0);")
                await asyncio.sleep(0.08)
                ice_res = await page.eval("""(() => {
                  const probs = document.querySelectorAll('.cs-problems li').length;
                  const pistonTr = document.getElementById('piston')?.getAttribute('transform') || '';
                  const phase = document.getElementById('phase')?.textContent || '';
                  const wEng = parseFloat(document.querySelector('cs-value[name="W_dot_eng"] .cs-num')?.textContent || '0');
                  return { probs, pistonTr, phase, wEng };
                })()""")
                check(
                    "example ice_engine: 0 problems, piston animates, Combustion at TDC, W_dot_eng rendered",
                    ice_res["probs"] == 0
                    and ice_res["pistonTr"].startswith("translate(")
                    and ice_res["phase"] == "Combustion"
                    and ice_res["wEng"] > 50.0,
                    str(ice_res),
                )

                await page.goto(tank_html.as_uri())
                await page.wait_for("document.documentElement.classList.contains('cs-standalone')")
                await page.wait_for("document.querySelectorAll('.cs-diagram-cursor').length === 2")
                tank_res = await page.eval("""(() => {
                  window.CoolSolve.player.pause();
                  window.CoolSolve.player.seek(0);
                  const c0 = parseFloat(document.querySelectorAll('.cs-diagram-cursor')[0].getAttribute('cx'));
                  const b0 = document.getElementById('phase-badge')?.textContent || '';
                  window.CoolSolve.player.seek(110);
                  const c1 = parseFloat(document.querySelectorAll('.cs-diagram-cursor')[0].getAttribute('cx'));
                  const b1 = document.getElementById('phase-badge')?.textContent || '';
                  return { probs: document.querySelectorAll('.cs-problems li').length, c0, c1, b0, b1 };
                })()""")
                check(
                    "example tank_charging: 0 problems, animated p-h & T-s cursors cross dome (Two-phase -> Superheated)",
                    tank_res["probs"] == 0
                    and tank_res["c1"] > tank_res["c0"] + 50
                    and "Two-phase" in tank_res["b0"]
                    and "Superheated" in tank_res["b1"],
                    str(tank_res),
                )

                await page.goto(orc_html.as_uri())
                await page.wait_for("document.documentElement.classList.contains('cs-standalone')")
                orc_res = await page.eval("""(() => {
                  const probs = document.querySelectorAll('.cs-problems li').length;
                  const eta = parseFloat(document.querySelector('cs-value[name="eta_th"] .cs-num')?.textContent || '0');
                  const diags = document.querySelectorAll('cs-plot svg.cs-diagram').length;
                  const states = document.querySelectorAll('.cs-diagram-state').length;
                  return { probs, eta, diags, states };
                })()""")
                check(
                    "example orc_r245fa: 0 problems, eta_th ~14.8%, both T-s & p-h CoolPlot diagrams with 6 states each",
                    orc_res["probs"] == 0 and 12.0 < orc_res["eta"] < 18.0 and orc_res["diags"] == 2 and orc_res["states"] == 12,
                    str(orc_res),
                )

                # 4. Phase 5: Animation bindings (data-cs-translate, data-cs-scale-y, realtime, events),
                # diagram cursor, parametric player over CoolPlot diagram, and 18k-row decimation
                built_rt = repo_root / "gui" / "dist" / "dashboard" / "coolsolve-dashboard.js"
                if built_rt.is_file():
                    with tempfile.TemporaryDirectory(prefix="coolsolve_p5_") as td5:
                        td5_p = Path(td5)
                        shutil.copy(built_rt, td5_p / "coolsolve-dashboard.js")

                        # 3a. Oscillator with translate + scale-y + realtime + player events + diagram cursor
                        osc_data = {
                            "schema": "coolsolve-dashboard-data/1",
                            "model": {"name": "osc", "title": "Oscillator"},
                            "status": {"state": "solved", "message": "ok"},
                            "variables": {
                                "t": {"value": 2.0, "units": "s", "input": False},
                                "L": {"value": 0.1, "units": "m", "input": False},
                                "H": {"value": 1.0, "units": "m", "input": False},
                                "h_x": {"value": 300000.0, "units": "J/kg", "input": False},
                                "P_x": {"value": 500000.0, "units": "Pa", "input": False},
                            },
                            "integral": {
                                "var": "t",
                                "units": {"t": "s", "L": "m", "h_x": "J/kg", "P_x": "Pa"},
                                "columns": {
                                    "t": [0.0, 1.0, 2.0],
                                    "L": [0.1, 0.5, 0.9],
                                    "h_x": [250000.0, 350000.0, 450000.0],
                                    "P_x": [300000.0, 600000.0, 1200000.0],
                                },
                            },
                            "plots": {
                                "ph": {
                                    "kind": "diagram",
                                    "title": "p-h",
                                    "svg": '<svg viewBox="0 0 400 300" data-x-limits="200 500" data-y-limits="1 20" data-x-log="0" data-y-log="1"><rect class="cp-background" x="50" y="20" width="300" height="240"/></svg>',
                                    "axes": {
                                        "x": {"key": "h", "units": "kJ/kg", "scale": 1e-3, "offset": 0},
                                        "y": {"key": "p", "units": "bar", "scale": 1e-5, "offset": 0},
                                    },
                                    "states": [],
                                }
                            },
                        }
                        (td5_p / "osc.results.js").write_text(
                            f"window.COOLSOLVE_DATA = {json.dumps(osc_data)};\n", encoding="utf-8"
                        )
                        (td5_p / "osc.html").write_text(
                            '<!doctype html><html><head><meta name="coolsolve-dashboard" content="1"></head><body>'
                            '<cs-dashboard results="osc.results.js"></cs-dashboard>'
                            '<svg width="200" height="200" viewBox="0 0 200 200">'
                            '<rect id="ball" x="80" y="80" width="20" height="20" data-cs-translate="0, -L*100" data-cs-rotate="L*90" data-cs-origin="90 90"/>'
                            '<rect id="bar" x="10" y="100" width="20" height="100" data-cs-scale-y="L/H" data-cs-origin="0 200"/>'
                            '</svg>'
                            '<cs-plot ref="ph" cursor="h_x, P_x"></cs-plot>'
                            '<cs-player realtime></cs-player>'
                            '<script src="coolsolve-dashboard.js"></script></body></html>',
                            encoding="utf-8",
                        )
                        await page.goto((td5_p / "osc.html").as_uri())
                        await page.wait_for("document.documentElement.classList.contains('cs-standalone')")
                        res_osc = await page.eval("""(() => {
                          let evCount = 0, domEvCount = 0;
                          window.CoolSolve.player.onChange(() => { evCount++; });
                          document.addEventListener('cs-player-change', () => { domEvCount++; });
                          const c0 = parseFloat(document.querySelector('.cs-diagram-cursor').getAttribute('cx'));
                          window.CoolSolve.player.seek(1.5);
                          const c1 = parseFloat(document.querySelector('.cs-diagram-cursor').getAttribute('cx'));
                          return {
                            probs: document.querySelectorAll('.cs-problems li').length,
                            ballTr: document.getElementById('ball').getAttribute('transform'),
                            barTr: document.getElementById('bar').getAttribute('transform'),
                            c0, c1, evCount, domEvCount,
                          };
                        })()""")
                        check(
                            "Phase 5: translate+rotate composed, scale-y, player events, diagram cursor moves",
                            res_osc["probs"] == 0
                            and "translate(0 -70)" in res_osc["ballTr"]
                            and "rotate(63 90 90)" in res_osc["ballTr"]
                            and "scale(1 0.7)" in res_osc["barTr"]
                            and res_osc["c1"] > res_osc["c0"] + 50
                            and res_osc["evCount"] >= 1
                            and res_osc["domEvCount"] >= 1,
                            str(res_osc),
                        )

                        # 3b. Parametric player moving cycle over a CoolPlot diagram (§8.4)
                        param_data = {
                            "schema": "coolsolve-dashboard-data/1",
                            "model": {"name": "param_cycle", "title": "Parametric cycle"},
                            "status": {"state": "solved", "message": "ok"},
                            "variables": {
                                "T_ev": {"value": 0, "units": "°C", "input": True},
                                "h[1]": {"value": 400000, "units": "J/kg", "input": False},
                                "P[1]": {"value": 300000, "units": "Pa", "input": False},
                                "h[2]": {"value": 440000, "units": "J/kg", "input": False},
                                "P[2]": {"value": 1200000, "units": "Pa", "input": False},
                            },
                            "parametric": {
                                "sweep": ["T_ev"],
                                "runs": [
                                    {"T_ev": 0, "h[1]": 390000, "P[1]": 290000, "h[2]": 435000, "P[2]": 1200000},
                                    {"T_ev": 10, "h[1]": 410000, "P[1]": 410000, "h[2]": 450000, "P[2]": 1200000},
                                ],
                            },
                            "plots": {
                                "ph": {
                                    "kind": "diagram",
                                    "title": "p-h",
                                    "svg": '<svg viewBox="0 0 400 300" data-x-limits="200 500" data-y-limits="1 20" data-x-log="0" data-y-log="1"><rect class="cp-background" x="50" y="20" width="300" height="240"/><g data-item="cycle/Cycle/states"><circle cx="100" cy="100" r="3"/></g></svg>',
                                    "axes": {
                                        "x": {"key": "h", "units": "kJ/kg", "scale": 1e-3, "offset": 0},
                                        "y": {"key": "p", "units": "bar", "scale": 1e-5, "offset": 0},
                                    },
                                    "states": [
                                        {"cycle": "Cycle", "number": 1, "vars": {"h": "h[1]", "p": "P[1]"}},
                                        {"cycle": "Cycle", "number": 2, "vars": {"h": "h[2]", "p": "P[2]"}},
                                    ],
                                }
                            },
                        }
                        (td5_p / "param.results.js").write_text(
                            f"window.COOLSOLVE_DATA = {json.dumps(param_data)};\n", encoding="utf-8"
                        )
                        (td5_p / "param.html").write_text(
                            '<!doctype html><html><head><meta name="coolsolve-dashboard" content="1"></head><body>'
                            '<cs-dashboard results="param.results.js"></cs-dashboard>'
                            '<cs-value name="h[1]" unit="kJ/kg" decimals="1"></cs-value>'
                            '<cs-plot ref="ph"></cs-plot>'
                            '<cs-player source="parametric" duration="4"></cs-player>'
                            '<script src="coolsolve-dashboard.js"></script></body></html>',
                            encoding="utf-8",
                        )
                        await page.goto((td5_p / "param.html").as_uri())
                        await page.wait_for("document.documentElement.classList.contains('cs-standalone')")
                        res_param = await page.eval("""(() => {
                          const hidden = document.querySelector('[data-item^="cycle/"]').style.display === 'none';
                          const p0 = document.querySelector('.cs-diagram-param-path')?.getAttribute('d') || '';
                          const state = document.querySelector('.cs-diagram-state');
                          const x0 = state.getAttribute('cx');
                          window.CoolSolve.player.seek(10);
                          const followed = state.getAttribute('cx') !== x0 &&
                            state.textContent.includes('h[1] = 410000');
                          window.CoolSolve.player.seek(5);
                          const hMid = window.CoolSolve.value('h[1]');
                          const p1 = document.querySelector('.cs-diagram-param-path')?.getAttribute('d') || '';
                          return {
                            probs: document.querySelectorAll('.cs-problems li').length,
                            hidden, hMid, moved: p0 !== p1 && p1.startsWith('M'), followed,
                          };
                        })()""")
                        check(
                            "Phase 5: parametric player hides server cycle, interpolates mid-run, moves overlay path",
                            res_param["probs"] == 0
                            and res_param["hidden"]
                            and abs(res_param["hMid"] - 400000) < 1e-6
                            and res_param["moved"]
                            and res_param["followed"],
                            str(res_param),
                        )

                # 4. Verify built runtime works directly on the hand-written heat_pump.html & engine.html
                proto_dir = repo_root / "tests" / "fixtures" / "dashboards"
                if built_rt.is_file():
                    with tempfile.TemporaryDirectory(prefix="coolsolve_proto_rt_") as td:
                        td_p = Path(td)
                        shutil.copy(built_rt, td_p / "coolsolve-dashboard.js")
                        shutil.copy(proto_dir / "heat_pump.html", td_p / "heat_pump.html")
                        shutil.copy(proto_dir / "heat_pump.results.js", td_p / "heat_pump.results.js")
                        await page.goto((td_p / "heat_pump.html").as_uri())
                        await page.wait_for("document.documentElement.classList.contains('cs-standalone')")
                        hp_probs = await page.eval("document.querySelectorAll('.cs-problems li').length")
                        hp_cop = await page.eval("document.querySelector('cs-value[name=\"COP\"] .cs-num')?.textContent")
                        check(
                            "built TS runtime on heat_pump.html: 0 problems & COP rendered",
                            hp_probs == 0 and hp_cop == "4.47",
                            f"probs={hp_probs}, cop={hp_cop}",
                        )
                    with tempfile.TemporaryDirectory(prefix="coolsolve_proto_eng_") as td2:
                        td2_p = Path(td2)
                        shutil.copy(built_rt, td2_p / "coolsolve-dashboard.js")
                        shutil.copy(proto_dir / "engine.html", td2_p / "engine.html")
                        shutil.copy(proto_dir / "engine.results.js", td2_p / "engine.results.js")
                        await page.goto((td2_p / "engine.html").as_uri())
                        await page.wait_for("document.documentElement.classList.contains('cs-standalone')")
                        await page.eval("window.CoolSolve.player.pause(); window.CoolSolve.player.seek(10);")
                        await asyncio.sleep(0.08)
                        eng_probs = await page.eval("document.querySelectorAll('.cs-problems li').length")
                        eng_phase = await page.eval("document.getElementById('phase')?.textContent")
                        eng_p = await page.eval("window.CoolSolve.value('p')")
                        check(
                            "built TS runtime on engine.html: 0 problems, onFrame & peak pressure",
                            eng_probs == 0 and eng_phase == "Combustion" and eng_p > 5e6,
                            f"probs={eng_probs}, phase={eng_phase}, p={eng_p}",
                        )

                if built_rt.is_file():
                    with tempfile.TemporaryDirectory(prefix="coolsolve_rt_") as td3:
                        await run_runtime_checks(page, built_rt.parent, Path(td3))

                await page.close()
        finally:
            proc.terminate()
            try:
                proc.wait(timeout=5)
            except subprocess.TimeoutExpired:
                proc.kill()


def main() -> int:
    repo_root = Path(__file__).resolve().parent.parent
    binary = find_binary(repo_root)
    print(f"Testing dashboard CLI + standalone runtime with: {binary}")

    ex_dir = repo_root / "examples" / "dashboards"
    model = ex_dir / "simple_cycle.eescode"
    dash = ex_dir / "dashboards" / "main.html"

    with tempfile.TemporaryDirectory(prefix="coolsolve_dash_test_") as tmp:
        tmp_p = Path(tmp)

        # Copy example into temp dir so we never pollute examples/ with .sol
        work_steady = tmp_p / "steady"
        shutil.copytree(ex_dir, work_steady)
        w_model = work_steady / "simple_cycle.eescode"
        w_dash = work_steady / "dashboards" / "main.html"

        # 1. --dashboard-check passes on valid dashboard
        r_ok = subprocess.run(
            [str(binary), "--dashboard-check", str(w_dash), str(w_model)],
            capture_output=True, text=True,
        )
        check("CLI --dashboard-check passes (exit 0) on valid dashboard", r_ok.returncode == 0, r_ok.stdout + r_ok.stderr)

        # 1b. Phase 6: --dashboard-prompt prints LLM contract + model variables + CLI commands
        r_pr = subprocess.run(
            [str(binary), "--dashboard-prompt", str(w_model), "--request", "Show COP and p-h", "--no-code"],
            capture_output=True, text=True,
        )
        check(
            "CLI --dashboard-prompt outputs contract, variables, diagram ref, and respects --no-code",
            r_pr.returncode == 0
            and "Show COP and p-h" in r_pr.stdout
            and "<cs-stage>" in r_pr.stdout
            and "`COP`" in r_pr.stdout
            and 'ref="ph"' in r_pr.stdout
            and "```ees" not in r_pr.stdout,
            r_pr.stderr,
        )

        # 2. --dashboard-check fails (exit 1) with JSON on broken dashboard
        bad_dash = work_steady / "bad.html"
        bad_dash.write_text(
            '<!doctype html><html><body><cs-value name="NO_SUCH_VAR"></cs-value>'
            '<cs-input name="COP"></cs-input></body></html>',
            encoding="utf-8",
        )
        r_bad = subprocess.run(
            [str(binary), "--dashboard-check", str(bad_dash), str(w_model), "--format", "json"],
            capture_output=True, text=True,
        )
        bad_json = json.loads(r_bad.stdout) if r_bad.stdout.strip().startswith("{") else {}
        check(
            "CLI --dashboard-check fails (exit 1) with JSON report on broken dashboard",
            r_bad.returncode == 1 and bad_json.get("ok") is False and bad_json.get("errors", 0) >= 2,
            r_bad.stdout,
        )

        # 3. --dashboard-export (live solve -> writes .sol + standalone HTML)
        steady_out = tmp_p / "steady_standalone.html"
        r_exp = subprocess.run(
            [str(binary), "--dashboard-export", str(w_dash), str(w_model), "-o", str(steady_out)],
            capture_output=True, text=True,
        )
        check(
            "CLI --dashboard-export (live solve) succeeds",
            r_exp.returncode == 0 and steady_out.is_file(),
            r_exp.stdout + r_exp.stderr,
        )
        steady_text = steady_out.read_text(encoding="utf-8") if steady_out.is_file() else ""
        check(
            "steady export contains coolsolve-data, CoolPlot SVG, and omits Plotly (< 400 KB)",
            'id="coolsolve-data"' in steady_text and "<svg" in steady_text and len(steady_text) < 400_000,
            f"size={len(steady_text)}",
        )

        # 4. --dashboard-export --from-sol produces deterministic output
        sol_out1 = tmp_p / "steady_from_sol_1.html"
        sol_out2 = tmp_p / "steady_from_sol_2.html"
        r_sol1 = subprocess.run(
            [str(binary), "--dashboard-export", str(w_dash), str(w_model), "--from-sol", "-o", str(sol_out1)],
            capture_output=True, text=True,
        )
        r_sol2 = subprocess.run(
            [str(binary), "--dashboard-export", str(w_dash), str(w_model), "--from-sol", "-o", str(sol_out2)],
            capture_output=True, text=True,
        )
        check(
            "CLI --dashboard-export --from-sol succeeds and is byte-for-byte deterministic",
            r_sol1.returncode == 0 and r_sol2.returncode == 0 and sol_out1.read_bytes() == sol_out2.read_bytes(),
            r_sol1.stderr + r_sol2.stderr,
        )

        # 4b. A code edited after the solve: the snapshot keeps inputs and results together
        def embedded_data(page: Path) -> dict:
            text = page.read_text(encoding="utf-8")
            return json.loads(text.split('id="coolsolve-data">', 1)[1].split("</script>", 1)[0])

        def cli(*args) -> subprocess.CompletedProcess:
            return subprocess.run([str(binary), *map(str, args)], capture_output=True, text=True, cwd=edit_dir)

        edit_dir = tmp_p / "edit"
        edit_dir.mkdir()
        edit_model = edit_dir / "m.eescode"
        edit_dash = edit_dir / "page.html"
        edit_out = edit_dir / "out.html"
        edit_model.write_text("x = 2\ny = 8 * x\n", encoding="utf-8")
        edit_dash.write_text(
            "<!doctype html><html><head><title>Page &amp; title</title></head><body>"
            '<cs-value name="y"></cs-value><img src="assets/dot.svg"><cs-plot ref="nope"></cs-plot>'
            "</body></html>",
            encoding="utf-8",
        )
        (edit_dir / "assets").mkdir()
        (edit_dir / "assets" / "dot.svg").write_text("<svg/>", encoding="utf-8")

        # A bare dashboard file name: the assets are still found beside it
        r = cli("--dashboard-export", "page.html", "m.eescode", "-o", edit_out)
        live = embedded_data(edit_out) if edit_out.is_file() else {}
        check(
            "live export: model title is the file name, solvedAt is set, assets inlined, unknown ref reported",
            r.returncode == 0
            and live["model"]["title"] == "m"
            and live["status"].get("solvedAt", "").endswith("Z")
            and "data:image/svg+xml;base64," in edit_out.read_text(encoding="utf-8")
            and 'unknown diagram or saved plot ref "nope"' in r.stderr,
            r.stderr,
        )

        edit_model.write_text("x = 10\ny = 8 * x\n", encoding="utf-8")
        r = cli("--dashboard-export", edit_dash, edit_model, "--from-sol", "-o", edit_out)
        stale = embedded_data(edit_out) if r.returncode == 0 else {}
        check(
            "--from-sol after an edit shows the solved input, warns and dates the .sol",
            r.returncode == 0
            and stale["variables"]["x"]["value"] == 2
            and stale["variables"]["y"]["value"] == 16
            and stale["status"].get("solvedAt", "").endswith("Z")
            and "differs from the solution for x" in r.stderr
            and "for x:" in stale["status"].get("warning", ""),
            r.stderr,
        )

        # 4c. Mistakes are reported before the solve, without abort
        (edit_dir / "m.sol").unlink()
        r = cli("--dashboard-export", "missing.html", edit_model)
        check(
            "missing dashboard file is reported before the solve",
            r.returncode == 1 and "cannot read dashboard file" in r.stderr and not (edit_dir / "m.sol").exists(),
            r.stderr,
        )
        for option, needs in (
            (["--from-sol"], "--dashboard-export"),
            (["--dashboard-max-rows", "5"], "--dashboard-export"),
            (["--request", "hi"], "--dashboard-prompt"),
            (["--no-code"], "--dashboard-prompt"),
        ):
            r = cli(*option, edit_model)
            check(f"{option[0]} alone is refused", r.returncode == 1 and needs in r.stderr, r.stderr)

        bad_model = edit_dir / "bad.eescode"
        bad_model.write_text("A$ = B$\nB$ = A$\n", encoding="utf-8")
        for args in (["--dashboard-check", edit_dash], ["--dashboard-prompt"]):
            r = cli(*args, bad_model)
            check(
                f"{args[0]} reports a model the IR refuses (exit 1, no abort)",
                r.returncode == 1 and "Line " in r.stderr,
                f"exit={r.returncode} {r.stderr}",
            )

        latin1 = edit_dir / "latin1.html"
        latin1.write_bytes(b'<cs-value name="temp\xe9rature"></cs-value>')
        r = cli("--dashboard-check", latin1, edit_model, "--format", "json")
        check(
            "--dashboard-check --format json takes a Latin-1 page",
            r.returncode == 1 and '"ok": false' in r.stdout,
            f"exit={r.returncode} {r.stderr}",
        )

        # 5. Dynamic INTEGRAL model with Plotly chart + player
        dyn_dir = tmp_p / "dyn"
        dyn_dir.mkdir()
        dyn_model = dyn_dir / "decay.eescode"
        dyn_model.write_text(
            "k = 1.5\n"
            "y = 1 + INTEGRAL(dydt, t, 0, 2)\n"
            "dydt = -k * y\n"
            "$IntegralTable t:0.1 y dydt\n",
            encoding="utf-8",
        )
        dyn_dash = dyn_dir / "anim.html"
        dyn_dash.write_text(
            '<!doctype html><html><head><meta name="coolsolve-dashboard" content="1"><title>Decay</title></head>'
            '<body><cs-status></cs-status><cs-value name="y" decimals="3"></cs-value>'
            '<cs-plot x="t" y="y" cursor title="y(t)"></cs-plot>'
            '<cs-player duration="4"></cs-player>'
            '<script src="coolsolve-dashboard.js"></script></body></html>',
            encoding="utf-8",
        )
        dyn_out = tmp_p / "dyn_standalone.html"
        r_dyn = subprocess.run(
            [str(binary), "--dashboard-export", str(dyn_dash), str(dyn_model), "-o", str(dyn_out)],
            capture_output=True, text=True,
        )
        check(
            "CLI --dashboard-export on INTEGRAL model succeeds and inlines Plotly",
            r_dyn.returncode == 0 and dyn_out.is_file() and dyn_out.stat().st_size > 1_000_000,
            r_dyn.stdout + r_dyn.stderr,
        )

        # 5b. Phase 5: 18,000-row integral table (CSL-0009 scale) decimated to 5,000 rows via --from-sol
        big_dir = tmp_p / "big_tank"
        big_dir.mkdir()
        (big_dir / "tank.eescode").write_text("T = 20 + INTEGRAL(dTdt, t, 0, 18000)\ndTdt = 0.001\n$IntegralTable t:1 T\n", encoding="utf-8")
        rows = ["t,T"] + [f"{i},{20.0 + 0.001 * i:.4f}" for i in range(18000)]
        (big_dir / "tank.sol").write_text("T = 38.0 \"°C\"\n\n# IntegralTable\n" + "\n".join(rows) + "\n", encoding="utf-8")
        (big_dir / "dash.html").write_text(
            '<!doctype html><html><head><meta name="coolsolve-dashboard" content="1"></head><body>'
            '<cs-value name="T"></cs-value><cs-player></cs-player><script src="coolsolve-dashboard.js"></script></body></html>',
            encoding="utf-8",
        )
        big_out = tmp_p / "tank_standalone.html"
        r_big = subprocess.run(
            [str(binary), "--dashboard-export", str(big_dir / "dash.html"), str(big_dir / "tank.eescode"),
             "--from-sol", "--dashboard-max-rows", "5000", "-o", str(big_out)],
            capture_output=True, text=True,
        )
        big_ok = False
        if r_big.returncode == 0 and big_out.is_file():
            txt = big_out.read_text(encoding="utf-8")
            marker = '<script type="application/json" id="coolsolve-data">\n'
            idx = txt.find(marker)
            if idx >= 0:
                end = txt.find("\n</script>", idx)
                dj = json.loads(txt[idx + len(marker):end])
                tcol = dj["integral"]["columns"]["t"]
                big_ok = len(tcol) == 5000 and tcol[0] == 0.0 and tcol[-1] == 17999.0
        check("Phase 5: 18,000-row integral table decimates cleanly to 5,000 rows keeping endpoints", big_ok, r_big.stderr)

        # 5c. Export the three showcase example dashboards (ice_engine, tank_charging, orc_r245fa)
        def export_example(subdir: str, model_file: str, dash_file: str, label: str) -> Path:
            src_dir = ex_dir / subdir
            dst_dir = tmp_p / subdir
            shutil.copytree(src_dir, dst_dir)
            m = dst_dir / model_file
            d = dst_dir / "dashboards" / dash_file
            r_chk = subprocess.run([str(binary), "--dashboard-check", str(d), str(m)], capture_output=True, text=True)
            check(f"example {label}: --dashboard-check passes (0 issues)", r_chk.returncode == 0 and "OK" in r_chk.stdout, r_chk.stdout + r_chk.stderr)
            out_file = tmp_p / f"{subdir}_standalone.html"
            r_ex = subprocess.run([str(binary), "--no-sol", "--dashboard-export", str(d), str(m), "-o", str(out_file)], capture_output=True, text=True)
            check(f"example {label}: --dashboard-export succeeds", r_ex.returncode == 0 and out_file.is_file(), r_ex.stdout + r_ex.stderr)
            return out_file

        ice_out = export_example("ice_engine", "ice_engine.eescode", "engine_piston.html", "ice_engine")
        tank_out = export_example("tank_charging", "tank_charging.eescode", "animated_diagrams.html", "tank_charging")
        orc_out = export_example("orc_r245fa", "orc_r245fa.eescode", "orc_schematic.html", "orc_r245fa")

        check_llm_answers(repo_root)

        # 6. Headless Chromium verification
        try:
            import websockets  # noqa: F401
            asyncio.run(run_browser_checks(steady_out, dyn_out, ice_out, tank_out, orc_out, repo_root))
        except ImportError:
            print("  SKIP  browser checks (websockets not installed)")

    print(f"\nDashboard standalone tests: {passed} passed, {failed} failed")
    return 0 if failed == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
