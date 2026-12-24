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
  5. Prototype dashboards (`docs/plans/dashboards/heat_pump.html` and
     `engine.html`) run cleanly with the compiled `coolsolve-dashboard.js`
     runtime and zero binding problems.

Usage:
    python3 tests/test_dashboard_standalone.py [path/to/coolsolve]
"""

import asyncio
import json
import os
import shutil
import subprocess
import sys
import tempfile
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
                          window.CoolSolve.player.seek(5);
                          const hMid = window.CoolSolve.value('h[1]');
                          const p1 = document.querySelector('.cs-diagram-param-path')?.getAttribute('d') || '';
                          return {
                            probs: document.querySelectorAll('.cs-problems li').length,
                            hidden, hMid, moved: p0 !== p1 && p1.startsWith('M'),
                          };
                        })()""")
                        check(
                            "Phase 5: parametric player hides server cycle, interpolates mid-run, moves overlay path",
                            res_param["probs"] == 0
                            and res_param["hidden"]
                            and abs(res_param["hMid"] - 400000) < 1e-6
                            and res_param["moved"],
                            str(res_param),
                        )

                # 4. Verify built runtime works directly on Phase 0 prototypes heat_pump.html & engine.html
                proto_dir = repo_root / "docs" / "plans" / "dashboards"
                if built_rt.is_file() and (proto_dir / "heat_pump.html").is_file():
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
                            "built TS runtime on prototype heat_pump.html: 0 problems & COP rendered",
                            hp_probs == 0 and hp_cop == "4.47",
                            f"probs={hp_probs}, cop={hp_cop}",
                        )
                    if (proto_dir / "engine.html").is_file():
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
                                "built TS runtime on prototype engine.html: 0 problems, onFrame & peak pressure",
                                eng_probs == 0 and eng_phase == "Combustion" and eng_p > 5e6,
                                f"probs={eng_probs}, phase={eng_phase}, p={eng_p}",
                            )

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
            and "differs from the solution for x" in r.stderr,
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
