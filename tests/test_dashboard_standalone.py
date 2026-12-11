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

DEVTOOLS_PORT = 18631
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
        await asyncio.sleep(0.1)

    async def close(self):
        self.reader.cancel()


async def run_browser_checks(
    steady_html: Path,
    dyn_html: Path,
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

                # 3. Verify built runtime works directly on Phase 0 prototype heat_pump.html
                built_rt = repo_root / "gui" / "dist" / "dashboard" / "coolsolve-dashboard.js"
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

        # 6. Headless Chromium verification
        try:
            import websockets  # noqa: F401
            asyncio.run(run_browser_checks(steady_out, dyn_out, repo_root))
        except ImportError:
            print("  SKIP  browser checks (websockets not installed)")

    print(f"\nDashboard standalone tests: {passed} passed, {failed} failed")
    return 0 if failed == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
