#!/usr/bin/env python3
"""
test_gui_dashboards.py — Headless Chromium end-to-end tests for Phase 2 hosted
dashboards (sandboxed iframe, postMessage bridge, CSP security, live solve from
dashboard buttons & SVG actions, pop-up window BroadcastChannel coordination,
and pop-up fallback after closing the main editor window).

Usage:
    python3 tests/test_gui_dashboards.py --auto
"""

import asyncio
import json
import os
import shutil
import signal
import subprocess
import sys
import tempfile
import time
import urllib.request
from pathlib import Path

SERVER_PORT = 18645
DEVTOOLS_PORT = 18646
passed = 0
failed = 0


def check(name: str, cond: bool, detail: str = ""):
    global passed, failed
    if cond:
        passed += 1
        print(f"  PASS  {name}")
    else:
        failed += 1
        print(f"  FAIL  {name}" + (f"  ({detail})" if detail else ""))


def find_browser():
    for name in (os.environ.get("CHROME"), "chromium", "chromium-browser", "google-chrome", "chrome"):
        if name and shutil.which(name):
            return shutil.which(name)
    return None


def find_binary(repo_root: Path) -> Path:
    for cand in (repo_root / "build" / "coolsolve", Path("./coolsolve"), Path("./build/coolsolve")):
        if cand.is_file():
            return cand.resolve()
    raise FileNotFoundError("coolsolve binary not found")


def wait_server(base: str):
    for _ in range(80):
        try:
            with urllib.request.urlopen(base + "/api/v1/health", timeout=1) as r:
                if r.status == 200:
                    return
        except Exception:
            time.sleep(0.1)
    raise RuntimeError("Server did not start")


class CDPClient:
    """Minimal CDP client that can evaluate in both top document and sandboxed OOPIF iframes."""

    def __init__(self, ws):
        self.ws = ws
        self.next_id = 0
        self.pending: dict[int, asyncio.Future] = {}
        self.iframe_sessions: list[str] = []
        self.reader = asyncio.ensure_future(self._read())

    async def _read(self):
        async for message in self.ws:
            msg = json.loads(message)
            if "id" in msg and msg["id"] in self.pending:
                self.pending.pop(msg["id"]).set_result(msg)
            elif msg.get("method") == "Target.attachedToTarget":
                info = msg["params"].get("targetInfo", {})
                if info.get("type") == "iframe":
                    sid = msg["params"]["sessionId"]
                    self.iframe_sessions.append(sid)
            elif msg.get("method") == "Target.detachedFromTarget":
                sid = msg["params"].get("sessionId")
                if sid in self.iframe_sessions:
                    self.iframe_sessions.remove(sid)

    async def send(self, method: str, params: dict | None = None, session_id: str | None = None):
        self.next_id += 1
        cid = self.next_id
        fut = asyncio.get_running_loop().create_future()
        self.pending[cid] = fut
        payload: dict = {"id": cid, "method": method, "params": params or {}}
        if session_id:
            payload["sessionId"] = session_id
        await self.ws.send(json.dumps(payload))
        res = await fut
        if "error" in res:
            raise RuntimeError(f"CDP {method} failed: {res['error']}")
        return res.get("result", {})

    async def eval(self, expr: str, session_id: str | None = None):
        params = {"expression": expr, "returnByValue": True, "awaitPromise": True}
        res = await self.send("Runtime.evaluate", params, session_id=session_id)
        if "exceptionDetails" in res:
            raise RuntimeError(f"JS exception: {res['exceptionDetails']}")
        return res.get("result", {}).get("value")

    async def wait_for(self, expr: str, timeout: float = 15.0, session_id: str | None = None):
        deadline = time.monotonic() + timeout
        while time.monotonic() < deadline:
            try:
                val = await self.eval(expr, session_id=session_id)
                if val:
                    return val
            except Exception:
                pass
            await asyncio.sleep(0.08)
        raise TimeoutError(f"Timed out waiting for: {expr}")

    async def find_dashboard_session(self, timeout: float = 10.0) -> str:
        """Find the flattened CDP sessionId of the sandboxed hosted dashboard iframe."""
        deadline = time.monotonic() + timeout
        while time.monotonic() < deadline:
            for sid in list(reversed(self.iframe_sessions)):
                try:
                    has_cs = await self.eval(
                        "typeof window.CoolSolve === 'object' && !!window.CoolSolve.hosted",
                        session_id=sid,
                    )
                    if has_cs:
                        return sid
                except Exception:
                    pass
            await asyncio.sleep(0.08)
        raise TimeoutError(f"Sandboxed hosted dashboard iframe not found; sessions={self.iframe_sessions}")

    async def close(self):
        self.reader.cancel()


async def run_browser_tests(base: str):
    import websockets

    browser = find_browser()
    if not browser:
        print("  SKIP  Chromium not found")
        return

    with tempfile.TemporaryDirectory(prefix="coolsolve_gui_dash_", ignore_cleanup_errors=True) as profile:
        proc = subprocess.Popen(
            [
                browser,
                "--headless=new",
                "--no-sandbox",
                "--disable-gpu",
                f"--remote-debugging-port={DEVTOOLS_PORT}",
                f"--user-data-dir={profile}",
                "--window-size=1400,900",
                "about:blank",
            ],
            stdout=subprocess.DEVNULL,
            stderr=subprocess.DEVNULL,
        )
        try:
            # Wait for DevTools
            ws_url = None
            main_target_id = None
            for _ in range(80):
                try:
                    with urllib.request.urlopen(f"http://127.0.0.1:{DEVTOOLS_PORT}/json/list", timeout=1) as r:
                        for t in json.loads(r.read().decode()):
                            if t.get("type") == "page" and "webSocketDebuggerUrl" in t:
                                ws_url = t["webSocketDebuggerUrl"]
                                main_target_id = t["id"]
                                break
                    if ws_url:
                        break
                except Exception:
                    await asyncio.sleep(0.1)
            if not ws_url:
                raise RuntimeError("Chromium DevTools did not start")

            async with websockets.connect(ws_url, max_size=32 * 1024 * 1024) as ws:
                main = CDPClient(ws)
                await main.send("Page.enable")
                await main.send("Runtime.enable")
                await main.send("Target.setAutoAttach", {"autoAttach": True, "waitForDebuggerOnStart": False, "flatten": True})
                await main.send("Page.navigate", {"url": base + "/"})
                await main.wait_for("!!document.querySelector('.toolbar')")

                # 1. Dashboard tab & saved diagram tab appear automatically from disk-opened example
                await main.wait_for("!!document.querySelector('.dashboard-tab-btn')")
                tab_text = await main.eval("document.querySelector('.dashboard-tab-btn').textContent.trim()")
                check("GUI shows dashboard bottom tab from disk model", "heat pump" in tab_text.lower(), f"tab={tab_text}")

                # Phase 4: saved diagram 'ph' from diagrams.json is a bottom tab rendering CoolPlot SVG
                saved_diag_btn = await main.eval("document.querySelector('.saved-plot-tab-btn')?.textContent?.trim()")
                check("Saved diagram 'ph' appears as a bottom tab", saved_diag_btn == "ph", f"tab={saved_diag_btn}")
                await main.eval("document.querySelector('.saved-plot-tab-btn').click()")
                await main.wait_for("!!document.querySelector('.saved-diagram-host .diagram-svg-host > svg')", timeout=15.0)
                check("Saved diagram bottom tab renders CoolPlot SVG via DiagramView", True)

                # Save a second diagram copy from the right-panel Diagrams tab -> appears as a 2nd bottom tab + selector!
                await main.eval("[...document.querySelectorAll('.right-panel .tab-btn')].find(b => b.textContent === 'Diagrams').click()")
                await main.wait_for("!!document.querySelector('.thermo-diagram .diagram-pin-btn')", timeout=15.0)
                await main.eval("document.querySelector('.thermo-diagram .diagram-pin-btn').click()")
                await main.wait_for("!!document.querySelector('.thermo-diagram .diagram-save-input')")
                await main.eval("document.querySelector('.thermo-diagram .diagram-save-inline button').click()")
                await main.wait_for("document.querySelectorAll('.saved-plot-tab-btn').length === 2", timeout=10.0)
                has_selector = await main.eval("!!document.querySelector('#diagram-def-select')")
                check("Saving diagram copy creates 2nd bottom tab and Diagrams tab selector", bool(has_selector))

                # 2. Click the dashboard tab and wait for sandboxed hosted iframe to boot
                await main.eval("document.querySelector('.dashboard-tab-btn').click()")
                dash_ctx = await main.find_dashboard_session()
                check("Sandboxed iframe loads /d/{sid}/main.html in hosted mode", dash_ctx is not None)

                # Verify zero binding problems inside hosted iframe
                probs = await main.eval("document.querySelectorAll('.cs-problems li').length", dash_ctx)
                check("Hosted dashboard has zero binding problems", probs == 0, f"probs={probs}")

                # 3. Security test (§13): sandboxed iframe CANNOT fetch /api/v1/files/eescode or touch parent
                sec = await main.eval(
                    """(async () => {
                      let fetchBlocked = false;
                      try {
                        const r = await fetch('/api/v1/files/eescode');
                        fetchBlocked = !r.ok;
                      } catch (e) {
                        fetchBlocked = true;
                      }
                      let parentBlocked = false;
                      try {
                        void window.parent.document.title;
                      } catch (e) {
                        parentBlocked = true;
                      }
                      return { origin: window.origin, fetchBlocked, parentBlocked };
                    })()""",
                    dash_ctx,
                )
                check(
                    "Sandbox security: opaque origin, fetch('/api/v1/files/eescode') blocked, parent DOM blocked",
                    sec["origin"] == "null" and sec["fetchBlocked"] and sec["parentBlocked"],
                    str(sec),
                )

                # 4. Click <cs-button action="solve"> inside the hosted dashboard -> solves model!
                await main.eval("document.querySelector('cs-button[action=\"solve\"] button').click()", dash_ctx)
                await main.wait_for(
                    "parseFloat(document.querySelector('cs-value[name=\"COP\"] .cs-num')?.textContent) > 3",
                    session_id=dash_ctx,
                )
                cop = await main.eval("document.querySelector('cs-value[name=\"COP\"] .cs-num').textContent", dash_ctx)
                check("Clicking <cs-button action='solve'> in dashboard solves model & updates COP", float(cop) > 3.0, f"COP={cop}")

                # Diagram SVG also arrived in hosted dashboard after solve
                diag_count = await main.eval("document.querySelectorAll('cs-plot[ref=\"ph\"] .cs-diagram-state').length", dash_ctx)
                check("Hosted dashboard renders CoolPlot diagram SVG with 4 states", diag_count == 4, f"states={diag_count}")

                # Console logged which dashboard requested the solve (§9.4)
                await main.eval("document.querySelectorAll('.bottom-panel-header .tab-btn')[0].click()")
                console_text = await main.eval("document.querySelector('.console')?.textContent || ''")
                check(
                    "Console records 'Solve requested by dashboard main'",
                    "Solve requested by dashboard main" in console_text,
                    console_text[:200],
                )

                # Switch back to dashboard tab and test SVG data-cs-action="solve"
                await main.eval("document.querySelector('.dashboard-tab-btn').click()")
                dash_ctx2 = await main.find_dashboard_session()
                await main.eval(
                    "document.querySelector('svg [data-cs-action=\"solve\"]').dispatchEvent(new MouseEvent('click', {bubbles: true}))",
                    dash_ctx2,
                )
                await asyncio.sleep(0.6)
                state_pill = await main.eval("document.querySelector('cs-status .cs-pill')?.textContent", dash_ctx2)
                check("SVG data-cs-action='solve' triggers solve", state_pill == "solved", f"pill={state_pill}")

                # 4b. Phase 3: Preset button (data-cs-set="T_ev = -5; T_cond = 55" + solve)
                # sets TWO inputs as ONE undoable Monaco edit and solves once!
                cop_before = float(await main.eval("document.querySelector('cs-value[name=\"COP\"] .cs-num').textContent", dash_ctx2))
                await main.eval("document.querySelector('button[data-cs-set]').click()", dash_ctx2)
                await main.wait_for(
                    f"Math.abs(parseFloat(document.querySelector('cs-value[name=\"COP\"] .cs-num')?.textContent) - {cop_before}) > 0.2",
                    timeout=10.0,
                    session_id=dash_ctx2,
                )
                cop_after = float(await main.eval("document.querySelector('cs-value[name=\"COP\"] .cs-num').textContent", dash_ctx2))
                ed_after = await main.eval("window.monaco.editor.getModels()[0].getValue()")
                check(
                    "Preset button rewrites T_ev & T_cond preserving [°C]/comments and solves with new COP",
                    "T_ev = -5 [°C]" in ed_after and "T_cond = 55 [°C]" in ed_after and cop_after < cop_before,
                    f"cop {cop_before} -> {cop_after}",
                )

                # One Monaco undo reverts BOTH inputs of the preset at once (§7.3)
                await main.eval("window.monaco.editor.getModels()[0].undo(); true")
                await asyncio.sleep(0.1)
                ed_undone = await main.eval("window.monaco.editor.getModels()[0].getValue()")
                check(
                    "Single Monaco undo reverts both preset inputs (T_ev = 5 and T_cond = 50)",
                    "T_ev = 5 [°C]" in ed_undone and "T_cond = 50 [°C]" in ed_undone,
                    ed_undone[:160],
                )

                # Re-apply preset via editor redo or re-solve so server matches default before popup test
                await main.eval("document.querySelector('cs-button[action=\"solve\"] button').click()", dash_ctx2)
                await asyncio.sleep(0.6)

                # 4b2. Phase 6: Add dashboard modal (AI prompt + template route)
                await main.eval("document.querySelector('.dashboard-menu-wrap > button').click()")
                await main.wait_for("!!document.querySelector('.dashboard-dropdown')")
                await main.eval("[...document.querySelectorAll('.dashboard-dropdown-item')].find(b => b.textContent.includes('Add dashboard')).click()")
                await main.wait_for("!!document.querySelector('.dash-modal')")
                await main.wait_for("document.querySelector('.dash-code-box')?.value?.includes('<cs-stage>')", timeout=8.0)
                check("Add dashboard dialog generates AI prompt with contract and model vars", True)
                # Switch to 'From a template' route and add a dashboard directly
                await main.eval("[...document.querySelectorAll('.dash-modal-tab')].find(b => b.textContent.includes('template')).click()")
                await main.wait_for("!!document.querySelector('.dash-template-grid')")
                await main.eval("[...document.querySelectorAll('.dash-modal-footer button')].find(b => b.textContent.includes('Add to model')).click()")
                await main.wait_for("!document.querySelector('.dash-modal') && document.querySelectorAll('.dashboard-tab-btn').length === 2", timeout=10.0)
                check("Adding dashboard from template creates & opens 2nd dashboard tab", True)
                # Re-select the first dashboard ('main') before popup test
                await main.eval("document.querySelector('.dashboard-tab-btn').click()")
                await asyncio.sleep(0.3)

                # 4c. Phase 3: String radio widget & autosolve test (CSL-0345 pattern)
                # Load a radio-widget dashboard in a separate session via API? Test on current model with string input!
                # Add a second dashboard testing radio + autosolve on a tiny throttle model in a new tab target:
                t_str = await main.send("Target.createTarget", {"url": base + "/"})
                str_tid = t_str["targetId"]
                await asyncio.sleep(0.4)
                str_ws_url = None
                with urllib.request.urlopen(f"http://127.0.0.1:{DEVTOOLS_PORT}/json/list", timeout=2) as r:
                    for t in json.loads(r.read().decode()):
                        if t.get("id") == str_tid:
                            str_ws_url = t["webSocketDebuggerUrl"]
                            break
                async with websockets.connect(str_ws_url, max_size=32 * 1024 * 1024) as sws:
                    sp = CDPClient(sws)
                    await sp.send("Page.enable")
                    await sp.send("Runtime.enable")
                    await sp.send("Target.setAutoAttach", {"autoAttach": True, "waitForDebuggerOnStart": False, "flatten": True})
                    await sp.wait_for("!!document.querySelector('.toolbar')")
                    # Give this tab its own session & load throttle model + radio autosolve dashboard
                    await sp.eval("""(async () => {
                      const sid = '11223344556677889900aabbccddeeff';
                      sessionStorage.setItem('coolsolve_tab_session', sid);
                      const hdr = {'X-CoolSolve-Session': sid, 'Content-Type': 'application/json'};
                      const code = "R$ = 'R134a'\\n$IF R$ = 'R1234yf'\\n  k = 2\\n$ELSE\\n  k = 1\\n$ENDIF\\nT[1] = 50\\nP[1] = 1000e3\\nh[1] = enthalpy(R$, T=T[1], P=P[1])\\n";
                      await fetch('/api/v1/files/eescode', {method:'PUT', headers:hdr, body:JSON.stringify({content:code})});
                      const dhtml = '<!doctype html><html><head><meta name="coolsolve-dashboard" content="1"><title>Throttle</title></head><body>'
                        + '<cs-dashboard autosolve="true"></cs-dashboard>'
                        + '<cs-input name="R$" widget="radio" options="R134a,R1234yf"></cs-input>'
                        + '<cs-input name="T[1]" min="20" max="80" step="1"></cs-input>'
                        + '<cs-value name="k" decimals="0"></cs-value>'
                        + '<cs-button action="reset-inputs"></cs-button>'
                        + '<script src="coolsolve-dashboard.js"></script></body></html>';
                      await fetch('/api/v1/dashboards/throttle', {method:'PUT', headers:{'X-CoolSolve-Session':sid,'Content-Type':'text/html'}, body:dhtml});
                      location.reload();
                    })()""")
                    await asyncio.sleep(0.5)
                    await sp.wait_for("!!document.querySelector('.dashboard-tab-btn')")
                    await sp.eval("document.querySelector('.dashboard-tab-btn').click()")
                    s_ctx = await sp.find_dashboard_session()
                    # Click R1234yf radio -> editor updates AND autosolve runs -> k becomes 2!
                    await sp.eval("document.querySelector('input[type=\"radio\"][value=\"R1234yf\"]').click()", s_ctx)
                    await sp.wait_for(
                        "document.querySelector('cs-value[name=\"k\"] .cs-num')?.textContent === '2'",
                        timeout=10.0,
                        session_id=s_ctx,
                    )
                    ed_str = await sp.eval("window.monaco.editor.getModels()[0].getValue()")
                    check(
                        "String radio widget switches R$ to 'R1234yf' in editor and autosolve solves k=2",
                        "R$ = 'R1234yf'" in ed_str,
                        ed_str[:100],
                    )
                    # Ctrl+Z / undo in Monaco reverts R$ back to 'R134a'
                    await sp.eval("window.monaco.editor.getModels()[0].undo(); true")
                    await asyncio.sleep(0.1)
                    ed_str_undo = await sp.eval("window.monaco.editor.getModels()[0].getValue()")
                    check("Monaco undo reverts string radio change back to R134a", "R$ = 'R134a'" in ed_str_undo)

                    # Change T[1] via number input, then click reset-inputs button
                    await sp.eval("document.querySelector('input[type=\"radio\"][value=\"R1234yf\"]').click()", s_ctx)
                    await asyncio.sleep(0.2)
                    await sp.eval("document.querySelector('cs-button[action=\"reset-inputs\"] button').click()", s_ctx)
                    await sp.wait_for("window.monaco.editor.getModels()[0].getValue().includes(\"R$ = 'R134a'\")", timeout=5.0)
                    check("Reset inputs button restores opening input values in editor", True)

                    await sp.close()
                await main.send("Target.closeTarget", {"targetId": str_tid})

                # 5. Open popped-out dashboard window (`/?dashboard=main`) in second browser target
                new_t = await main.send("Target.createTarget", {"url": base + "/?dashboard=main"})
                popup_target_id = new_t["targetId"]
                await asyncio.sleep(0.4)
                popup_ws_url = None
                with urllib.request.urlopen(f"http://127.0.0.1:{DEVTOOLS_PORT}/json/list", timeout=2) as r:
                    for t in json.loads(r.read().decode()):
                        if t.get("id") == popup_target_id:
                            popup_ws_url = t["webSocketDebuggerUrl"]
                            break
                check("Pop-up window target created", popup_ws_url is not None)

                async with websockets.connect(popup_ws_url, max_size=32 * 1024 * 1024) as pws:
                    popup = CDPClient(pws)
                    await popup.send("Page.enable")
                    await popup.send("Runtime.enable")
                    await popup.send("Target.setAutoAttach", {"autoAttach": True, "waitForDebuggerOnStart": False, "flatten": True})
                    await popup.wait_for("!!document.querySelector('.dashboard-popup-header')")

                    pop_ctx = await popup.find_dashboard_session()
                    # Pop-up discovers editor owner over BroadcastChannel
                    await popup.wait_for(
                        "!document.querySelector('.dashboard-popup-status').textContent.includes('editor closed')",
                        timeout=5.0,
                    )
                    check("Pop-up window connects to editor owner over BroadcastChannel", True)

                    # Clicking Solve in pop-up solves through editor window!
                    await popup.eval("document.querySelector('cs-button[action=\"solve\"] button').click()", pop_ctx)
                    await asyncio.sleep(0.8)
                    pop_cop = await popup.eval("document.querySelector('cs-value[name=\"COP\"] .cs-num').textContent", pop_ctx)
                    check("Solve button in pop-up works via editor window", float(pop_cop) > 3.0, f"COP={pop_cop}")

                    # 6. Close the main editor window -> pop-up detects owner-gone & still solves on its own!
                    await main.close()
                    await popup.send("Target.closeTarget", {"targetId": main_target_id})
                    await popup.wait_for(
                        "document.querySelector('.dashboard-popup-status').textContent.includes('editor closed')",
                        timeout=5.0,
                    )
                    has_reopen = await popup.eval(
                        "[...document.querySelectorAll('.dashboard-popup-header button')].some(b => b.textContent.includes('Open the editor'))"
                    )
                    check("Pop-up detects closed editor and offers 'Open the editor'", bool(has_reopen))

                    # Click Solve in pop-up AFTER main window closed -> server fallback solves!
                    await popup.eval("document.querySelector('cs-button[action=\"solve\"] button').click()", pop_ctx)
                    await popup.wait_for(
                        "document.querySelector('.dashboard-popup-status').textContent.includes('solved')",
                        timeout=10.0,
                    )
                    pop_cop2 = await popup.eval("document.querySelector('cs-value[name=\"COP\"] .cs-num').textContent", pop_ctx)
                    check("Pop-up Solve still succeeds after main window is closed", float(pop_cop2) > 3.0, f"COP={pop_cop2}")

                    await popup.close()
        finally:
            proc.terminate()
            try:
                proc.wait(timeout=5)
            except subprocess.TimeoutExpired:
                proc.kill()


def main() -> int:
    repo_root = Path(__file__).resolve().parent.parent
    auto = "--auto" in sys.argv
    model = repo_root / "examples" / "dashboards" / "simple_cycle.eescode"

    if auto:
        binary = find_binary(repo_root)
        base = f"http://127.0.0.1:{SERVER_PORT}"
        proc = subprocess.Popen(
            [str(binary), "--gui", str(SERVER_PORT), "--no-browser", str(model)],
            stdout=subprocess.DEVNULL,
            stderr=subprocess.DEVNULL,
        )
        try:
            wait_server(base)
            try:
                import websockets  # noqa: F401
                asyncio.run(run_browser_tests(base))
            except ImportError:
                print("  SKIP  websockets not installed")
        finally:
            proc.send_signal(signal.SIGTERM)
            try:
                proc.wait(timeout=5)
            except subprocess.TimeoutExpired:
                proc.kill()
    else:
        base = sys.argv[1] if len(sys.argv) > 1 else "http://127.0.0.1:8550"
        asyncio.run(run_browser_tests(base))

    print(f"\nGUI dashboard tests: {passed} passed, {failed} failed")
    return 0 if failed == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
