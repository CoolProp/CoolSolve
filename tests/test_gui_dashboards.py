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

                # 1. Dashboard tab appears automatically from disk-opened example
                await main.wait_for("!!document.querySelector('.dashboard-tab-btn')")
                tab_text = await main.eval("document.querySelector('.dashboard-tab-btn').textContent.trim()")
                check("GUI shows dashboard bottom tab from disk model", "heat pump" in tab_text.lower(), f"tab={tab_text}")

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
