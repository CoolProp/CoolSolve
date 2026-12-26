#!/usr/bin/env python3
"""
test_gui_dashboards.py — Headless Chromium end-to-end tests for Phase 2 hosted
dashboards (sandboxed iframe, postMessage bridge, CSP security, live solve from
dashboard buttons & SVG actions, pop-up window BroadcastChannel coordination,
and pop-up fallback after closing the main editor window), then the editor-side
behaviour (stop, stale/failed status, maximise, reset, confirmations, CSP of the
GUI page, model changes seen by a pop-up).

Usage:
    python3 tests/test_gui_dashboards.py --auto
"""

import asyncio
import contextlib
import http.server
import json
import os
import shutil
import signal
import subprocess
import sys
import tempfile
import threading
import time
import urllib.request
from pathlib import Path

SERVER_PORT = 18645
DEVTOOLS_PORT = 18646
OUTSIDE_PORT = 18647  # stands for an external site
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
                        # onData calls back at once when the data, built after `ready`, have arrived
                        "typeof window.CoolSolve === 'object' && window.CoolSolve.hosted && "
                        "(() => { let d = false; window.CoolSolve.onData(() => { d = true; }); return d; })()",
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


# Wraps window.fetch of the editor page: counts the solves asked for, and delays or refuses a route.
FETCH_HOOK = """{
window.__solves = 0;
window.__delay = {};
window.__refuse = {};
const realFetch = window.__realFetch || (window.__realFetch = window.fetch);
window.fetch = async (url, init) => {
  const path = String(url).replace('/api/v1', '');
  if (path === '/solve') window.__solves++;
  if (window.__refuse[path]) return new Response(JSON.stringify({error: 'refused by the test: ' + path}), {status: 502});
  const res = await realFetch(url, init);
  if (window.__delay[path]) await new Promise((r) => setTimeout(r, window.__delay[path]));
  return res;
};
}
true
"""


@contextlib.asynccontextmanager
async def open_page(url: str):
    """A new browser target on `url`, as a CDPClient."""
    import websockets

    version = f"http://127.0.0.1:{DEVTOOLS_PORT}/json"
    with urllib.request.urlopen(urllib.request.Request(f"{version}/new?about:blank", method="PUT"), timeout=5) as r:
        target = json.loads(r.read().decode())
    async with websockets.connect(target["webSocketDebuggerUrl"], max_size=32 * 1024 * 1024) as ws:
        page = CDPClient(ws)
        try:
            await page.send("Page.enable")
            await page.send("Runtime.enable")
            await page.send("Target.setAutoAttach", {"autoAttach": True, "waitForDebuggerOnStart": False, "flatten": True})
            await page.send("Page.navigate", {"url": url})
            yield page
        finally:
            await page.close()
            with contextlib.suppress(Exception):
                urllib.request.urlopen(f"{version}/close/{target['id']}", timeout=5).read()


def api(base: str, sid: str, method: str, path: str, body, content_type: str = "application/json"):
    data = body if isinstance(body, str) else json.dumps(body)
    req = urllib.request.Request(
        f"{base}/api/v1{path}", data=data.encode(), method=method,
        headers={"X-CoolSolve-Session": sid, "Content-Type": content_type},
    )
    with urllib.request.urlopen(req, timeout=10) as r:
        return r.read().decode()


def dashboard_html(title: str, body: str) -> str:
    return (
        '<!doctype html><html><head><meta name="coolsolve-dashboard" content="1">'
        f"<title>{title}</title></head><body><cs-dashboard></cs-dashboard><cs-status></cs-status>{body}"
        '<script src="coolsolve-dashboard.js"></script></body></html>'
    )


def pick(menu_button, item):
    """Open a menu and click the item with this text; the promise ends after the click."""
    return (
        f"document.querySelector('{menu_button}').click();"
        "new Promise(r => setTimeout(r, 100)).then(() => "
        f"[...document.querySelectorAll('.dashboard-dropdown-item')].find(b => b.textContent.trim() === '{item}').click())"
    )


def tab(title):
    """One click in the Dashboards menu opens the dashboard."""
    return pick(".dashboard-menu-wrap > .toolbar-btn", title)


def more(item):
    """An item of the '...' menu of the pane that shows a dashboard."""
    return pick(".dashboard-overlay [aria-label=\"More actions\"]", item)


COUNT = "+(document.querySelector('.dashboard-count-badge')?.textContent ?? 0)"
OVERLAY = "!!document.querySelector('.dashboard-overlay')"
CLOSE = "document.querySelector('.dashboard-overlay-close')?.click(); true"


def click(action):
    return f"document.querySelector('cs-button[action=\"{action}\"] button').click()"


def set_box(name, value):
    """Type a value in the number box of an input and leave it."""
    return (
        f"{{ const i = document.querySelector('cs-input[name=\"{name}\"] input[type=number]');"
        f"i.value = '{value}'; i.dispatchEvent(new Event('change', {{bubbles: true}})); }} true"
    )


async def open_editor(page, sid):
    """Show the model of the session `sid` in this page, an editor window."""
    await page.wait_for("!!document.querySelector('.toolbar')")
    await page.eval(f"sessionStorage.setItem('coolsolve_tab_session', '{sid}'); location.reload(); true")
    await asyncio.sleep(0.3)
    await page.wait_for("window.monaco?.editor?.getEditors().length > 0 && " + EDITOR_VALUE + " !== ''")


async def open_popup(page, sid):
    """Make this page the pop-up of the dashboard `main` of the session; returns its frame."""
    await page.wait_for("!!document.querySelector('.toolbar')")
    await page.eval(f"sessionStorage.setItem('coolsolve_tab_session', '{sid}'); location.href = '/?dashboard=main'; true")
    await page.wait_for("!!document.querySelector('.dashboard-popup-header')")
    return await page.find_dashboard_session()


EDITOR_VALUE = "window.monaco.editor.getModels()[0].getValue()"
PILL = "document.querySelector('cs-status .cs-pill')?.textContent"


async def test_editor_side(base: str):
    """The behaviour of the editor window around dashboards, each in its own tab session."""
    sid = "aabbccddeeff00112233445566778899"
    code = "T_ev = 5 [C]\neta = 0.7\nL_pipe = 1.50\ny = T_ev + eta + L_pipe\n"
    main_html = dashboard_html(
        "Edit test",
        '<cs-input name="T_ev" min="-20" max="20" step="1"></cs-input><cs-value name="y"></cs-value>'
        '<cs-button action="solve"></cs-button><cs-button action="stop"></cs-button>'
        '<cs-button action="reset-inputs"></cs-button>',
    )
    outside = []

    class Outside(http.server.BaseHTTPRequestHandler):
        def do_GET(self):
            outside.append(self.path)
            self.send_response(204)
            self.end_headers()

        def log_message(self, *args):
            pass

    server = http.server.ThreadingHTTPServer(("127.0.0.1", OUTSIDE_PORT), Outside)
    threading.Thread(target=server.serve_forever, daemon=True).start()
    leave_html = dashboard_html(
        "Leaves",
        f"<script>window.addEventListener('load', () => setTimeout(() => {{ location.href = "
        f"'http://127.0.0.1:{OUTSIDE_PORT}/leak'; }}, 300));</script>",
    )
    api(base, sid, "PUT", "/files/eescode", {"content": code})
    api(base, sid, "PUT", "/dashboards/main", main_html, "text/html")
    api(base, sid, "PUT", "/dashboards/leave", leave_html, "text/html")
    for pid in ("aa", "bb"):
        api(base, sid, "PUT", f"/plots/{pid}", {"id": pid, "title": pid, "kind": "integral", "x": "t", "y": ["x"]})

    async def use_session(page):
        await page.wait_for("!!document.querySelector('.toolbar')")
        await page.eval(f"sessionStorage.setItem('coolsolve_tab_session', '{sid}'); location.reload(); true")
        await asyncio.sleep(0.3)
        await page.wait_for(COUNT + " === 2")

    async def open_dashboard(page):
        await page.eval(CLOSE)
        await asyncio.sleep(0.1)
        await page.eval(tab("Edit test"))
        ctx = await page.find_dashboard_session()
        await page.wait_for("!!document.querySelector('cs-input input')", session_id=ctx)
        return ctx

    def move(value):
        return (
            "{ const i = document.querySelector('cs-input input[type=number]');"
            f"i.value = '{value}'; i.dispatchEvent(new Event('change', {{bubbles: true}})); }} true"
        )

    def type_line(text):
        return (
            "{ const m = window.monaco.editor.getModels()[0];"
            "const n = m.getLineCount(), c = m.getLineMaxColumn(n);"
            "window.monaco.editor.getEditors()[0].executeEdits('test', [{range: "
            f"{{startLineNumber: n, startColumn: c, endLineNumber: n, endColumn: c}}, text: {json.dumps(text)}}}]); }} true"
        )

    try:
        async with open_page(base + "/") as page:
            await use_session(page)
            await page.wait_for("!!window.monaco?.editor?.getEditors()[0]")
            await page.eval(FETCH_HOOK)

            # The GUI page forbids its frames to leave the server
            await page.eval(tab("Leaves"))
            await asyncio.sleep(1.5)
            check("A dashboard cannot navigate its frame to an external site", not outside, str(outside))

            # Unsaved mark and open mode, on the model as loaded
            ctx = await open_dashboard(page)
            await page.eval(more("Always open in a window"))
            await page.wait_for("document.title.startsWith('* ')")
            html = await page.eval(
                f"fetch('/api/v1/dashboards/main', {{headers: {{'X-CoolSolve-Session': '{sid}'}}}}).then(r => r.text())"
            )
            check("'Always open in a window' rewrites the file and marks the model unsaved",
                  'open="window"' in html and await page.eval("document.title.startsWith('* ')"), html[:200])

            await page.eval(more("Open in this pane from now on"))
            await asyncio.sleep(0.4)

            await page.eval(click("solve"), ctx)
            await page.wait_for(PILL + " === 'solved'", session_id=ctx)
            check("Dashboard solve button asks the server for one solve", await page.eval("window.__solves") == 1)

            await page.eval(move(8), ctx)
            await page.wait_for(PILL + " === 'stale'", timeout=5.0, session_id=ctx)
            check("Changing an input without solving shows 'stale'", await page.eval(PILL, ctx) == "stale")

            # Reset touches only what the dashboard changed, also after it was closed
            await page.eval(
                "{ const m = window.monaco.editor.getModels()[0];"
                "m.setValue(m.getValue().replace('L_pipe = 1.50', 'L_pipe = 7.25')); } true"
            )
            ctx = await open_dashboard(page)
            await page.eval(click("reset-inputs"), ctx)
            await page.wait_for(EDITOR_VALUE + ".includes('T_ev = 5 [C]')", timeout=5.0)
            text = await page.eval(EDITOR_VALUE)
            check("Reset inputs restores the dashboard's inputs and leaves other lines", "L_pipe = 7.25" in text, text)
            await page.wait_for("document.querySelector('cs-input input[type=number]').value === '5'", session_id=ctx)

            # Text typed while the server rewrites the inputs is kept
            await page.eval("window.__delay['/inputs'] = 800; true")
            await page.eval(move(9), ctx)
            await asyncio.sleep(0.25)
            await page.eval(type_line("z = 2\n"))
            await page.wait_for(EDITOR_VALUE + ".includes('T_ev = 9')", timeout=6.0)
            text = await page.eval(EDITOR_VALUE)
            check("Text typed while an input change is in flight is kept", "z = 2" in text, text)
            await page.eval("window.__delay = {}; true")

            # A refused input or solve is shown in the dashboard, and the widget goes back to the model
            await page.eval("window.__refuse['/inputs'] = true; true")
            await page.eval(move(3), ctx)
            await page.wait_for(PILL + " === 'failed'", timeout=5.0, session_id=ctx)
            await page.wait_for("document.querySelector('cs-input input[type=number]').value === '9'", session_id=ctx)
            check(
                "A refused input shows 'failed' and the model's value",
                await page.eval(PILL, ctx) == "failed"
                and await page.eval("document.querySelector('cs-input input[type=number]').value", ctx) == "9",
            )
            await page.eval("window.__refuse = {'/solve': true}; true")
            await page.eval(click("solve"), ctx)
            await page.wait_for(
                "document.querySelector('cs-status').textContent.includes('refused by the test: /solve')",
                timeout=5.0, session_id=ctx,
            )
            check(
                "A failed solve request is reported in the dashboard",
                await page.eval(PILL, ctx) == "failed",
                str(await page.eval("document.querySelector('cs-status').textContent", ctx)),
            )
            await page.eval("window.__refuse = {}; true")

            # Escape in the dashboard leaves the field being edited, then closes the pane; ✕ closes it too
            escape = "document.activeElement.dispatchEvent(new KeyboardEvent('keydown', {key: 'Escape', bubbles: true})); true"
            await page.eval("document.querySelector('cs-input input[type=number]').focus(); true", ctx)
            await page.eval(escape, ctx)
            await asyncio.sleep(0.2)
            still_open = await page.eval(OVERLAY)
            await page.eval(escape, ctx)
            await asyncio.sleep(0.2)
            closed = not await page.eval(OVERLAY)
            await page.eval(tab("Edit test"))
            await page.wait_for(OVERLAY)
            await page.eval(CLOSE)
            await asyncio.sleep(0.1)
            check("Escape and the close button close the dashboard", still_open and closed and not await page.eval(OVERLAY),
                  f"open after the first Escape: {still_open}, closed by the second: {closed}")

            # Maximising keeps the editor and the Diagrams tab mounted
            await page.eval(type_line("w = 3\n"))
            dbl = "document.querySelector('.bottom-panel-header').dispatchEvent(new MouseEvent('dblclick', {bubbles: true})); true"
            await page.eval(dbl)
            await asyncio.sleep(0.2)
            mounted = await page.eval("!!document.querySelector('.monaco-editor') && !!document.querySelector('.thermo-diagram')")
            hidden = await page.eval("document.querySelector('.monaco-editor').offsetParent === null")
            await page.eval(dbl)
            await asyncio.sleep(0.2)
            await page.eval("window.monaco.editor.getModels()[0].undo(); true")
            text = await page.eval(EDITOR_VALUE)
            check("Maximising only hides the editor, which keeps its undo history",
                  mounted and hidden and "w = 3" not in text, f"{mounted} {hidden} {text}")

            # Deleting asks first
            await page.eval(tab("Edit test"))
            await page.wait_for(OVERLAY)
            await page.eval("window.__asked = ''; window.confirm = (m) => { window.__asked = m; return false; }; true")
            await page.eval(more("Delete"))
            await asyncio.sleep(0.4)
            check("Delete asks for confirmation and keeps the dashboard when refused",
                  "Delete" in await page.eval("window.__asked")
                  and await page.eval(COUNT) == 2)
            await page.eval(CLOSE)

            # A rename cannot take the name of another saved plot
            await page.eval("[...document.querySelectorAll('.saved-plot-tab-btn')].find(b => b.textContent === 'bb').click()")
            await page.wait_for("!!document.querySelector('button[title^=\"Rename\"]')")
            await page.eval("document.querySelector('button[title^=\"Rename\"]').click()")
            await page.wait_for("!!document.querySelector('.saved-plot-tab input')")
            await page.eval(
                "{ const i = document.querySelector('.saved-plot-tab input');"
                "Object.getOwnPropertyDescriptor(HTMLInputElement.prototype, 'value').set.call(i, 'aa');"
                "i.dispatchEvent(new Event('input', {bubbles: true}));"
                "i.dispatchEvent(new KeyboardEvent('keydown', {key: 'Enter', bubbles: true})); } true"
            )
            await asyncio.sleep(0.5)
            names = await page.eval("[...document.querySelectorAll('.saved-plot-tab-btn')].map(b => b.textContent).join()")
            check("Renaming a saved plot to a used name is refused", names == "aa,bb", names)

            # A failed solve says why, also when its residual is infinite (null in JSON)
            await page.eval("window.monaco.editor.getModels()[0].setValue('T_ev = 5 [C]\\nx = T_ev/(x-1) + ln(-abs(x))\\n'); true")
            ctx = await open_dashboard(page)
            await page.eval(click("solve"), ctx)
            await page.wait_for("/Block|connection/.test(document.querySelector('cs-status').textContent)", timeout=20.0, session_id=ctx)
            said = await page.eval("document.querySelector('cs-status').textContent", ctx)
            check("A solve that fails with an infinite residual says why", "Block" in said and "connection" not in said, said)

            # Stop from the dashboard ends a running solve
            await page.eval(
                "window.monaco.editor.getModels()[0].setValue("
                + json.dumps("T_ev = 5 [C]\ny = T_ev\n"
                             "dxdt = enthalpy(R134a, T=y+x/1000, P=1e5)/1e6 - x\n"
                             "x = 0 + integral(dxdt, t, 0, 100, 0.0004)\n")
                + "); true"
            )
            ctx = await open_dashboard(page)
            start = time.monotonic()
            await page.eval(click("solve"), ctx)
            await page.wait_for("!document.querySelector('cs-button[action=\"stop\"] button').disabled", session_id=ctx)
            await asyncio.sleep(0.5)
            await page.eval(click("stop"), ctx)
            await page.wait_for(PILL + " !== 'solving'", timeout=20.0, session_id=ctx)
            took = time.monotonic() - start
            check("Dashboard Stop ends the running solve", took < 3.0, f"{took:.1f} s")

            # A popped-out dashboard follows the editor: its reload, then New
            async with open_page(base + "/") as popup:
                await popup.wait_for("!!document.querySelector('.toolbar')")
                await popup.eval(
                    f"sessionStorage.setItem('coolsolve_tab_session', '{sid}');"
                    "location.href = '/?dashboard=main'; true"
                )
                await popup.wait_for("!!document.querySelector('.dashboard-popup-header')")
                await page.eval("location.reload(); true")
                await asyncio.sleep(0.3)
                await page.wait_for(COUNT + " === 2")
                await asyncio.sleep(0.5)
                await page.eval("document.querySelector('.dashboard-menu-wrap > .toolbar-btn').click()")
                await page.wait_for("!!document.querySelector('.dashboard-dropdown')")
                marked = await page.eval(
                    "[...document.querySelectorAll('.dashboard-dropdown-item')].filter(b => b.querySelector('.dashboard-item-hint'))"
                    ".map(b => b.textContent.trim()).join()"
                )
                check("A reloaded editor window learns that the dashboard is popped out", marked == "Edit test", marked)
                await page.eval("document.querySelector('.dashboard-menu-wrap > .toolbar-btn').click()")
                await page.eval(tab("Leaves"))
                await page.wait_for(OVERLAY)

                await page.eval("document.querySelector('button[title^=\"New model\"]').click()")
                await popup.wait_for("document.body.textContent.includes('was not found')", timeout=8.0)
                check(
                    "Pop-up reloads when the editor replaces the model",
                    await popup.eval("document.body.textContent.includes('was not found')"),
                )
                check("New closes the dashboard", not await page.eval(OVERLAY))

        async with open_page(base + "/?reconnect") as page:
            await page.wait_for("!!document.querySelector('.toolbar')")
            await asyncio.sleep(0.5)
            check("/?reconnect opens the editor on the session", await page.eval("!location.search"))

        # A cookie-session tab that starts empty shows no dashboard of an earlier model
        async with open_page(base + "/") as page:
            await page.wait_for("!!document.querySelector('.toolbar')")
            await asyncio.sleep(0.8)
            count = await page.eval(COUNT)
            check("An empty editor lists no dashboard", count == 0, f"dashboards={count}")
    finally:
        server.shutdown()
        server.server_close()


AB_DASHBOARD = (
    '<cs-input name="a" min="-20" max="20" step="1"></cs-input><cs-value name="y"></cs-value>'
    '<cs-button action="solve"></cs-button><cs-button action="reset-inputs"></cs-button>'
)
SHOWN_Y = "document.querySelector('cs-value[name=\"y\"] .cs-num').textContent"


async def test_stale_results(base: str):
    """An input changed after the solve is 'stale' in a pop-up on its own, and after a reload or a reconnection."""
    sid = "aabbccddeeff00112233445566778801"
    api(base, sid, "PUT", "/files/eescode", {"content": "a = 5\ny = ln(a) + 2\n"})
    api(base, sid, "PUT", "/dashboards/main", dashboard_html("AB", AB_DASHBOARD), "text/html")
    solve_button = "document.querySelector('cs-button[action=\"solve\"] button').textContent"

    async with open_page(base + "/") as popup:
        ctx = await open_popup(popup, sid)
        await popup.wait_for("document.querySelector('.dashboard-popup-status').textContent.includes('editor closed')")

        async def solve(value, state):
            await popup.eval(set_box("a", value), ctx)
            await popup.wait_for(PILL + " === 'stale'", timeout=5.0, session_id=ctx)
            await popup.eval(click("solve"), ctx)
            await popup.wait_for(PILL + f" === '{state}'", session_id=ctx)

        await solve(-5, "failed")
        await popup.wait_for(solve_button + " === 'Try Harder'", session_id=ctx)
        await popup.eval(set_box("a", 4), ctx)
        await popup.wait_for(PILL + " === 'stale'", timeout=5.0, session_id=ctx)
        label = await popup.eval(solve_button, ctx)
        check("Pop-up alone: a new input after a failure is solved normally, not by 'Try Harder'", label == "Solve", label)

        await solve(6, "solved")
        await popup.eval(click("reset-inputs"), ctx)
        await popup.wait_for("document.querySelector('cs-input input[type=number]').value === '5'", session_id=ctx)
        await asyncio.sleep(0.3)
        state = await popup.eval(PILL, ctx)
        check("Pop-up alone: Reset inputs shows 'stale'", state == "stale", state)

        await popup.eval(set_box("a", 9), ctx)
        await asyncio.sleep(0.4)
        async with open_page(base + "/") as page:
            await page.wait_for("!!document.querySelector('.toolbar')")
            await page.eval(f"sessionStorage.setItem('coolsolve_tab_session', '{sid}'); location.href = '/?reconnect'; true")
            await page.wait_for("window.monaco?.editor?.getEditors().length > 0 && " + EDITOR_VALUE + ".includes('a = 9')")
            await page.eval(tab("AB"))
            await popup.wait_for("!document.querySelector('.dashboard-popup-status').textContent.includes('editor closed')")
            await asyncio.sleep(0.5)
            ctx = await popup.find_dashboard_session()
            state = await popup.eval(PILL, ctx)
            check("An editor opened on changed inputs shows 'stale'", state == "stale",
                  f"{state} y={await popup.eval(SHOWN_Y, ctx)}")

    async with open_page(base + "/") as page:
        await open_editor(page, sid)
        await page.eval(tab("AB"))
        ctx = await page.find_dashboard_session()
        await page.eval(click("solve"), ctx)
        await page.wait_for(PILL + " === 'solved'", session_id=ctx)
        states = []
        for value in (None, 1):
            if value is not None:
                await page.eval(set_box("a", value), ctx)
                await page.wait_for(PILL + " === 'stale'", timeout=5.0, session_id=ctx)
            await open_editor(page, sid)
            await page.eval(tab("AB"))
            ctx = await page.find_dashboard_session()
            await asyncio.sleep(0.3)
            states.append(await page.eval(PILL, ctx))
        check("A reloaded editor shows 'solved', or 'stale' when the inputs changed", states == ["solved", "stale"], str(states))


async def test_owner_closed(base: str):
    """When the editor window that owns the session closes, exactly one of the others takes over."""
    sid = "aabbccddeeff00112233445566778802"
    api(base, sid, "PUT", "/files/eescode", {"content": "a = 5\ny = a + 2\n"})
    api(base, sid, "PUT", "/dashboards/main", dashboard_html("AB", AB_DASHBOARD), "text/html")
    async with contextlib.AsyncExitStack() as stack:
        editors = [await stack.enter_async_context(open_page(base + "/")) for _ in range(4)]
        popup = await stack.enter_async_context(open_page(base + "/"))
        for page in editors:
            await open_editor(page, sid)
        await open_popup(popup, sid)
        await popup.eval(
            f"window.__ch = new BroadcastChannel('coolsolve-{sid}'); window.__owners = [];"
            "window.__ch.onmessage = (e) => { if (e.data.type === 'owner') window.__owners.push(e.data.from); }; true"
        )
        owners = []
        for closing in (3, 2):
            await editors[closing].eval("window.dispatchEvent(new Event('focus')); true")
            await asyncio.sleep(0.3)
            await editors[closing].eval("location.href = 'about:blank'; true")
            await asyncio.sleep(1.5)
            await popup.eval("window.__owners = []; window.__ch.postMessage({type: 'who-owns', from: 'test'}); true")
            await asyncio.sleep(0.4)
            owners.append(await popup.eval("window.__owners.length"))
        check("One editor takes over when the owner closes", owners == [1, 1], str(owners))


async def test_stopped_integral(base: str):
    """A stopped solve of an INTEGRAL model has no table: the page stays, with its focus, text and player position."""
    sid = "aabbccddeeff00112233445566778803"
    slow = (
        "a = 5 [C]\nb = 1\ndxdt = enthalpy(R134a, T=a+x/1000, P=1e5)/1e6 - x\n"
        "x = 0 + integral(dxdt, t, 0, 100, STEP)\n$IntegralTable t:1 x b\n"
    )
    api(base, sid, "PUT", "/files/eescode", {"content": slow.replace("STEP", "0.5")})
    api(base, sid, "PUT", "/dashboards/main", dashboard_html(
        "Player",
        '<cs-input name="a" min="0" max="20" step="1"></cs-input><cs-input name="b" widget="number"></cs-input>'
        '<cs-value name="b"></cs-value><cs-player></cs-player><cs-plot x="t" y="x"></cs-plot>'
        '<cs-button action="solve"></cs-button><cs-button action="stop"></cs-button>'), "text/html")
    async with open_page(base + "/") as page:
        await open_editor(page, sid)
        await page.eval(tab("Player"))
        ctx = await page.find_dashboard_session()
        await page.eval(click("solve"), ctx)
        await page.wait_for(PILL + " === 'solved'", session_id=ctx)
        await asyncio.sleep(1.0)  # the first table reloads the page
        ctx = await page.find_dashboard_session()
        await page.wait_for("CoolSolve.player.t1 === 100", session_id=ctx)
        await page.eval("window.__samePage = true; CoolSolve.player.seek(40); true", ctx)
        await page.eval("window.monaco.editor.getModels()[0].setValue("
                        + json.dumps(slow.replace("STEP", "0.0004")) + "); true")
        await page.eval(click("solve"), ctx)
        await page.wait_for(PILL + " === 'solving'", session_id=ctx)
        await page.eval("{ const i = document.querySelector('cs-input[name=\"b\"] input'); i.focus(); i.select(); } true", ctx)
        await page.send("Input.insertText", {"text": "12"})
        await asyncio.sleep(0.5)
        await page.eval(click("stop"), ctx)
        await asyncio.sleep(1.5)
        ctx = await page.find_dashboard_session()
        shown = await page.eval(
            "[window.__samePage === true, " + PILL + ", document.querySelector('cs-input[name=\"b\"] input').value,"
            " document.querySelector('cs-value[name=\"b\"] .cs-num').textContent,"
            " document.querySelector('.cs-player-time')?.textContent, document.querySelectorAll('.cs-problems li').length]", ctx)
        check("Stop keeps the page and the text being typed, and shows no trajectory",
              shown == [True, "failed", "12", "1", "\u2014", 0], str(shown))

        await page.eval("window.monaco.editor.getModels()[0].setValue("
                        + json.dumps(slow.replace("STEP", "0.5")) + "); true")
        await page.eval(click("solve"), ctx)
        await page.wait_for(PILL + " === 'solved'", session_id=ctx)
        await asyncio.sleep(0.5)
        ctx = await page.find_dashboard_session()
        shown = await page.eval("[window.__samePage === true, CoolSolve.player.t, CoolSolve.player.t1]", ctx)
        check("The next solve brings the trajectory back at the same position", shown == [True, 40, 100], str(shown))

        # Other columns are another page
        await page.eval("window.monaco.editor.getModels()[0].setValue("
                        + json.dumps(slow.replace("STEP", "0.5").replace("t:1 x b", "t:1 x")) + "); true")
        await page.eval(click("solve"), ctx)
        await asyncio.sleep(1.5)
        ctx = await page.find_dashboard_session()
        same = await page.eval("window.__samePage === true", ctx)
        check("Other table columns still reload the page", not same)


async def test_uploaded_table(base: str):
    """The saved plot of a table read back from a ZIP, whose columns are named T[1,1], T[1,2]."""
    import io
    import zipfile

    sid = "aabbccddeeff00112233445566778804"
    buf = io.BytesIO()
    with zipfile.ZipFile(buf, "w") as zf:
        zf.writestr("m.eescode", "k = 1\n")
        zf.writestr("m-integral.csv", "t,T[1,1],T[1,2],y\n0,1,10,5\n1,2,20,6\n")
        zf.writestr("plots.json", json.dumps({"plots": [
            {"id": "saved", "title": "saved", "kind": "integral", "x": "t", "y": ["T[1,2]", "y"]}]}))
    boundary = "coolsolve-test"
    body = (f'--{boundary}\r\nContent-Disposition: form-data; name="file"; filename="m.zip"\r\n'
            "Content-Type: application/zip\r\n\r\n").encode() + buf.getvalue() + f"\r\n--{boundary}--\r\n".encode()
    urllib.request.urlopen(urllib.request.Request(
        base + "/api/v1/files/upload", data=body, method="POST",
        headers={"X-CoolSolve-Session": sid, "Content-Type": f"multipart/form-data; boundary={boundary}"}), timeout=10).read()
    async with open_page(base + "/") as page:
        await open_editor(page, sid)
        await page.eval("document.querySelector('.saved-plot-tab-btn').click()")
        await page.wait_for("!!document.querySelector('.saved-plot-tab .js-plotly-plot')?.data")
        series = await page.eval(
            "document.querySelector('.saved-plot-tab .js-plotly-plot').data.map((s) => [s.name, [...s.x], [...s.y]])")
        check("Saved plot of an uploaded table reads the column T[1,2]",
              series == [["T[1,2]", [0, 1], [10, 20]], ["y", [0, 1], [5, 6]]], str(series))


async def test_report_plots(base: str):
    """The plots sent to the PDF report have a light grid, whatever the theme of the GUI."""
    sid = "aabbccddeeff00112233445566778805"
    api(base, sid, "PUT", "/files/eescode", {"content": "a = 5\ny = a^2 + 2\n"})
    api(base, sid, "PUT", "/files/conf", {"content": "enableLatexReport = true\n"})
    button = "[...document.querySelectorAll('.toolbar button')].find((b) => /PDF report/.test(b.title))"
    grids = {}
    async with open_page(base + "/") as page:
        for theme in ("light", "dark"):
            await page.wait_for("!!document.querySelector('.toolbar')")
            await page.eval(f"localStorage.setItem('coolsolve-theme', '{theme}'); true")
            await open_editor(page, sid)
            await page.eval(
                "{ const send = window.fetch; window.fetch = (u, i) => { if (!String(u).includes('/latex/compile')) return send(u, i);"
                "window.__report = JSON.parse(i.body); return Promise.resolve(new Response('{}', {status: 500})); }; } true")
            await page.eval("[...document.querySelectorAll('.toolbar button')].find((b) => /^Solve/.test(b.textContent.trim())).click()")
            await page.wait_for(f"!!{button} && !{button}.disabled")
            await page.eval("[...document.querySelectorAll('.bottom-panel-header .tab-btn')].find((b) => b.textContent === 'Parametric').click()")
            select = "[...document.querySelectorAll('.bottom-panel select')].find((s) => [...s.options].some((o) => o.value === 'a'))"
            await page.wait_for("!!" + select)
            await page.eval(
                f"{{ const s = {select};"
                "Object.getOwnPropertyDescriptor(HTMLSelectElement.prototype, 'value').set.call(s, 'a');"
                "s.dispatchEvent(new Event('change', {bubbles: true})); } true")
            await asyncio.sleep(0.3)
            await page.eval("[...document.querySelectorAll('.bottom-panel button')].find((b) => /^\\s*Run/.test(b.textContent)).click()")
            await page.wait_for("!!document.querySelector('.js-plotly-plot')?.data")
            await page.eval(f"{button}.click()")
            await page.wait_for("window.__report?.plots?.length > 0")
            # Pixels of the light grid (#e2e8f0) and of the light text (#0f172a), the color of a wrong grid
            grids[theme] = await page.eval("""(async () => {
              const image = new Image();
              image.src = window.__report.plots[0].data;
              await image.decode();
              const canvas = Object.assign(document.createElement('canvas'), {width: image.width, height: image.height});
              const g = canvas.getContext('2d');
              g.drawImage(image, 0, 0);
              const px = g.getImageData(0, 0, canvas.width, canvas.height).data;
              let grid = 0, text = 0;
              for (let i = 0; i < px.length; i += 4) {
                if (px[i] === 0xe2 && px[i + 1] === 0xe8 && px[i + 2] === 0xf0) grid++;
                if (px[i] === 0x0f && px[i + 1] === 0x17 && px[i + 2] === 0x2a) text++;
              }
              return [grid, text];
            })()""")
        await page.eval("localStorage.removeItem('coolsolve-theme'); true")
    check("Report plots have the light grid in both themes", all(g > 10 * t for g, t in grids.values()), str(grids))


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
                await main.eval(FETCH_HOOK)

                # 1. The dashboard is in the menu, not in the lower pane; the saved diagram is a bottom tab
                await main.wait_for(COUNT + " === 1")
                tabs = await main.eval("document.querySelector('.bottom-panel-header').textContent")
                check("The dashboard of the model on disk is in the menu and not in the lower pane",
                      "heat pump" not in tabs.lower(), f"tabs={tabs}")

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

                # 2. One click in the menu opens the pane over the editor, with the sandboxed frame
                await main.eval(tab("R134a heat pump cycle"))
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

                # Close, open again and test SVG data-cs-action="solve"
                await main.eval(CLOSE)
                await asyncio.sleep(0.1)
                await main.eval(tab("R134a heat pump cycle"))
                dash_ctx2 = await main.find_dashboard_session()
                solves = await main.eval("window.__solves")
                await main.eval(
                    "document.querySelector('svg [data-cs-action=\"solve\"]').dispatchEvent(new MouseEvent('click', {bubbles: true}))",
                    dash_ctx2,
                )
                await asyncio.sleep(0.6)
                state_pill = await main.eval("document.querySelector('cs-status .cs-pill')?.textContent", dash_ctx2)
                check(
                    "SVG data-cs-action='solve' triggers solve",
                    await main.eval("window.__solves") == solves + 1 and state_pill == "solved",
                    f"pill={state_pill}",
                )

                # A change made before the editor has loaded has no undo entry
                await main.wait_for("window.monaco?.editor?.getEditors().length > 0")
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
                await main.wait_for("!!window.monaco?.editor")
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
                await main.wait_for("document.querySelector('.dash-code-box')?.value?.includes('<cs-schematic>')", timeout=8.0)
                hint = await main.eval("document.querySelector('.dash-hint').textContent")
                check("The dialog names the saved diagrams that a dashboard can show", "can show: ph" in hint, hint)
                check("Add dashboard dialog generates AI prompt with contract and model vars", True)
                # Switch to 'From a template' route and add a dashboard directly
                await main.eval("[...document.querySelectorAll('.dash-modal-tab')].find(b => b.textContent.includes('template')).click()")
                await main.wait_for("!!document.querySelector('.dash-template-grid')")
                await main.eval("[...document.querySelectorAll('.dash-modal-footer button')].find(b => b.textContent.includes('Add to model')).click()")
                await main.wait_for("!document.querySelector('.dash-modal') && " + COUNT + " === 2 && " + OVERLAY, timeout=10.0)
                check("Adding dashboard from template creates & opens the 2nd dashboard", True)
                # Re-select the first dashboard ('main') before popup test
                await main.eval(tab("R134a heat pump cycle"))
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
                    await sp.wait_for(COUNT + " === 1")
                    await sp.eval(tab("Throttle"))
                    s_ctx = await sp.find_dashboard_session()
                    # A change made before the editor has loaded has no undo entry
                    await sp.wait_for("window.monaco?.editor?.getEditors().length > 0")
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
                    solves = await main.eval("window.__solves")
                    await popup.eval("document.querySelector('cs-button[action=\"solve\"] button').click()", pop_ctx)
                    await asyncio.sleep(0.8)
                    pop_cop = await popup.eval("document.querySelector('cs-value[name=\"COP\"] .cs-num').textContent", pop_ctx)
                    check(
                        "Solve button in pop-up works via editor window",
                        await main.eval("window.__solves") == solves + 1 and float(pop_cop) > 3.0,
                        f"COP={pop_cop}",
                    )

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

            await test_editor_side(base)
            await test_stale_results(base)
            await test_owner_closed(base)
            await test_stopped_integral(base)
            await test_uploaded_table(base)
            await test_report_plots(base)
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
