#!/usr/bin/env python3
"""
test_dashboard_api.py — REST API & ZIP bundle round-trip tests for Phase 2 dashboards.

Usage:
    python3 tests/test_dashboard_api.py --auto
    python3 tests/test_dashboard_api.py http://127.0.0.1:8550
"""

import io
import json
import os
import re
import secrets
import shutil
import signal
import subprocess
import sys
import tempfile
import threading
import time
import urllib.error
import urllib.request
import zipfile
from pathlib import Path

PORT = 18640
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


def find_binary(repo_root: Path) -> Path:
    for cand in (repo_root / "build" / "coolsolve", Path("./coolsolve"), Path("./build/coolsolve")):
        if cand.is_file():
            return cand.resolve()
    raise FileNotFoundError("coolsolve binary not found")


def req(
    base: str,
    method: str,
    path: str,
    body: bytes | str | None = None,
    content_type: str = "application/json",
    sid: str | None = None,
):
    headers = {"Origin": base}
    if sid:
        headers["X-CoolSolve-Session"] = sid
    if body is not None:
        if isinstance(body, str):
            body = body.encode("utf-8")
        headers["Content-Type"] = content_type
    r = urllib.request.Request(base + path, data=body, headers=headers, method=method)
    try:
        with urllib.request.urlopen(r, timeout=20) as resp:
            return resp.status, dict(resp.headers), resp.read()
    except urllib.error.HTTPError as e:
        return e.code, dict(e.headers), e.read()


def multipart_zip(zip_bytes: bytes, filename: str = "bundle.zip"):
    boundary = "----CoolSolveDashTestBoundary"
    body = (
        f"--{boundary}\r\n"
        f'Content-Disposition: form-data; name="file"; filename="{filename}"\r\n'
        f"Content-Type: application/zip\r\n\r\n"
    ).encode("utf-8") + zip_bytes + f"\r\n--{boundary}--\r\n".encode("utf-8")
    return body, f"multipart/form-data; boundary={boundary}"


def wait_server(base: str):
    for _ in range(80):
        try:
            st, _, _ = req(base, "GET", "/api/v1/health")
            if st == 200:
                return
        except Exception:
            time.sleep(0.1)
    raise RuntimeError(f"Server at {base} did not become ready")


def upload(base: str, files: dict, sid: str, name: str = "m.zip"):
    buf = io.BytesIO()
    with zipfile.ZipFile(buf, "w") as zf:
        for fname, content in files.items():
            zf.writestr(fname, content)
    body, ctype = multipart_zip(buf.getvalue(), name)
    return req(base, "POST", "/api/v1/files/upload", body, ctype, sid=sid)


def bundle_names(base: str, sid: str):
    st, _, raw = req(base, "GET", "/api/v1/files/bundle", sid=sid)
    return sorted(zipfile.ZipFile(io.BytesIO(raw)).namelist()) if st == 200 else [f"HTTP {st}"]


def get_json(base: str, path: str, sid: str):
    st, _, raw = req(base, "GET", path, sid=sid)
    return json.loads(raw) if st == 200 else {"httpStatus": st, "body": raw[:200]}


def set_code(base: str, code: str, sid: str):
    req(base, "PUT", "/api/v1/files/eescode", json.dumps({"content": code}), sid=sid)


def solve(base: str, sid: str):
    req(base, "POST", "/api/v1/solve", json.dumps({}), sid=sid)
    for _ in range(200):
        if req(base, "GET", "/api/v1/solve/result", sid=sid)[0] == 200:
            return
        time.sleep(0.05)


def wait_status(base: str, sid: str, states=("solved", "failed")):
    """The dashboard status once the solve thread has stored its verdict."""
    for _ in range(200):
        status = get_json(base, "/api/v1/dashboard-data", sid)["status"]
        if status["state"] in states:
            break
        time.sleep(0.05)
    return status


def test_serving_headers(base: str, sid: str):
    st, hdrs, _ = req(base, "GET", "/api/v1/dashboards/main", sid=sid)
    check(
        "Dashboard source is served as inert text",
        hdrs.get("Content-Type", "").startswith("text/plain") and hdrs.get("X-Content-Type-Options") == "nosniff",
        str(hdrs),
    )
    st, hdrs, _ = req(base, "GET", f"/d/{sid}/assets/icon.svg")
    csp = hdrs.get("Content-Security-Policy", "")
    check("Dashboard assets are sandboxed", "sandbox" in csp and "default-src 'none'" in csp, csp)

    r = urllib.request.Request(f"{base}/d/{sid}/main.html",
                               headers={"X-Forwarded-Host": "proxy.example, inner.example"})
    with urllib.request.urlopen(r, timeout=20) as resp:
        csp = resp.headers.get("Content-Security-Policy", "")
    directives = {d.split()[0]: d.split()[1:] for d in csp.split(";") if d.strip()}
    check("/d page allows framing by the GUI only", directives.get("frame-ancestors") == ["'self'"], csp)
    check(
        "/d page names the session path on the browser's host instead of 'self'",
        f"http://proxy.example/d/{sid}/" in directives.get("img-src", [])
        and all("'self'" not in directives.get(k, []) for k in ("script-src", "style-src", "img-src", "font-src")),
        csp,
    )

    for host in ("[::1]:8550", "my_host:81"):
        r = urllib.request.Request(f"{base}/d/{sid}/main.html", headers={"X-Forwarded-Host": host})
        with urllib.request.urlopen(r, timeout=20) as resp:
            csp = resp.headers.get("Content-Security-Policy", "")
        check(f"/d page uses 'self' on {host}, which a policy cannot name",
              "script-src 'self' 'unsafe-inline';" in csp and "://" not in csp, csp)

    req(base, "PUT", "/api/v1/dashboards/assets/Logo.SVG", b"<svg/>", "application/octet-stream", sid=sid)
    st, hdrs, _ = req(base, "GET", f"/d/{sid}/assets/Logo.SVG")
    check("Asset type does not depend on the case of the extension",
          hdrs.get("Content-Type") == "image/svg+xml", str(hdrs.get("Content-Type")))


def test_bad_input(base: str):
    sid = secrets.token_hex(16)
    st, _, _ = req(base, "PUT", "/api/v1/dashboards/assets/%FF.png", b"x", "application/octet-stream", sid=sid)
    check("Asset name that is not UTF-8 is refused", st == 400, f"status={st}")
    st, _, _ = req(base, "PUT", "/api/v1/dashboards/assets/big.png", b"x" * ((10 << 20) + 1),
                   "application/octet-stream", sid=sid)
    check("Asset above the size limit is refused with 413", st == 413, f"status={st}")
    st, _, raw = req(base, "POST", "/api/v1/dashboards/check", b'<cs-value name="caf\xe9"></cs-value>',
                     "text/html", sid=sid)
    check("Checker answers for a page that is not UTF-8", st == 200, f"status={st} {raw[:200]}")

    req(base, "PUT", "/api/v1/dashboards/main", "<title>&#55357;&#56520; Heat pump</title>", "text/html", sid=sid)
    st, _, raw = req(base, "GET", "/api/v1/dashboards", sid=sid)
    check("A title with UTF-16 surrogate references does not break the list", st == 200, f"status={st} {raw[:200]}")

    st, _, raw = upload(base, {"m.eescode": "x = 1\n", "dashboards/Main.HTML": b"<title>caf\xe9</title>"}, sid)
    check("Upload refuses a .HTML file that is not UTF-8", st == 400, f"status={st} {raw[:200]}")

    for bad in ('[{"id": 1, "title": "t"}]', '[{"id": "a", "title": null}]', '["a"]'):
        st, _, _ = req(base, "PUT", "/api/v1/plots", '{"plots": %s}' % bad, sid=sid)
        check(f"PUT /api/v1/plots refuses {bad}", st == 400, f"status={st}")
    st, _, _ = req(base, "PUT", "/api/v1/plots/a", json.dumps({"title": 3}), sid=sid)
    check("PUT /api/v1/plots/a refuses a numeric title", st == 400, f"status={st}")
    st, _, _ = upload(base, {"m.eescode": "x = 1\n", "plots.json": '{"plots": [{"id": 1}]}',
                             "dashboards/main.html": '<cs-plot ref="t"></cs-plot>'}, sid)
    names = bundle_names(base, sid)
    check("An invalid plots.json is left out and the model can still be saved",
          st == 200 and "m.eescode" in names and "plots.json" not in names, f"{st} {names}")

    sid = secrets.token_hex(16)
    set_code(base, "x = 1\n", sid)
    req(base, "PUT", "/api/v1/dashboards/assets/a.png", b"png", "application/octet-stream", sid=sid)
    names = bundle_names(base, sid)
    check("Bundle keeps the assets of a model without a dashboard", "dashboards/assets/a.png" in names, str(names))


def test_status_and_snapshots(base: str):
    sid = secrets.token_hex(16)
    set_code(base, "a = 2\nb = 3*a\n", sid)
    solve(base, sid)
    status = wait_status(base, sid)
    check("Solved status carries an ISO 8601 solvedAt",
          status["state"] == "solved" and status.get("solvedAt", "").endswith("Z") and "T" in status["solvedAt"],
          str(status))

    # The code changes after the solve: the snapshots keep the inputs of their solution
    set_code(base, "a = 5\nb = 3*a\n", sid)
    data = get_json(base, "/api/v1/dashboard-data", sid)
    check("Hosted data shows the input of the code", data["variables"]["a"]["value"] == 5, str(data["variables"]["a"]))
    req(base, "PUT", "/api/v1/dashboards/main", '<cs-value name="a"></cs-value>', "text/html", sid=sid)
    st, _, raw = req(base, "GET", "/api/v1/files/bundle", sid=sid)
    results = zipfile.ZipFile(io.BytesIO(raw)).read("dashboards/results.js").decode()
    snap = json.loads(results[results.index("=") + 1:].strip().rstrip(";"))
    check("results.js shows the solved input", snap["variables"]["a"]["value"] == 2, str(snap["variables"]["a"]))
    check("results.js carries the warning naming the input",
          "for a:" in snap["status"].get("warning", ""), str(snap["status"]))
    st, _, raw = req(base, "GET", "/api/v1/dashboards/main/standalone", sid=sid)
    m = re.search(rb'<script[^>]*id="coolsolve-data"[^>]*>(.*?)</script>', raw, re.S)
    snap = json.loads(m.group(1)) if m else {}
    check("Standalone export shows the solved input",
          snap.get("variables", {}).get("a", {}).get("value") == 2, str(snap.get("variables")))
    check("Standalone export carries the warning naming the input",
          "for a:" in snap.get("status", {}).get("warning", ""), str(snap.get("status")))

    for code, what in (("x = 0\ny = 1/x\n", "a failed verification"), ("x = = 1\n", "a parse error")):
        set_code(base, code, sid)
        solve(base, sid)
        status = wait_status(base, sid)
        check(f"Status is 'failed' after {what}",
              status["state"] == "failed" and status["message"] and status.get("solvedAt"), str(status))

    set_code(base, "y = 1 + integral(dydt, t, 0, 1000, 0.001)\ndydt = -y/100\n", sid)
    req(base, "POST", "/api/v1/solve", json.dumps({}), sid=sid)
    status = get_json(base, "/api/v1/dashboard-data", sid)["status"]
    check("Status is 'solving' while the solve runs", status["state"] == "solving", str(status))
    req(base, "POST", "/api/v1/solve/cancel", "{}", sid=sid)
    wait_status(base, sid)


def test_changed_since_solve(base: str):
    """GET /files/eescode says whether the results of the session are those of its code."""
    sid = secrets.token_hex(16)

    def changed():
        return get_json(base, "/api/v1/files/eescode", sid).get("changedSinceSolve")

    def set_input(value):
        req(base, "POST", "/api/v1/inputs", json.dumps({"values": {"a": value}}), sid=sid)

    set_code(base, "a = 2\nb = 3*a\n", sid)
    solve(base, sid)
    seen = [changed()]
    set_input(5)
    seen.append(changed())
    solve(base, sid)
    seen.append(changed())
    check("changedSinceSolve follows the input changes and the solves", seen == [False, True, False], str(seen))

    set_input(7)
    upload(base, {"m.eescode": "a = 1\n", "m.sol": "a = 1\n"}, sid)
    seen = [changed()]
    set_input(3)
    seen.append(changed())
    req(base, "POST", "/api/v1/back", "{}", sid=sid)
    seen.append(changed())
    check("changedSinceSolve of a model opened with its .sol, and after Back", seen == [False, True, True], str(seen))


def test_model_change(base: str):
    """What belongs to a model (parametric study, integral table) goes with it and comes back with Back."""
    sid = secrets.token_hex(16)
    set_code(base, "a = 2\ny = 1 + integral(dydt, t, 0, 1)\ndydt = -a*y\n$IntegralTable t:0.5 y\n", sid)
    solve(base, sid)
    wait_status(base, sid)
    req(base, "POST", "/api/v1/parametric",
        json.dumps({"sweepVariables": [{"name": "a", "values": [1, 2]}]}), sid=sid)
    for _ in range(200):
        if req(base, "GET", "/api/v1/parametric/result", sid=sid)[0] == 200:
            break
        time.sleep(0.05)
    before = get_json(base, "/api/v1/dashboard-data", sid)
    check("Data hold the study and the trajectory", "parametric" in before and "integral" in before, str(sorted(before)))

    req(base, "POST", "/api/v1/new", "{}", sid=sid)
    set_code(base, "z = 1\n", sid)
    data = get_json(base, "/api/v1/dashboard-data", sid)
    check("A new model has no study of the previous one",
          "parametric" not in data and data["status"]["state"] == "unsolved", str(data))
    req(base, "POST", "/api/v1/back", "{}", sid=sid)
    data = get_json(base, "/api/v1/dashboard-data", sid)
    check("Back restores the study, the trajectory and the status",
          all(data.get(k) == before.get(k) for k in ("parametric", "integral", "status")), str(data.get("status")))

    upload(base, {"m.eescode": "z = 1\n"}, sid)
    data = get_json(base, "/api/v1/dashboard-data", sid)
    check("An uploaded model has no study of the previous one", "parametric" not in data, str(data.get("parametric")))

    st, _, raw = req(base, "POST", "/api/v1/library/open", json.dumps({"id": "CSL-0225"}), sid=sid)
    if st == 200:  # the library is not embedded in every build
        title = json.loads(raw)["title"]
        data = get_json(base, "/api/v1/dashboard-data", sid)
        check("Data of a library model carry its title", data["model"]["title"] == title, str(data["model"]))


def test_concurrent_writes(base: str):
    """Readers of the model text run while two requests replace it."""
    sid = secrets.token_hex(16)
    code = "a = 1\n" + "".join(f"b{i} = a + {i}\n" for i in range(300))
    # Two sizes, so that each write reallocates the text the other requests are reading
    longer = code + '"' + "x" * (1 << 20) + '"\n'
    set_code(base, code, sid)
    stop = time.time() + 4
    bad = []

    def loop(action):
        while time.time() < stop and not bad:
            try:
                action()
            except Exception as e:  # the server is gone
                bad.append(repr(e))

    def read():
        data = get_json(base, "/api/v1/dashboard-data", sid)
        if "a" not in data.get("variables", {}):
            bad.append(str(data)[:200])

    actions = [read] * 4 + [
        lambda: set_code(base, code, sid),
        lambda: set_code(base, longer, sid),
        lambda: req(base, "POST", "/api/v1/inputs", json.dumps({"values": {"a": 2}}), sid=sid),
    ]
    threads = [threading.Thread(target=loop, args=(a,)) for a in actions]
    for t in threads:
        t.start()
    for t in threads:
        t.join()
    check("The model text is read whole while it is being replaced", not bad, str(bad[:1]))


def run_tests(base: str, repo_root: Path):
    sid = secrets.token_hex(16)
    ex_dir = repo_root / "examples" / "dashboards"
    code = (ex_dir / "simple_cycle.eescode").read_text(encoding="utf-8")
    diags = (ex_dir / "diagrams.json").read_text(encoding="utf-8")
    html = (ex_dir / "dashboards" / "main.html").read_text(encoding="utf-8")

    # 1. Load model, diagram definitions, asset, and dashboard
    st, _, _ = req(base, "PUT", "/api/v1/files/eescode", json.dumps({"content": code}), sid=sid)
    check("PUT eescode succeeds", st == 200, f"status={st}")
    st, _, _ = req(base, "PUT", "/api/v1/diagram/definitions", diags, sid=sid)
    check("PUT diagram definitions succeeds", st == 200, f"status={st}")

    svg_asset = b'<svg xmlns="http://www.w3.org/2000/svg" width="10" height="10"></svg>'
    st, _, raw = req(base, "PUT", "/api/v1/dashboards/assets/icon.svg", svg_asset, "application/octet-stream", sid=sid)
    check("PUT dashboard asset succeeds", st == 200 and json.loads(raw)["file"] == "icon.svg", f"status={st}")

    # Invalid asset name rejected
    st, _, _ = req(base, "PUT", "/api/v1/dashboards/assets/bad.exe", b"nope", "application/octet-stream", sid=sid)
    check("PUT asset with disallowed extension returns 400", st == 400, f"status={st}")

    # PUT dashboard with asset reference + valid bindings
    html_with_asset = html.replace("</header>", '<img src="assets/icon.svg" alt=""></header>')
    st, _, raw = req(base, "PUT", "/api/v1/dashboards/main", html_with_asset, "text/html; charset=utf-8", sid=sid)
    put_j = json.loads(raw)
    check(
        "PUT /api/v1/dashboards/main succeeds with 0 checker errors",
        st == 200 and put_j.get("success") and put_j["check"]["errors"] == 0,
        str(put_j),
    )

    # Invalid dashboard name rejected
    st, _, _ = req(base, "PUT", "/api/v1/dashboards/bad$name", html, "text/html", sid=sid)
    check("PUT dashboard with invalid name returns 400", st == 400, f"status={st}")

    # GET list
    st, _, raw = req(base, "GET", "/api/v1/dashboards", sid=sid)
    list_j = json.loads(raw)
    check(
        "GET /api/v1/dashboards returns sessionId and main dashboard",
        st == 200 and list_j.get("sessionId") == sid and len(list_j.get("dashboards", [])) == 1,
        str(list_j),
    )

    # POST check (broken HTML)
    st, _, raw = req(
        base, "POST", "/api/v1/dashboards/check",
        json.dumps({"html": '<!doctype html><html><body><cs-value name="BOGUS"></cs-value></body></html>'}),
        sid=sid,
    )
    chk_j = json.loads(raw)
    check("POST /api/v1/dashboards/check reports errors", st == 200 and chk_j["errors"] >= 1, str(chk_j))

    # Phase 6: POST /api/v1/dashboards/prompt
    st, _, raw = req(
        base, "POST", "/api/v1/dashboards/prompt",
        json.dumps({"request": "Show COP and ph", "dashboardName": "cycle", "includeCode": True, "includeValues": True}),
        sid=sid,
    )
    pr_j = json.loads(raw)
    pr_txt = pr_j.get("prompt", "")
    check(
        "POST /api/v1/dashboards/prompt returns contract, variables, diagram ref, and code",
        st == 200 and "Show COP and ph" in pr_txt and "<cs-schematic>" in pr_txt and "`COP`" in pr_txt and 'ref="ph"' in pr_txt and "```ees" in pr_txt,
        f"status={st}, len={len(pr_txt)}",
    )

    # Solve the model so dashboard-data has real solved values & diagram SVG
    st, _, _ = req(base, "POST", "/api/v1/solve", json.dumps({"debug": False}), sid=sid)
    check("POST /api/v1/solve starts", st == 200, f"status={st}")
    for _ in range(100):
        st, _, raw = req(base, "GET", "/api/v1/solve/result", sid=sid)
        if st == 200:
            break
        time.sleep(0.05)
    check("Solve completes", st == 200)

    # POST /api/v1/dashboard-data with diagram plot request
    st, _, raw = req(
        base, "POST", "/api/v1/dashboard-data",
        json.dumps({"plots": [{"ref": "ph", "width": 600, "height": 400}], "theme": "light"}),
        sid=sid,
    )
    data_j = json.loads(raw)
    check(
        "POST /api/v1/dashboard-data returns schema/1, COP, and CoolPlot SVG diagram",
        st == 200
        and data_j.get("schema") == "coolsolve-dashboard-data/1"
        and data_j["variables"]["COP"]["value"] > 3.0
        and "<svg" in data_j["plots"]["ph"]["svg"],
        f"status={st}",
    )

    # GET /api/v1/dashboards/main/standalone
    st, hdrs, raw = req(base, "GET", "/api/v1/dashboards/main/standalone", sid=sid)
    sa_text = raw.decode("utf-8", errors="replace")
    check(
        "GET /api/v1/dashboards/main/standalone inlines data, runtime, and asset data URI",
        st == 200
        and 'id="coolsolve-data"' in sa_text
        and "data:image/svg+xml;base64," in sa_text
        and "<svg" in sa_text,
        f"status={st}, len={len(sa_text)}",
    )

    # Sandboxed serving routes /d/{sid}/...
    st, hdrs, raw = req(base, "GET", f"/d/{sid}/main.html")
    csp = hdrs.get("Content-Security-Policy", "")
    check(
        "GET /d/{sid}/main.html returns strict CSP with sandbox allow-scripts & connect-src 'none'",
        st == 200 and "sandbox allow-scripts" in csp and "connect-src 'none'" in csp,
        f"status={st}, csp={csp}",
    )

    st, _, rt_raw = req(base, "GET", f"/d/{sid}/coolsolve-dashboard.js")
    check("GET /d/{sid}/coolsolve-dashboard.js serves runtime JS", st == 200 and len(rt_raw) > 5000, f"status={st}")

    st, _, pl_raw = req(base, "GET", f"/d/{sid}/plotly.js")
    check("GET /d/{sid}/plotly.js serves Plotly JS", st == 200 and len(pl_raw) > 500000, f"status={st}")

    st, _, as_raw = req(base, "GET", f"/d/{sid}/assets/icon.svg")
    check("GET /d/{sid}/assets/icon.svg serves asset", st == 200 and as_raw == svg_asset, f"status={st}")

    # Unknown session rejected on /d/...
    st, _, _ = req(base, "GET", f"/d/{'0'*32}/main.html")
    check("GET /d/<unknown-sid>/main.html returns 404", st == 404, f"status={st}")

    test_serving_headers(base, sid)
    req(base, "DELETE", "/api/v1/dashboards/assets/Logo.SVG", sid=sid)

    # ZIP bundle round-trip (§9.7)
    st, _, zip_bytes = req(base, "GET", "/api/v1/files/bundle", sid=sid)
    check("GET /api/v1/files/bundle returns ZIP", st == 200 and zip_bytes[:2] == b"PK", f"status={st}")
    with zipfile.ZipFile(io.BytesIO(zip_bytes)) as zf:
        names = set(zf.namelist())
        check(
            "Bundle includes dashboards/main.html, assets/icon.svg, runtime, and results.js",
            {
                "dashboards/main.html",
                "dashboards/assets/icon.svg",
                "dashboards/coolsolve-dashboard.js",
                "dashboards/results.js",
            }.issubset(names),
            str(sorted(names)),
        )
        res_js = zf.read("dashboards/results.js").decode("utf-8")
        check("dashboards/results.js defines window.COOLSOLVE_DATA", res_js.startswith("window.COOLSOLVE_DATA = "))

    # Upload bundle into a brand-new session and confirm round-trip
    sid2 = secrets.token_hex(16)
    mp_body, mp_ct = multipart_zip(zip_bytes, "simple_cycle.zip")
    st, _, raw = req(base, "POST", "/api/v1/files/upload", mp_body, mp_ct, sid=sid2)
    check("POST /api/v1/files/upload succeeds in fresh session", st == 200, f"status={st}")

    st, _, raw = req(base, "GET", "/api/v1/dashboards", sid=sid2)
    list2 = json.loads(raw)
    check(
        "Uploaded bundle restores dashboards/main.html only (ignores generated JS files)",
        st == 200 and [d["name"] for d in list2["dashboards"]] == ["main"],
        str(list2),
    )
    st, _, html2 = req(base, "GET", "/api/v1/dashboards/main", sid=sid2)
    check("Restored dashboard HTML matches original", st == 200 and html2.decode("utf-8") == html_with_asset)
    st, _, as2 = req(base, "GET", f"/d/{sid2}/assets/icon.svg")
    check("Restored dashboard asset matches original", st == 200 and as2 == svg_asset)

    # DELETE dashboard
    st, _, _ = req(base, "DELETE", "/api/v1/dashboards/main", sid=sid2)
    check("DELETE /api/v1/dashboards/main succeeds", st == 200)
    st, _, raw = req(base, "GET", "/api/v1/dashboards", sid=sid2)
    check("Dashboard removed after DELETE", len(json.loads(raw)["dashboards"]) == 0)

    # Phase 3: /api/v1/parse shared input detection + /api/v1/inputs rewrite
    throttle_code = (
        "R$ = 'R134a' \"refrigerant\"\n"
        "$IF R$ = 'R1234yf'\n"
        "  P[2] = 300E3\n"
        "$ELSE\n"
        "  P[2] = 400E3\n"
        "$ENDIF\n"
        "T[1] = 50 [°C] \"inlet temp\"\n"
        "P[1] = 1000E3 [Pa]\n"
        "h[1] = enthalpy(R$, T=T[1], P=P[1])\n"
        "h[2] = h[1]\n"
        "T[2] = temperature(R$, P=P[2], h=h[2])\n"
    )
    sid3 = secrets.token_hex(16)
    st, _, raw = req(base, "POST", "/api/v1/parse", json.dumps({"source": throttle_code}), sid=sid3)
    pj = json.loads(raw)
    vars_by_name = {v["name"]: v for v in pj.get("variables", [])}
    check(
        "POST /api/v1/parse detects array element T[1] as isImposed and R$ as string input with options",
        st == 200
        and vars_by_name.get("T[1]", {}).get("isImposed") is True
        and vars_by_name.get("R$", {}).get("isStringInput") is True
        and set(vars_by_name.get("R$", {}).get("stringOptions", [])) == {"R134a", "R1234yf"},
        str({k: vars_by_name.get(k) for k in ("T[1]", "R$")}),
    )

    st, _, raw = req(
        base, "POST", "/api/v1/inputs",
        json.dumps({"eescode": throttle_code, "values": {"T[1]": 42.5, "R$": "R1234yf"}}),
        sid=sid3,
    )
    rw = json.loads(raw)
    check(
        "POST /api/v1/inputs rewrites array element & string preserving comments/units",
        st == 200
        and rw.get("success") is True
        and len(rw.get("changed", [])) == 2
        and "T[1] = 42.5 [°C] \"inlet temp\"" in rw["eescode"]
        and "R$ = 'R1234yf' \"refrigerant\"" in rw["eescode"],
        str(rw),
    )

    # Negative: non-input or wrong type rejected with 400
    st, _, _ = req(
        base, "POST", "/api/v1/inputs",
        json.dumps({"eescode": throttle_code, "values": {"h[1]": 999}}),
        sid=sid3,
    )
    check("POST /api/v1/inputs rejects non-input h[1] with 400", st == 400, f"status={st}")

    st, _, _ = req(
        base, "POST", "/api/v1/inputs",
        json.dumps({"eescode": throttle_code, "values": {"R$": 123}}),
        sid=sid3,
    )
    check("POST /api/v1/inputs rejects number for string input R$ with 400", st == 400, f"status={st}")

    # Phase 4: Saved plots API (/api/v1/plots) + ZIP bundle round-trip + dashboard-data ref
    plot_spec = {"id": "y_vs_t", "title": "y vs t", "kind": "integral", "x": "t", "y": ["y"]}
    st, _, raw = req(base, "PUT", "/api/v1/plots/y_vs_t", json.dumps(plot_spec), sid=sid3)
    check("PUT /api/v1/plots/y_vs_t succeeds", st == 200 and json.loads(raw).get("id") == "y_vs_t", f"status={st}")

    st, _, raw = req(base, "GET", "/api/v1/plots", sid=sid3)
    plots_j = json.loads(raw)
    check(
        "GET /api/v1/plots returns saved plot",
        st == 200 and len(plots_j.get("plots", [])) == 1 and plots_j["plots"][0]["id"] == "y_vs_t",
        str(plots_j),
    )

    # Saved plot appears in POST /api/v1/dashboard-data when requested by ref
    st, _, raw = req(
        base, "POST", "/api/v1/dashboard-data",
        json.dumps({"plots": [{"ref": "y_vs_t", "width": 600, "height": 300}], "theme": "light"}),
        sid=sid3,
    )
    dd_plot = json.loads(raw).get("plots", {}).get("y_vs_t", {})
    check(
        "POST /api/v1/dashboard-data resolves saved plot ref from plots.json",
        st == 200 and dd_plot.get("kind") == "integral" and dd_plot.get("y") == ["y"],
        str(dd_plot),
    )

    # Round-trip plots.json through ZIP bundle
    st, _, _ = req(base, "PUT", "/api/v1/files/eescode", json.dumps({"content": throttle_code}), sid=sid3)
    st, _, zip3 = req(base, "GET", "/api/v1/files/bundle", sid=sid3)
    with zipfile.ZipFile(io.BytesIO(zip3)) as zf:
        check("ZIP bundle contains plots.json", "plots.json" in zf.namelist())
    sid4 = secrets.token_hex(16)
    mp_b, mp_c = multipart_zip(zip3, "throttle.zip")
    st, _, _ = req(base, "POST", "/api/v1/files/upload", mp_b, mp_c, sid=sid4)
    st, _, raw = req(base, "GET", "/api/v1/plots", sid=sid4)
    check(
        "ZIP upload restores plots.json",
        st == 200 and [p["id"] for p in json.loads(raw).get("plots", [])] == ["y_vs_t"],
        raw.decode("utf-8", errors="replace"),
    )
    st, _, _ = req(base, "DELETE", "/api/v1/plots/y_vs_t", sid=sid4)
    check("DELETE /api/v1/plots/y_vs_t succeeds", st == 200)
    st, _, raw = req(base, "POST", "/api/v1/dashboards/main/reload", "{}", sid=sid4)
    check("Reload of a model not opened from disk answers 409", st == 409, f"status={st} {raw[:200]}")

    test_bad_input(base)
    test_status_and_snapshots(base)
    test_changed_since_solve(base)
    test_model_change(base)
    test_concurrent_writes(base)


def test_disk_open(binary: Path, repo_root: Path):
    with tempfile.TemporaryDirectory() as tmp:
        folder = Path(tmp) / "model"
        shutil.copytree(repo_root / "examples" / "dashboards", folder,
                        ignore=shutil.ignore_patterns("ice_engine", "orc_r245fa", "tank_charging"))
        check_disk_open(binary, folder)


def check_disk_open(binary: Path, folder: Path):
    port2 = PORT + 1
    base = f"http://127.0.0.1:{port2}"
    proc = subprocess.Popen(
        [str(binary), "--gui", str(port2), "--no-browser", str(folder / "simple_cycle.eescode")],
        stdout=subprocess.DEVNULL,
        stderr=subprocess.DEVNULL,
    )
    try:
        wait_server(base)
        sid = secrets.token_hex(16)
        init_path = get_json(base, "/api/v1/initial-file", sid).get("path", "")
        st, _, _ = req(base, "POST", "/api/v1/files/open", json.dumps({"path": init_path}), sid=sid)
        check("POST /api/v1/files/open succeeds on disk model", st == 200, f"status={st}")
        ds = get_json(base, "/api/v1/dashboards", sid).get("dashboards", [])
        check("Disk-opened model auto-discovers dashboards/main.html", [d["name"] for d in ds] == ["main"], str(ds))
        dd = get_json(base, "/api/v1/diagram/definitions", sid).get("diagrams", [])
        check("Disk-opened model auto-discovers diagrams.json", [d["name"] for d in dd] == ["ph"], str(dd))

        # Reload re-reads one dashboard and the assets; what was only saved in the session stays
        defs = get_json(base, "/api/v1/diagram/definitions", sid)
        defs["diagrams"].append(dict(defs["diagrams"][0], name="mine"))
        req(base, "PUT", "/api/v1/diagram/definitions", json.dumps(defs), sid=sid)
        req(base, "PUT", "/api/v1/plots/p1", json.dumps({"kind": "integral", "x": "t", "y": ["y"]}), sid=sid)
        req(base, "PUT", "/api/v1/dashboards/other", "<p>unsaved</p>", "text/html", sid=sid)
        main_html = folder / "dashboards" / "main.html"
        main_html.write_text("<p>edited on disk</p>", encoding="utf-8")
        (folder / "dashboards" / "assets").mkdir(exist_ok=True)
        (folder / "dashboards" / "assets" / "new.png").write_bytes(b"png")

        req(base, "GET", "/api/v1/dashboards/main?reload=1", sid=sid)
        _, _, raw = req(base, "GET", "/api/v1/dashboards/main", sid=sid)
        check("A GET does not reload from disk", raw != b"<p>edited on disk</p>")
        st, _, raw = req(base, "POST", "/api/v1/dashboards/main/reload", "{}", sid=sid)
        check("POST reload succeeds", st == 200 and json.loads(raw) == {"success": True}, f"{st} {raw[:200]}")
        _, _, raw = req(base, "GET", "/api/v1/dashboards/main", sid=sid)
        check("Reload reads the dashboard from disk", raw == b"<p>edited on disk</p>", str(raw[:100]))
        _, _, raw = req(base, "GET", f"/d/{sid}/assets/new.png")
        check("Reload reads the assets from disk", raw == b"png", str(raw[:100]))
        names = [d["name"] for d in get_json(base, "/api/v1/diagram/definitions", sid)["diagrams"]]
        plots = [p["id"] for p in get_json(base, "/api/v1/plots", sid)["plots"]]
        _, _, other = req(base, "GET", "/api/v1/dashboards/other", sid=sid)
        check("Reload keeps the session's diagrams, plots and other dashboards",
              names == ["ph", "mine"] and plots == ["p1"] and other == b"<p>unsaved</p>",
              f"{names} {plots} {other}")

        main_html.unlink()
        st, _, raw = req(base, "POST", "/api/v1/dashboards/main/reload", "{}", sid=sid)
        check("Reload of a removed file answers 404", st == 404 and b"main.html" in raw, f"{st} {raw[:200]}")

        # An unreadable dashboards/ folder does not stop the model from opening
        if hasattr(os, "geteuid") and os.geteuid() != 0:
            (folder / "dashboards").chmod(0)
            try:
                sid = secrets.token_hex(16)
                st, _, raw = req(base, "POST", "/api/v1/files/open", json.dumps({"path": init_path}), sid=sid)
                check("Model opens beside an unreadable dashboards/ folder", st == 200, f"{st} {raw[:200]}")
            finally:
                (folder / "dashboards").chmod(0o755)
    finally:
        proc.send_signal(signal.SIGTERM)
        try:
            proc.wait(timeout=5)
        except subprocess.TimeoutExpired:
            proc.kill()


def main() -> int:
    repo_root = Path(__file__).resolve().parent.parent
    auto = "--auto" in sys.argv
    if auto:
        binary = find_binary(repo_root)
        base = f"http://127.0.0.1:{PORT}"
        proc = subprocess.Popen(
            [str(binary), "--gui", str(PORT), "--no-browser"],
            stdout=subprocess.DEVNULL,
            stderr=subprocess.DEVNULL,
        )
        try:
            wait_server(base)
            run_tests(base, repo_root)
        finally:
            proc.send_signal(signal.SIGTERM)
            try:
                proc.wait(timeout=5)
            except subprocess.TimeoutExpired:
                proc.kill()
        test_disk_open(binary, repo_root)
    else:
        base = sys.argv[1] if len(sys.argv) > 1 else "http://127.0.0.1:8550"
        run_tests(base, repo_root)

    print(f"\nDashboard API tests: {passed} passed, {failed} failed")
    return 0 if failed == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
