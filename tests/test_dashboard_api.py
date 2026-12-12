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
import secrets
import signal
import subprocess
import sys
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
        st == 200 and "Show COP and ph" in pr_txt and "<cs-stage>" in pr_txt and "`COP`" in pr_txt and 'ref="ph"' in pr_txt and "```ees" in pr_txt,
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


def test_disk_open(binary: Path, repo_root: Path):
    model = repo_root / "examples" / "dashboards" / "simple_cycle.eescode"
    port2 = PORT + 1
    base = f"http://127.0.0.1:{port2}"
    proc = subprocess.Popen(
        [str(binary), "--gui", str(port2), "--no-browser", str(model)],
        stdout=subprocess.DEVNULL,
        stderr=subprocess.DEVNULL,
    )
    try:
        wait_server(base)
        sid = secrets.token_hex(16)
        st, _, raw = req(base, "GET", "/api/v1/initial-file", sid=sid)
        init_path = json.loads(raw).get("path", "")
        st, _, _ = req(base, "POST", "/api/v1/files/open", json.dumps({"path": init_path}), sid=sid)
        check("POST /api/v1/files/open succeeds on disk model", st == 200, f"status={st}")
        st, _, raw = req(base, "GET", "/api/v1/dashboards", sid=sid)
        ds = json.loads(raw).get("dashboards", [])
        check("Disk-opened model auto-discovers dashboards/main.html", [d["name"] for d in ds] == ["main"], str(ds))
        st, _, raw = req(base, "GET", "/api/v1/diagram/definitions", sid=sid)
        dd = json.loads(raw).get("diagrams", [])
        check("Disk-opened model auto-discovers diagrams.json", [d["name"] for d in dd] == ["ph"], str(dd))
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
