"""Local studio server (standard library only).

    sic-pvt studio [--port 8765]

Serves the studio (studio/dist/SiC_Growth_Studio.html) and exposes the Python backend:

    GET  /api/info                    → version, materials, example furnaces
    POST /api/import_dxf  {dxf, name} → new spec + regions
    POST /api/check       {spec}      → problems + region table
    POST /api/steady      {spec, T_set_C, pressure_pa}
    POST /api/run         {spec, recipe?, options?} → {job}
    GET  /api/job/<id>                → {progress, done, result?, error?}

The studio detects the server and switches its "Engine" from the in-browser model to Python.
"""

from __future__ import annotations

import json
import threading
import traceback
import uuid
import webbrowser
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path

from . import api

ROOT = Path(__file__).resolve().parents[3]
STUDIO = ROOT / "studio" / "dist" / "SiC_Growth_Studio.html"
JOBS: dict[str, dict] = {}


def _examples() -> list[dict]:
    out = []
    for base in (ROOT / "furnaces" / "examples", ROOT / "furnaces" / "private"):
        if not base.exists():
            continue
        for p in sorted(base.glob("*/furnace.json")):
            out.append({"name": json.loads(p.read_text()).get("name", p.parent.name), "path": str(p.relative_to(ROOT))})
    return out


class Handler(BaseHTTPRequestHandler):
    def log_message(self, fmt, *args):  # quieter
        pass

    def _send(self, code, payload, ctype="application/json"):
        body = payload if isinstance(payload, bytes) else json.dumps(payload, default=float).encode()
        self.send_response(code)
        self.send_header("Content-Type", ctype)
        self.send_header("Content-Length", str(len(body)))
        self.send_header("Cache-Control", "no-store")
        self.end_headers()
        self.wfile.write(body)

    def do_GET(self):
        if self.path in ("/", "/index.html"):
            if not STUDIO.exists():
                return self._send(500, b"studio not built: run python scripts/build_studio.py", "text/plain")
            return self._send(200, STUDIO.read_bytes(), "text/html; charset=utf-8")
        if self.path == "/api/info":
            return self._send(200, {"engine": "python", "materials": api.materials_catalogue(), "examples": _examples()})
        if self.path.startswith("/api/job/"):
            job = JOBS.get(self.path.rsplit("/", 1)[-1])
            if not job:
                return self._send(404, {"error": "no such job"})
            return self._send(200, {k: v for k, v in job.items() if k != "thread"})
        if self.path.startswith("/furnaces/") and self.path.endswith((".json", ".dxf")):
            p = (ROOT / self.path.lstrip("/")).resolve()
            if ROOT in p.parents and p.exists():
                return self._send(200, p.read_bytes(), "application/json" if p.suffix == ".json" else "text/plain")
        return self._send(404, {"error": "not found"})

    def do_POST(self):
        n = int(self.headers.get("Content-Length", 0))
        try:
            req = json.loads(self.rfile.read(n) or b"{}")
            if self.path == "/api/import_dxf":
                return self._send(200, api.import_dxf(req["dxf"], req.get("name", "imported furnace"), req.get("axis_x_mm", 0.0)))
            if self.path == "/api/check":
                return self._send(200, api.check(req["spec"]))
            if self.path == "/api/steady":
                return self._send(200, api.steady(req["spec"], float(req["T_set_C"]), float(req["pressure_pa"])))
            if self.path == "/api/run":
                jid = uuid.uuid4().hex[:10]
                job = {"progress": 0.0, "done": False, "result": None, "error": None, "last": None}
                JOBS[jid] = job

                def work():
                    try:
                        def prog(f, row):
                            job["progress"] = f
                            job["last"] = row
                        job["result"] = api.run(req["spec"], req.get("recipe"), progress=prog, **(req.get("options") or {}))
                    except Exception as exc:  # report to the client
                        job["error"] = f"{exc}\n{traceback.format_exc()}"
                    job["done"] = True
                threading.Thread(target=work, daemon=True).start()
                return self._send(200, {"job": jid})
        except Exception as exc:
            return self._send(400, {"error": str(exc), "trace": traceback.format_exc()})
        return self._send(404, {"error": "not found"})


def serve(port: int = 8765, open_browser: bool = True):
    httpd = ThreadingHTTPServer(("127.0.0.1", port), Handler)
    url = f"http://127.0.0.1:{port}/"
    print(f"SiC Growth Studio on {url}  (Ctrl+C to stop)")
    if open_browser:
        threading.Timer(0.6, lambda: webbrowser.open(url)).start()
    try:
        httpd.serve_forever()
    except KeyboardInterrupt:
        pass
