# WTracker - written by Noam Tal Hod (noam.hod@weizmann.ac.il)
"""`wtracker web`: the configuration editor in the browser (stdlib http.server, no dependencies).

It listens on 127.0.0.1 only. Every API call must carry the token printed at start-up (it is in the page), and the
Host header must be local: another web page open in the same browser can then neither read nor change the files.
The "run" buttons start only the commands the server itself builds for a job (see runner.py), never a command line
sent by the page. /displays/<job>/ shows the job's event displays (the "open" button of the event displays row; read
only, local Host only like the page): the event list of the runs in ?runs=, and the files of the job's event_displays
folders, nothing else of the output. The "Exit" button of the page stops the server (POST /api/exit), and with it the
commands started from the page, as Ctrl-C in its terminal does.
"""
from __future__ import annotations

import json
import mimetypes
import re
import secrets
import threading
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from importlib import resources
from pathlib import Path
from urllib.parse import parse_qs, quote, unquote, urlparse

from ..alignment import history
from ..config import newjob
from ..config.job import Job, load
from ..errors import ConfigError, WTrackerError
from ..settings import REPO, Settings
from . import api
from .runner import Runner

# raise with every new route: index.html checks it, so a page newer than a running server says "restart"
API_VERSION = 15


class Editor:
    def __init__(self, config_dir: Path, output_root: Path, data_root: Path | None = None):
        self.config_dir = Path(config_dir)
        self.output_root = Path(output_root)
        self.data_root = data_root
        self.token = secrets.token_urlsafe(16)
        self.exit_asked = False             # the page's Exit button stopped the server
        self._display_cache = {}            # the event displays' page info (display.browser.collect)
        try:
            other = self.output_root.resolve() != Settings.load().output_root.resolve()
        except Exception:
            other = True
        self.runner = Runner(REPO, self.output_root, pass_output_root=other)

    def job_path(self, name: str) -> Path:
        p = (self.config_dir / "jobs" / f"{name}.toml").resolve()
        if p.parent != (self.config_dir / "jobs").resolve() or not p.is_file():
            raise WTrackerError(f"no job {name!r}")
        return p

    def view(self, name, run=None, changes=None) -> dict:
        v = api.job_view(self.job_path(name), None if run in (None, "") else int(run), self.config_dir, changes)
        v["commands"] = api.commands(v)
        v["has_outputs"] = (self.output_root / v["job"]).is_dir()
        v["output_dir"] = str(self.output_root / v["job"])
        return v

    def commands(self, name, runs=None, run=None, sets=None, ref=None, adopt=None, cuts=None) -> dict:
        """The command card for the runs of the page's runs field and the --set values of its --set field:
        {"runs", "run_list", "sets", "commands", "error"}. A runs text that does not parse, runs outside the catalog,
        or a --set value the job does not resolve with give the error and no commands. ref: the reference chips of
        the chip alignment; adopt: {"layer", "mode", "name"} of the adopt step (api.adopt_options); cuts: the text of
        the cuts field of the combine step (CUTS.key=value lines, for combine and the alignment fits only).
        "alignment": where the job's alignment comes from (alignment.history.status)."""
        jp = self.job_path(name)
        v = api.job_view(jp, None if run in (None, "") else int(run), self.config_dir)
        try:
            text, run_list = api.select_runs(jp, runs, v["run"])
            items = api.parse_sets(jp, sets, run_list)
            refs = api.parse_ref(v.get("detectors", []), ref)
        except (ConfigError, WTrackerError, ValueError) as e:
            return {"runs": runs, "run_list": [], "sets": [], "commands": [], "error": str(e)}
        status = api.input_status(jp, run_list, self.output_root, items)
        opts = api.adopt_options(jp, self.config_dir, self.output_root, adopt)
        step = {"text": cuts or ""}
        try:
            step["now"] = api.job_cuts_now(jp, run_list[0] if run_list else None, items)
        except (ConfigError, WTrackerError, ValueError):
            pass
        try:
            step["items"] = api.parse_sets(jp, cuts, run_list, base=items, step_cuts=True)
            step["check"] = api.step_cuts_check(jp, run_list, self.output_root, items + step["items"])
        except (ConfigError, WTrackerError, ValueError) as e:
            step["error"] = str(e)
        job = Job.load(jp)
        try:
            align = history.status(job, load(jp, run=v["run"]), self.config_dir)
        except Exception as e:   # the card works without it
            align = {"headline": f"(the alignment history could not be read: {e})", "parts": [], "chain": []}
        try:
            prog = api.progress(jp, run_list, self.output_root, status, opts)
        except Exception:   # the card works without it
            prog = None
        return {"runs": text, "run_list": run_list, "sets": items, "ref": refs, "error": None, "alignment": align,
                "commands": api.commands(v, text, run_list, status, items, refs, opts, step, prog,
                                         api.job_pdfs(jp, self.output_root))}

    def execute(self, name, runs, step, run=None, sets=None, ref=None, adopt=None, cuts=None) -> dict:
        """Start one command of the job's command card, for the runs of the runs field and the --set values."""
        c = self.commands(name, runs, run, sets, ref, adopt, cuts)
        if c["error"]:
            raise WTrackerError(c["error"])
        rows = {x["step"]: x for x in c["commands"]}
        steps = {x["step"]: x["cmd"] for x in c["commands"]}
        steps.update({x["force"]["step"]: x["force"]["cmd"] for x in c["commands"] if "force" in x})
        cmd = steps.get(step)
        if cmd is None:
            raise WTrackerError(f"the job {name} has no step {step!r}")
        if not cmd:
            raise WTrackerError(rows[step].get("error") or rows[step].get("note") or f"the step {step!r} has no command")
        if (step == "adopt alignment" and "--in-place" in cmd) or step == "roll back alignment":
            busy = [t for t in self.runner.tasks.values() if t.job == name and t.status == "running"]
            if busy:
                raise WTrackerError(f"#{busy[0].id} ({busy[0].step}) of this job is still running: this step changes "
                                    "the job's alignment under it. Wait for it or stop it first")
        jp = self.job_path(name)
        own = jp.parent.parent.resolve() != (REPO / "config").resolve()
        one = re.search(r"--run (\S+)", cmd)       # the runs the command takes
        return self.runner.start(name, one.group(1) if one else c["runs"], step, cmd, jp if own else None).view(0)

    def displays_page(self, name: str, runs: str | None) -> str:
        """The event list of the job's runs (the runs field's text: 943,945-951 or all; empty: the job's runs)."""
        from ..config import runspec
        from ..display.browser import collect, index_html
        from ..display.serve import job_folders
        jp = self.job_path(name)
        specs = [runspec.parse(runs)] if runs and runs.strip() else None
        root, folders, title = job_folders(jp, specs, self.output_root)
        return index_html(collect(root, folders, self._display_cache), title)

    def display_file(self, name: str, rel: str) -> Path | None:
        """A file of the job's event_displays folders (a page, plotly.min.js), else None."""
        from ..display.serve import display_file
        self.job_path(name)                      # a job of the config folder
        return display_file(self.output_root / name, rel)

    def output_file(self, rel: str) -> Path | None:
        """A PDF under output_root (the open buttons of the steps), else None: read only, nothing outside it."""
        root = self.output_root.resolve()
        f = (root / rel).resolve()
        if f.suffix.lower() != ".pdf" or not f.is_file() or not f.is_relative_to(root):
            return None
        return f

    def page(self) -> bytes:
        from ..branding import brand
        html = resources.files("wtracker.web").joinpath("index.html").read_text()
        return brand(html.replace("__TOKEN__", self.token)).encode()


def _adopt(q: dict) -> dict:
    """The adopt and rollback steps' fields of a request (alayer, amode, aname; rto: the iteration to roll back to)."""
    return {"layer": q.get("alayer") or None, "mode": q.get("amode") or None, "name": q.get("aname") or "",
            "to": q.get("rto")}


def make_handler(editor: Editor):
    class Handler(BaseHTTPRequestHandler):
        def log_message(self, fmt, *args):  # quiet
            pass

        def _send(self, code, body: bytes, ctype="application/json"):
            self.send_response(code)
            self.send_header("Content-Type", ctype)
            self.send_header("Content-Length", str(len(body)))
            self.send_header("Cache-Control", "no-store")
            self.end_headers()
            self.wfile.write(body)

        def _json(self, code, obj):
            self._send(code, json.dumps(obj).encode())

        def _local(self) -> bool:
            host = (self.headers.get("Host") or "").rsplit(":", 1)[0]
            return host in ("127.0.0.1", "localhost", "[::1]")

        def _authorised(self) -> bool:
            return self._local() and secrets.compare_digest(self.headers.get("X-WTracker-Token", ""), editor.token)

        def _call(self, fn):
            try:
                self._json(200, fn())
            except (ConfigError, WTrackerError, ValueError, KeyError) as e:
                self._json(400, {"error": str(e)})
            except Exception as e:  # report, keep serving
                self._json(500, {"error": f"{type(e).__name__}: {e}"})

        def _displays(self, u):
            """/displays/<job>/ (the event list, ?runs=) and /displays/<job>/<file> (a file of its displays)."""
            name, _, rel = u.path[len("/displays/"):].partition("/")
            name = unquote(name)
            if not _:                             # /displays/<job>: the list's links are relative to the folder
                self.send_response(301)
                self.send_header("Location", f"/displays/{quote(name)}/" + (f"?{u.query}" if u.query else ""))
                self.end_headers()
                return
            try:
                if rel in ("", "index.html"):
                    q = {k: v[0] for k, v in parse_qs(u.query).items()}
                    return self._send(200, editor.displays_page(name, q.get("runs")).encode(), "text/html; charset=utf-8")
                f = editor.display_file(name, unquote(rel))
            except (ConfigError, WTrackerError, ValueError) as e:
                return self._send(404, str(e).encode(), "text/plain; charset=utf-8")
            if f is None:
                return self._send(404, b"not found", "text/plain")
            self._send(200, f.read_bytes(), mimetypes.guess_type(f.name)[0] or "application/octet-stream")

        def do_GET(self):
            u = urlparse(self.path)
            if u.path in ("/", "/index.html"):
                if not self._local():
                    return self._send(403, b"local access only", "text/plain")
                return self._send(200, editor.page(), "text/html; charset=utf-8")
            if u.path.startswith("/displays/"):
                if not self._local():
                    return self._send(403, b"local access only", "text/plain")
                return self._displays(u)
            if u.path.startswith("/files/"):     # the PDFs of the steps (their open buttons), as the event displays
                if not self._local():
                    return self._send(403, b"local access only", "text/plain")
                f = editor.output_file(unquote(u.path[len("/files/"):]))
                if f is None:
                    return self._send(404, b"not found (only the PDFs of the job outputs are served)", "text/plain")
                return self._send(200, f.read_bytes(), "application/pdf")
            if not self._authorised():
                return self._json(403, {"error": "missing or wrong token"})
            q = {k: v[0] for k, v in parse_qs(u.query).items()}
            if u.path == "/api/version":
                return self._json(200, {"api": API_VERSION, "repo": str(REPO)})
            if u.path == "/api/jobs":
                return self._call(lambda: api.list_jobs(editor.config_dir, editor.output_root))
            if u.path == "/api/job":
                return self._call(lambda: editor.view(q["name"], q.get("run")))
            if u.path == "/api/runs":
                return self._call(lambda: api.runs_view(editor.job_path(q["name"]), editor.data_root, editor.output_root))
            if u.path == "/api/suggest":
                return self._call(lambda: {"file": api.suggest_file(editor.job_path(q["name"]), q["run"], editor.data_root)})
            if u.path == "/api/backups":
                return self._call(lambda: api.backups_view(editor.job_path(q["name"])))
            if u.path == "/api/commands":
                return self._call(lambda: editor.commands(q["name"], q.get("runs"), q.get("run"), q.get("sets"),
                                                          q.get("ref"), _adopt(q), q.get("cuts")))
            if u.path == "/api/newjob":
                return self._call(lambda: newjob.options(editor.config_dir))
            if u.path == "/api/tasks":
                return self._call(editor.runner.list)
            if u.path == "/api/task":
                return self._call(lambda: editor.runner.get(q["id"]).view(int(q.get("since", 0))))
            self._json(404, {"error": "not found"})

        def do_POST(self):
            if not self._authorised():
                return self._json(403, {"error": "missing or wrong token"})
            n = int(self.headers.get("Content-Length", 0))
            try:
                body = json.loads(self.rfile.read(n) or b"{}")
            except json.JSONDecodeError:
                return self._json(400, {"error": "bad JSON"})
            path = urlparse(self.path).path
            if path == "/api/preview":
                return self._call(lambda: editor.view(body["name"], body.get("run"), body.get("changes") or {}))
            if path == "/api/save":
                def do():
                    log = []
                    dst = api.save(editor.job_path(body["name"]), body.get("changes") or {}, editor.config_dir,
                                   editor.output_root, new_name=body.get("new_name") or None,
                                   overwrite=bool(body.get("overwrite")), log=log.append)
                    return {"written": str(dst), "job": dst.stem, "log": log}
                return self._call(do)
            if path == "/api/addruns":
                def do():
                    log = []
                    added = api.add_runs(editor.job_path(body["name"]), body.get("runs") or [], editor.data_root, log.append)
                    return {"added": added, "log": log}
                return self._call(do)
            if path == "/api/removeruns":
                def do():
                    log = []
                    gone = api.remove_runs(editor.job_path(body["name"]), body.get("runs") or [],
                                           bool(body.get("from_catalog")), editor.output_root, log.append)
                    return {"removed": gone, "log": log}
                return self._call(do)
            if path == "/api/restore":
                def do():
                    log = []
                    api.restore(editor.job_path(body["name"]), body["which"], body["backup"], log.append)
                    return {"log": log}
                return self._call(do)
            if path == "/api/newjob/check":
                def do():
                    files = newjob.build(editor.config_dir, body.get("spec") or {})
                    newjob.check(editor.config_dir, files)
                    return {"files": files}
                return self._call(do)
            if path == "/api/newjob/create":
                def do():
                    log = []
                    jp = newjob.create(editor.config_dir, body.get("spec") or {}, log.append)
                    return {"job": jp.stem, "log": log}
                return self._call(do)
            if path == "/api/exec":
                return self._call(lambda: editor.execute(body["name"], body.get("runs"), body["step"], body.get("run"),
                                                         body.get("sets"), body.get("ref"), _adopt(body), body.get("cuts")))
            if path == "/api/stop":
                def do():
                    editor.runner.get(body["id"]).stop()
                    return {"ok": True}
                return self._call(do)
            if path == "/api/exit":
                # the page's Exit button. With commands still running it first returns them (the page asks), unless
                # force; then it answers and stops the server from another thread (serve_forever is in the main one)
                running = [t for t in editor.runner.list() if t["status"] == "running"]
                if running and not body.get("force"):
                    return self._json(200, {"stopped": False, "running": running})
                self._json(200, {"stopped": True, "running": running})
                editor.exit_asked = True
                threading.Thread(target=self.server.shutdown, daemon=True).start()
                return
            if path == "/api/forget":
                def do():
                    editor.runner.forget(body["id"])
                    return {"ok": True}
                return self._call(do)
            self._json(404, {"error": "not found"})

    return Handler


def serve(config_dir: Path, output_root: Path, port: int = 8765, log=print, data_root: Path | None = None) -> None:
    editor = Editor(config_dir, output_root, data_root)
    httpd = ThreadingHTTPServer(("127.0.0.1", port), make_handler(editor))
    log(f"the configuration editor: http://127.0.0.1:{port}/   (Ctrl-C or the page's Exit button to stop)")
    log(f"config: {editor.config_dir}   outputs: {editor.output_root}")
    try:
        httpd.serve_forever()
    except KeyboardInterrupt:
        pass
    finally:
        editor.runner.stop_all()     # the commands started from the page end with the server
        httpd.server_close()
        if editor.exit_asked:
            log("stopped from the page (Exit)")
