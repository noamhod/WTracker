# WTracker - written by Noam Tal Hod (noam.hod@weizmann.ac.il)
"""Serve event displays over the local network, to open them in a real browser (port of scripts/serve_displays.py).
The address itself (/) is the event list of browser.py, made afresh on every visit, so displays drawn meanwhile show
up on a reload. Only the display folders are served, nothing else of the output. Needed on a phone too: opening an
.html from Mail or Files shows a preview that does not run JavaScript, so a plotly page comes up blank; the browser
over http works. The configuration editor (`wtracker web`) serves the same page under /displays/<job>/ (its "open"
button): job_folders() and display_file() are shared with it."""
from __future__ import annotations

import http.server
import socket
import socketserver
import urllib.parse
from pathlib import Path

from ..errors import WTrackerError
from .browser import INDEX, collect, index_html


def lan_ip():
    """The address on the local network (not 127.0.0.1): connecting a UDP socket picks the outgoing interface and
    sends no packet."""
    s = socket.socket(socket.AF_INET, socket.SOCK_DGRAM)
    try:
        s.connect(("8.8.8.8", 80))
        ip = s.getsockname()[0]
    except Exception:
        ip = "127.0.0.1"
    finally:
        s.close()
    return ip


def job_folders(job_path: Path, specs, output_root: Path):
    """(root, [event_displays folders], title) of the runs of a job: specs are the --run values (runspec.parse
    results; None or empty: the job's runs); the folders sit below <output_root>/<job>."""
    from ..config import Job, load, runspec
    from ..io.paths import RunPaths
    from ..io.runs import facility_of
    job = Job.load(job_path)
    runs = runspec.select(specs, job)
    out = Path(output_root).expanduser()
    folders = []
    for run in runs:      # the folder is <job>/<run folder>/event_displays: the raw file need not be on this machine
        cfg = load(job.path, run=run)
        folders.append(RunPaths(out, job.name, run, Path(cfg["inputfile"]), facility_of(cfg["inputfile"]),
                                cfg["hfilesufx"]).displays)
    root = out / job.name
    if not root.is_dir():
        raise WTrackerError(f"{root} does not exist: job {job.name} has no output yet (the reconstruction and the "
                            "analysis draw the displays with PLOT.plot_online_evtdisp / plot_offline_evtdisp = true)")
    return root, folders, f"{job.name}, run{'s' if len(runs) > 1 else ''} {runspec.compact(runs)}"


def display_file(root: Path, rel: str) -> Path | None:
    """The file rel below root if it is a file inside an event_displays folder of root (a page, plotly.min.js),
    else None: nothing else of the output is served."""
    root = Path(root).resolve()
    p = (root / rel.lstrip("/")).resolve()
    if p.is_file() and p.is_relative_to(root) and "event_displays" in p.relative_to(root).parts[:-1]:
        return p
    return None


def make_handler(root: Path, folders: list[Path], title: str):
    """The request handler: / is the event list; a file is served only from inside the display folders."""
    cache = {}
    allowed = [f.resolve() for f in folders]

    class Handler(http.server.SimpleHTTPRequestHandler):
        def __init__(self, *a, **k):
            super().__init__(*a, directory=str(root), **k)

        def log_message(self, fmt, *args):
            pass

        def _inside(self) -> bool:
            p = Path(self.translate_path(self.path)).resolve()
            return p.is_file() and any(p.is_relative_to(a) for a in allowed)

        def do_GET(self):
            if urllib.parse.urlsplit(self.path).path in ("/", "/" + INDEX):
                body = index_html(collect(root, folders, cache), title).encode()
                self.send_response(200)
                self.send_header("Content-Type", "text/html; charset=utf-8")
                self.send_header("Content-Length", str(len(body)))
                self.send_header("Cache-Control", "no-store")
                self.end_headers()
                self.wfile.write(body)
                return
            if not self._inside():
                self.send_error(404)
                return
            super().do_GET()

        def do_HEAD(self):
            if not self._inside():
                self.send_error(404)
                return
            super().do_HEAD()

    return Handler


def serve(directory, port=8000, log=print, folders=None, title=""):
    """Serve the displays of the folders (default: directory itself), with paths relative to directory."""
    root = Path(directory)
    if not root.is_dir():
        raise WTrackerError(f"no such directory: {root}")
    folders = [Path(f) for f in (folders or [root])]
    n = len(collect(root, folders))
    ip = lan_ip()
    log(f"serving {n} event display(s) of {title or root}")
    log(f"open in a browser:  http://127.0.0.1:{port}/   (from a phone on the same network: http://{ip}:{port}/)")
    log("the page lists the events (filters on the left) and shows the one clicked; ctrl-C to stop")
    socketserver.ThreadingTCPServer.allow_reuse_address = True
    socketserver.ThreadingTCPServer.daemon_threads = True
    with socketserver.ThreadingTCPServer(("0.0.0.0", port), make_handler(root, folders, title or root.name)) as httpd:
        try:
            httpd.serve_forever()
        except KeyboardInterrupt:
            log("stopped")
