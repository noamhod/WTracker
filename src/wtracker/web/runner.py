# WTracker - written by Noam Tal Hod (noam.hod@weizmann.ac.il)
"""The "run" buttons of `wtracker web`: start the commands of a job's command card and keep their output for the page.

Only the commands that api.commands() builds for a job can be started: the page sends the job, the run and the step,
never a command line. A command runs without a shell, in the repository folder (as if pasted into a terminal there),
in its own process group, so that Stop also ends the workers it started. Its output is kept for the page (the last
MAXLINES lines) and written in full to <output_root>/logs/web/<job>_<step>_<date>_<time>.log. Stopping the server
stops the commands it started. When the server was given another output folder than local.toml's, the commands get
it too (--output-root), so that they write where the page looks.
"""
from __future__ import annotations

import itertools
import os
import re
import shlex
import signal
import subprocess
import sys
import threading
import time
from pathlib import Path

from ..errors import WTrackerError

MAXLINES = 20000          # lines kept in memory per command (the log file has all of them)
KILL_AFTER = 5.           # seconds from SIGTERM to SIGKILL when stopping


def _program() -> list[str]:
    """How to start the CLI: the wtracker script of this Python's environment, else this Python."""
    exe = Path(sys.executable).parent / "wtracker"
    if exe.is_file() and os.access(exe, os.X_OK):
        return [str(exe)]
    return [sys.executable, "-c", "import sys; from wtracker.cli import main; sys.exit(main())"]


def argvs(cmd: str) -> list[list[str]]:
    """The command line(s) of one step: 'a && b' runs a, then b if a succeeded. Every part must be a wtracker command.
    Split as a shell would (a quoted value may hold && or spaces), but nothing runs through a shell."""
    lx = shlex.shlex(cmd, posix=True, punctuation_chars=True)
    lx.whitespace_split = True
    out, part = [], []
    for tok in list(lx) + ["&&"]:
        if tok != "&&":
            part.append(tok)
            continue
        if not part or part[0] != "wtracker":
            raise WTrackerError(f"not a wtracker command: {shlex.join(part)!r}")
        out.append(part)
        part = []
    return out


def _squash(s: str) -> str:
    """What a terminal shows of a line rewritten with \\r (progress counters): the text after the last \\r."""
    return s.rstrip("\r").rsplit("\r", 1)[-1]


class Task:
    def __init__(self, tid: int, job: str, run, step: str, cmd: str, argv: list, log_path: Path, cwd: Path):
        self.id, self.job, self.run, self.step, self.cmd = tid, job, run, step, cmd
        self.argv, self.log_path, self.cwd = argv, log_path, cwd
        self.lines: list[str] = []
        self.dropped = 0            # lines no longer kept in memory (the first ones)
        self.partial = ""           # the line being written (a progress line rewritten with \r stays here)
        self.status = "running"     # running | done | failed | stopped
        self.exit = None
        self.t0, self.t1 = time.time(), None
        self.proc: subprocess.Popen | None = None
        self.stop_asked = False
        self.lock = threading.Lock()
        self._log = None

    # ------------------------------------------------------------------ output
    def _emit(self, line: str):
        self.lines.append(line)
        if len(self.lines) > MAXLINES:
            n = len(self.lines) - MAXLINES
            del self.lines[:n]
            self.dropped += n

    def feed(self, text: str):
        if self._log:
            self._log.write(text)
            self._log.flush()
        with self.lock:
            parts = (self.partial + text).split("\n")
            for p in parts[:-1]:
                self._emit(_squash(p))
            last = parts[-1]          # kept raw: a \r at its end means the next text overwrites it
            self.partial = _squash(last) + ("\r" if last.endswith("\r") else "")

    def view(self, since: int = 0, lines: bool = True) -> dict:
        with self.lock:
            v = {"id": self.id, "job": self.job, "run": self.run, "step": self.step, "cmd": self.cmd,
                 "status": self.status, "exit": self.exit, "log": str(self.log_path),
                 "seconds": round((self.t1 or time.time()) - self.t0, 1), "next": self.dropped + len(self.lines),
                 "started": time.strftime("%Y-%m-%d %H:%M", time.localtime(self.t0))}
            if lines:
                v["lines"] = self.lines[max(since - self.dropped, 0):]
                v["skipped"] = max(self.dropped - since, 0)
                v["partial"] = _squash(self.partial)
            return v

    # ------------------------------------------------------------------ running
    def execute(self, env: dict):
        rc = 0
        try:
            self.log_path.parent.mkdir(parents=True, exist_ok=True)
            self._log = open(self.log_path, "w")
            for a in self.argv:
                if self.stop_asked:
                    break
                self.feed(f"$ {shlex.join(a)}\n")
                full = _program() + a[1:]
                self.proc = subprocess.Popen(full, cwd=self.cwd, env=env, stdin=subprocess.DEVNULL,
                                             stdout=subprocess.PIPE, stderr=subprocess.STDOUT, start_new_session=True)
                fd = self.proc.stdout.fileno()
                while True:
                    chunk = os.read(fd, 65536)
                    if not chunk:
                        break
                    self.feed(chunk.decode("utf-8", errors="replace"))
                rc = self.proc.wait()
                self.proc.stdout.close()
                if rc != 0:
                    break
        except Exception as e:  # report it in the output, keep the server alive
            self.feed(f"\n[wtracker web] could not run the command: {type(e).__name__}: {e}\n")
            rc = -1
        finally:
            with self.lock:
                if _squash(self.partial):
                    self._emit(_squash(self.partial))
                    self.partial = ""
                self.exit = rc
                self.status = "stopped" if self.stop_asked else ("done" if rc == 0 else "failed")
                self.t1 = time.time()
            if self._log:
                self._log.write(f"\n[wtracker web] {self.status}, exit code {rc}, {self.t1 - self.t0:.1f} s\n")
                self._log.close()
                self._log = None

    def stop(self):
        """SIGTERM to the process group of the running command, SIGKILL after KILL_AFTER seconds."""
        self.stop_asked = True
        p = self.proc
        if p is None or p.poll() is not None:
            return
        try:
            os.killpg(p.pid, signal.SIGTERM)
        except (ProcessLookupError, PermissionError):
            return

        def kill():
            if p.poll() is None:
                try:
                    os.killpg(p.pid, signal.SIGKILL)
                except (ProcessLookupError, PermissionError):
                    pass
        threading.Timer(KILL_AFTER, kill).start()


class Runner:
    def __init__(self, repo: Path, output_root: Path, pass_output_root: bool = False):
        """pass_output_root: the server shows another output folder than local.toml's, so every command gets
        --output-root (all the commands of the card take it)."""
        self.repo, self.output_root, self.pass_output_root = Path(repo), Path(output_root), pass_output_root
        self.tasks: dict[int, Task] = {}
        self._ids = itertools.count(1)
        self.lock = threading.Lock()

    def start(self, job: str, run, step: str, cmd: str, job_path: Path | None = None) -> Task:
        a = argvs(cmd)
        if job_path is not None:      # a config folder other than the repository's: give the job file itself
            a = [[str(job_path) if x == job else x for x in part] for part in a]
        if self.pass_output_root:
            a = [part + ["--output-root", str(self.output_root)] for part in a]
        with self.lock:
            for t in self.tasks.values():
                if t.status == "running" and t.cmd == cmd:
                    raise WTrackerError(f"this command is already running (#{t.id}): stop it first")
            tid = next(self._ids)
            stamp = time.strftime("%Y%m%d_%H%M%S")
            slug = re.sub(r"[^A-Za-z0-9]+", "_", step).strip("_")
            log = self.output_root / "logs" / "web" / f"{job}_{slug}_{stamp}_{tid}.log"
            t = Task(tid, job, run, step, cmd, a, log, self.repo)
            self.tasks[tid] = t
        env = dict(os.environ, PYTHONUNBUFFERED="1", MPLBACKEND="Agg")
        threading.Thread(target=t.execute, args=(env,), daemon=True, name=f"wtracker-web-task-{tid}").start()
        return t

    def get(self, tid) -> Task:
        t = self.tasks.get(int(tid))
        if t is None:
            raise WTrackerError(f"no command #{tid}")
        return t

    def list(self) -> list[dict]:
        return [t.view(lines=False) for t in sorted(self.tasks.values(), key=lambda t: t.id)]

    def forget(self, tid) -> None:
        t = self.get(tid)
        if t.status == "running":
            raise WTrackerError(f"#{tid} is still running: stop it first")
        with self.lock:
            del self.tasks[t.id]

    def stop_all(self) -> None:
        for t in list(self.tasks.values()):
            if t.status == "running":
                t.stop()
