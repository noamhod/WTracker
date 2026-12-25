# WTracker - written by Noam Tal Hod (noam.hod@weizmann.ac.il)
"""The runs of a command: ``--run 1,2,4-8,11-15,20,21`` or ``--run all``.

A run list is comma-separated; ``A-B`` is every run from A to B (both included). ``all`` is the job's run list (the
``runs`` of its ``[job]`` table), which is also what a command runs on without ``--run``. ``--run`` may be repeated
(``--run 1-3 --run 7``); the runs keep the order given, each once.
"""
from __future__ import annotations

import re

from ..errors import ConfigError

ALL = "all"


def parse(text: str, allow_all: bool = True) -> list[int] | str:
    """'1,2,4-8' -> [1, 2, 4, 5, 6, 7, 8]; 'all' -> ALL. Spaces are ignored. ValueError for anything else."""
    t = re.sub(r"\s+", "", text)
    if t.lower() == ALL:
        if not allow_all:
            raise ValueError("'all' is not possible here: give run numbers")
        return ALL
    if not t:
        raise ValueError("no runs given")
    runs = []
    for item in t.split(","):
        m = re.fullmatch(r"(\d+)(?:-(\d+))?", item)
        if not m:
            raise ValueError(f"{item!r} is not a run number or a range like 4-8 (runs: e.g. 1,2,4-8 or all)")
        lo = int(m.group(1))
        hi = int(m.group(2)) if m.group(2) else lo
        if hi < lo:
            raise ValueError(f"{item}: a range goes up, {hi}-{lo}")
        runs += range(lo, hi + 1)
    return runs


def compact(runs) -> str:
    """[1, 2, 4, 5, 6, 7, 8, 20] -> '1,2,4-8,20' (the order kept; consecutive runs as a range)."""
    out, i, runs = [], 0, list(runs)
    while i < len(runs):
        j = i
        while j + 1 < len(runs) and runs[j + 1] == runs[j] + 1:
            j += 1
        out.append(str(runs[i]) if j == i else f"{runs[i]},{runs[j]}" if j == i + 1 else f"{runs[i]}-{runs[j]}")
        i = j + 1
    return ",".join(out)


def select(specs, job) -> list[int]:
    """The runs asked for by the --run values (each a parse() result; None or empty: the job's runs), in the order
    given and each once. Every run must be in the job's catalog: they are all checked before anything runs."""
    specs = list(specs or [])
    if not specs or ALL in specs:
        if specs and len(specs) > 1:
            raise ConfigError("--run all goes alone")
        if not job.runs:
            raise ConfigError(f"job {job.name} has no run list ([job] runs): give --run, e.g. --run 1,2,4-8")
        runs = list(job.runs)
    else:
        runs = list(dict.fromkeys(r for s in specs for r in s))
    known = job.catalog.runs if job.catalog else {}
    missing = [r for r in runs if r not in known]
    if missing:
        have = compact(sorted(known)) if known else "none"
        raise ConfigError(f"run{'s' if len(missing) > 1 else ''} {compact(missing)} "
                          f"{'are' if len(missing) > 1 else 'is'} not in the catalog of job {job.name} "
                          f"(its runs: {have}; add new ones with `wtracker runs add`)")
    return runs
