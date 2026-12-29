"""The new configuration must reproduce the old one exactly.

For every config file of the old code (conf/, dkstudy/conf/, the notes' analysis configs):
  * "block" cases: every run block. The old tracker_lib/config.py reads the per-run text as
    scripts/submit_multirun.py writes it (legacy.per_run_text: a block left live by hand is re-commented first,
    and live lines that the block redefines are commented, so the block wins);
  * "asis" cases: the file exactly as it is, against the run that is live in it;
  * the new code imports the ORIGINAL file into layers + catalog + job and loads that run;
  * the two maps must be identical (the new map has only the facility and its properties and the algn_* cuts on top; the
    alignment window chi2dofalgnrange is the analysis window cut_chi2dof since 24 Dec 2026),
    and a config the old code rejects must be rejected by the new code too.
"""
from __future__ import annotations

import configparser
import contextlib
import functools
import importlib.util
import io
import math
import re
from pathlib import Path

import pytest

from wtracker.config.resolve import DROPPED_KEYS, NEW_KEYS
from wtracker.config import legacy
from wtracker.config.job import load
from wtracker.errors import ConfigError
from wtracker.settings import Settings

pytestmark = pytest.mark.legacy

LEGACY = Settings.load().legacy_root or Path("/nonexistent-legacy-root")  # local.toml legacy_root or WTRACKER_LEGACY_ROOT
if not (LEGACY / "tracker_lib" / "config.py").exists():
    pytest.skip(f"the old code not found at {LEGACY} (set legacy_root in local.toml)", allow_module_level=True)

NEW_ONLY = set(NEW_KEYS)


def _old_config_module():
    import sys
    sys.dont_write_bytecode = True  # never write into the old repository
    spec = importlib.util.spec_from_file_location("old_tracker_config", LEGACY / "tracker_lib" / "config.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


OLD = _old_config_module()


def _config_files():
    pats = ["conf/*.txt", "dkstudy/conf/*.txt", "notes/eli_cosmics_pulls_chi2/analysis/**/*.txt"]
    files = []
    for p in pats:
        for f in sorted(LEGACY.glob(p)):
            s = str(f)
            if "/log_" in s or "snapshot" in s or "DetectorEvent" in s or "/data/" in s:
                continue
            if "[RUN]" in f.read_text(errors="ignore"):
                files.append(f)
    return files


def _live_run(text: str):
    """The run that is live in the file as it is (a live block, or a live inputfile outside the blocks)."""
    template, live = legacy.normalize_live_blocks(text)
    if live:
        return live[0] if len(live) == 1 else None
    m = re.search(r"^inputfile\s*=\s*(\S+)", template, re.M)
    if not m:
        return None
    per_shot = re.search(r"^is_file_per_shot\s*=\s*1", template, re.M) is not None
    run = legacy.run_from_file(m.group(1), per_shot)
    return None if run in legacy.find_blocks(template.splitlines(keepends=True)) else run


def _cases():
    out = []
    for f in _config_files():
        text = f.read_text()
        rel = str(f.relative_to(LEGACY))
        template, _ = legacy.normalize_live_blocks(text)
        out += [(rel, run, "block") for run in legacy.find_blocks(template.splitlines(keepends=True))]
        live = _live_run(text)
        if live is not None:
            out.append((rel, live, "asis"))
    return out


CASES = _cases()


def old_map(text: str, tmp_path: Path):
    """The old Config on this text: (map, None) or (None, error)."""
    p = tmp_path / "old.txt"
    p.write_text(text)
    OLD.Config._instance = None
    buf = io.StringIO()
    try:
        with contextlib.redirect_stdout(buf):
            c = OLD.Config(str(p), False)
        return c.map, None
    except SystemExit as e:
        return None, ("exit", str(e.code))
    except configparser.Error as e:
        return None, ("parser", str(e))
    except Exception as e:  # KeyError for a missing key, ValueError for a bad value, ...
        return None, (type(e).__name__, str(e))


@functools.lru_cache(maxsize=None)
def imported_job(rel: str, root: str):
    """Import the original file once; returns the job path (or the import error)."""
    text = (LEGACY / rel).read_text()
    try:
        imp = legacy.import_text(text, rel)
    except Exception as e:
        return None, e
    name = re.sub(r"[^A-Za-z0-9_]+", "_", rel)
    return legacy.write_imported(imp, Path(root) / name, "job"), None


def _same(a, b, path="") -> list:
    """Exact deep comparison; returns the differences."""
    if isinstance(a, dict) and isinstance(b, dict):
        diffs = []
        if set(a) != set(b):
            diffs.append(f"{path}: keys differ: only old {sorted(map(str, set(a) - set(b)))}, only new {sorted(map(str, set(b) - set(a)))}")
        for k in set(a) & set(b):
            diffs += _same(a[k], b[k], f"{path}.{k}")
        return diffs
    if isinstance(a, (list, tuple)) and isinstance(b, (list, tuple)):
        if type(a) is not type(b) or len(a) != len(b):
            return [f"{path}: {a!r} != {b!r}"]
        return [d for x, y, i in zip(a, b, range(len(a))) for d in _same(x, y, f"{path}[{i}]")]
    if isinstance(a, float) and isinstance(b, float) and math.isnan(a) and math.isnan(b):
        return []
    if type(a) is not type(b) or a != b:
        return [f"{path}: old {a!r} ({type(a).__name__}) != new {b!r} ({type(b).__name__})"]
    return []


@pytest.fixture(scope="module")
def import_root(tmp_path_factory):
    return str(tmp_path_factory.mktemp("imported"))


@pytest.mark.parametrize("rel,run,mode", CASES, ids=[f"{r}:{n}:{m}" for r, n, m in CASES])
def test_same_map(rel, run, mode, tmp_path, import_root):
    text = (LEGACY / rel).read_text()
    per_run = legacy.per_run_text(text, run) if mode == "block" else text
    om, oerr = old_map(per_run, tmp_path)
    if oerr is not None and oerr[0] == "parser":
        pytest.skip(f"the old code cannot parse this run either: {oerr[1][:80]}")
    job, ierr = imported_job(rel, import_root)
    if job is None:
        assert oerr is not None, f"the old code loads it but the import fails: {ierr!r}"
        return
    try:
        cfg = load(job, run=run, data_root=None)
        nerr = None
    except ConfigError as e:
        cfg, nerr = None, e
    if oerr is not None:
        assert nerr is not None, f"the old code rejects it ({oerr}) but the new one loads it"
        return
    assert nerr is None, f"the old code loads it but the new one rejects it: {nerr}"
    new = dict(cfg.map)
    assert NEW_ONLY <= set(new)
    for k in NEW_ONLY:
        new.pop(k)
    om = {k: v for k, v in om.items() if k not in DROPPED_KEYS}   # removed keys (MULTIRUN.runnums)
    # since 24 Dec 2026 (the user) the alignment window is the analysis window: ALIGNMENT.chi2dofalgnrange is gone,
    # a narrower window for combine and the fits is a --set of CUTS.cut_chi2dof for that step
    if "cut_chi2dof" in om and "chi2dofalgnrange" in om:
        lo, hi = om["cut_chi2dof"]
        om.update(chi2dofalgnrange=[lo, hi], chi2dofalgn_min=lo, chi2dofalgn_max=hi)
    diffs = _same(om, new)
    assert not diffs, "\n".join(diffs[:20])
