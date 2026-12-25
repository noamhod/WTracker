"""Running the old code (the code before WTracker, at legacy_root of local.toml) from the tests.

- old_text(jobfile, run): the old .txt config text of one run of a curated job, exactly as test_curated_configs
  checks it (so the old and the new configuration maps are identical);
- use_old_config(text, tmpdir): initialize the old Config singleton with it, so the old tracker_lib functions
  (which call config.Config().map inside) run with that configuration;
- old(module): an old tracker_lib module.
PyROOT is put on sys.path when it can be found (the old modules import ROOT at the top).
"""
from __future__ import annotations

import contextlib
import functools
import importlib
import io
import shutil
import subprocess
import sys
from pathlib import Path

from wtracker.config import legacy, toml_io
from wtracker.settings import Settings

LEGACY = Settings.load().legacy_root or Path("/nonexistent-legacy-root")  # local.toml legacy_root or WTRACKER_LEGACY_ROOT
CONFIG = Path(__file__).resolve().parents[2] / "config"


def have_legacy() -> bool:
    return (LEGACY / "tracker_lib" / "config.py").exists()


def ensure_root() -> bool:
    """Make `import ROOT` work if ROOT is installed (thisroot.sh not needed)."""
    try:
        importlib.import_module("ROOT")
        return True
    except ImportError:
        pass
    cands = []
    rc = shutil.which("root-config")
    if rc:
        cands.append(subprocess.run([rc, "--libdir"], capture_output=True, text=True).stdout.strip())
    cands += sorted(str(p) for p in Path("/opt/homebrew/Cellar/root").glob("*/lib/root"))[::-1]
    for c in cands:
        if c and (Path(c) / "ROOT").exists():
            sys.path.insert(0, c)
            try:
                importlib.import_module("ROOT")
                return True
            except ImportError:
                sys.path.remove(c)
    return False


def job_meta(jobfile) -> dict:
    return toml_io.read(CONFIG / "jobs" / jobfile)["job"]


@functools.lru_cache(maxsize=None)
def _source_text(meta: str, filled: tuple, filled_from: str, upgraded: tuple) -> str:
    text = (LEGACY / meta).read_text()
    if upgraded:
        text, done = legacy.upgrade_old_formats(text)
        assert tuple(done) == upgraded
    if filled:
        assert set(filled) == set(legacy.missing_pre_keys(text))
        values = None
        if filled_from != "PRE_KEY_VALUES":
            values = legacy.reference_values((LEGACY / filled_from).read_text(), list(filled))
        text = legacy.filled_template(text, list(filled), values)
    return text


def source_text(jobfile) -> str:
    """The old file a curated job was imported from (with the keys the import filled or upgraded)."""
    j = job_meta(jobfile)
    return _source_text(j["imported_from"], tuple(j.get("filled_keys", [])),
                        j.get("filled_from", ""), tuple(j.get("upgraded_keys", [])))


# the jobs made in wtracker (no imported_from): the old config each of their runs equals (the dark-current study's;
# tests/legacy/test_bdt_vs_old.py checks that they do)
NATIVE_SOURCES = {
    "e320_jun2026_HT1500.toml": {943: "dkstudy/conf/HT1500c_943.txt"},
    "e320_jun2026_bkg_HT1500.toml": {r: f"dkstudy/conf/BKG1500_{r}.txt" for r in (934, 936, 937, 938, 939)},
    "e320_jun2026_darkcurrent_HT1500.toml": {940: "dkstudy/conf/HT1500_940.txt"},
    "e320_mc_jun2026_HT1500.toml": {60: "dkstudy/conf/MC943v5.txt", 51: "dkstudy/conf/MCBoff.txt", 52: "dkstudy/conf/MCBon.txt"},
}


# the hit errors of the fit: the jobs use the default constant 5 um (the user, 22 Dec 2026), the old E320 configs used
# the cluster resolution (0); the old code is run with the job's values, so the comparisons check what the jobs do
HIT_ERROR_KEYS = ("use_const_clserr_for_algnmnt", "use_large_clserr_for_algnmnt")
# the strip at the dipole exit: runs 502/503 and 943-958 carry the old alignment fitter's strip (combine_strip) as
# their cut_strip_* values since 24 Dec 2026 (the user; cut_strip off); the old code is run with the job's values
STRIP_KEYS = ("cut_strip_xcenter", "cut_strip_ycenter", "cut_strip_xwidth", "cut_strip_ywidth")


def left_out_sets(text: str, cfg) -> list:
    """--set items with the old config's values of the optional keys a job leaves out (the window, the pipe, the
    parameters of the cuts it does not use; the old configs had them all): with them the new code computes what the
    old one does, which the comparisons need. The cut-flow stages a job leaves out are compared apart."""
    from wtracker.config import legacy, toml_io
    from wtracker.config.resolve import MAP_NAMES, OPTIONAL_MAP_KEYS
    old = legacy._typed(legacy.LegacyIni(text), [], "old")
    return [f"{s}.{n}={toml_io.value(v)}" for (s, n), v in old.items()
            if MAP_NAMES.get(n, n) in OPTIONAL_MAP_KEYS and MAP_NAMES.get(n, n) not in cfg.map]


def old_text(jobfile, run) -> str:
    """The old per-run config text of one run of a curated job (run None: its first)."""
    if jobfile in NATIVE_SOURCES:
        runs = NATIVE_SOURCES[jobfile]
        return (LEGACY / runs[run if run in runs else next(iter(runs))]).read_text()
    text = source_text(jobfile)
    template, _ = legacy.normalize_live_blocks(text)
    blocks = legacy.find_blocks(template.splitlines(keepends=True))
    return legacy.per_run_text(text, run) if run in blocks else template


def old(module: str):
    """tracker_lib.<module> of the old code."""
    if str(LEGACY) not in sys.path:
        sys.path.insert(0, str(LEGACY))
    sys.dont_write_bytecode = True  # never write into the old repository
    return importlib.import_module(f"tracker_lib.{module}")


def use_old_config(text: str, tmpdir) -> dict:
    """Initialize the old Config singleton with this text; returns its map."""
    cfgmod = old("config")
    p = Path(tmpdir) / "old_config.txt"
    p.write_text(text)
    cfgmod.Config._instance = None
    with contextlib.redirect_stdout(io.StringIO()):
        c = cfgmod.Config(str(p), False)
    return c.map
