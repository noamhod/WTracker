"""The curated configs in config/ (written by tools/import_legacy_configs.py, with shared profiles,
shared alignment files and per-job overrides) must give, for every run of every job, exactly the map that the
old tracker_lib/config.py gives for that run of the original .txt file (for the seven jobs with `filled_keys`: of the
original file with those keys added, since the old code cannot load it as it is)."""
from __future__ import annotations

import functools
from pathlib import Path

import pytest

from wtracker.config import legacy
from wtracker.config.job import Job, load
from wtracker.config.resolve import DROPPED_KEYS, OPTIONAL_MAP_KEYS
from wtracker.config.schema import SCHEMA

from .test_config_equivalence import LEGACY, NEW_ONLY, _same, old_map

pytestmark = pytest.mark.legacy

CONFIG = Path(__file__).resolve().parents[2] / "config"


# jobs made in wtracker, not imported from an old conf/*.txt, and the test that compares them with the old configs
NATIVE = {"e320_jun2026_HT1500.toml": "test_bdt_vs_old.py", "e320_jun2026_bkg_HT1500.toml": "test_bdt_vs_old.py",
          "e320_jun2026_darkcurrent_HT1500.toml": "test_bdt_vs_old.py", "e320_mc_jun2026_HT1500.toml": "test_bdt_vs_old.py"}


# jobs that departed on purpose from the old config they were imported from: the keys that differ
# the [BEAMQUALITY] windows (read only by `e320 beam-quality`)
BQ = {k.name for k in SCHEMA if k.section == "BEAMQUALITY"}
CHANGED = {   # 22 Dec 2026, the user: all E320 MC generated and reconstructed with the high-chi2/dof alignment
    "e320_mc_feb2025.toml": {"misalignment", "inputfile", "fit_material"},   # + 23 Dec 2026: the FR-4 board, rows 427-511
    "e320_mc_jun2026.toml": {"misalignment", "inputfile", "fit_material"},   # + 23 Dec 2026: the FR-4 board, rows 427-511
    "e320_mc_test.toml": {"misalignment", "inputfile", "fit_material"},   # + 23 Dec 2026: the FR-4 board, rows 427-511
    # 22 Dec 2026: runs 502 and 503 carry the thresholds the old trigger_analyzer.py hard-coded for them (the old
    # config's windows, all off, were never read for Feb 2025); they reproduce the old bad-trigger lists exactly
    "e320_feb2025.toml": set(BQ),
    "e320_feb2025_bkg.toml": set(BQ),
}
# 22 Dec 2026, the user: a constant 5 um hit error (CLUSTER.use_const_clserr_for_algnmnt = 0.005, the default) in every
# job; the old E320 data configs used the cluster resolution (0)
for _job in ("e320_feb2025", "e320_feb2025_bkg", "e320_nov2025", "e320_mar2026", "e320_jun2026", "e320_jun2026_bkg",
             "e320_jun2026_darkcurrent"):
    CHANGED.setdefault(f"{_job}.toml", set()).add("use_const_clserr_for_algnmnt")
# 22 Dec 2026, the user: the ELI profiles leave out the cuts they do not use, with their Btrfly cut-flow stage (the old
# configs had them all, switched off); the window and pipe keys left out are skipped below (OPTIONAL_MAP_KEYS)
for _job in ("eli_beam_sep2026_merged", "eli_cosmics_dec2025_synced_wmatmap_2200MeV"):
    CHANGED.setdefault(f"{_job}.toml", set()).add("cuts")

# 23 Dec 2026, the user: the E320 detector has the FR-4 carrier board under the last chip rows, as found at ELI (rows
# 427-511, fit_material_extra/rows in the E320 data setups); the MC job on the data setup keeps the bare chip
for _job in ("e320_feb2025", "e320_feb2025_bkg", "e320_nov2025", "e320_mar2026", "e320_jun2026", "e320_jun2026_bkg",
             "e320_jun2026_darkcurrent", "e320_jun2026_HT1500", "e320_jun2026_bkg_HT1500",
             "e320_jun2026_darkcurrent_HT1500", "e320_mc_jun2026_HT1500"):
    CHANGED.setdefault(f"{_job}.toml", set()).add("fit_material")

# 24 Dec 2026, the user: no [COMBINE] section. Runs 502/503 and 943-958 carry the strip of the old alignment fitter
# (combine_strip) as their cut_strip_* values, with cut_strip off; the E320 MC analysis window is the old alignment
# window [80, 140] (the old analysis kept everything)
for _job in ("e320_feb2025", "e320_feb2025_bkg", "e320_jun2026"):
    CHANGED.setdefault(f"{_job}.toml", set()).update({"cut_strip_xcenter", "cut_strip_ycenter", "cut_strip_xwidth",
                                                      "cut_strip_ywidth"})
for _job in ("e320_mc_feb2025", "e320_mc_jun2026", "e320_mc_test"):
    CHANGED.setdefault(f"{_job}.toml", set()).update({"cut_chi2dof", "cut_chi2dof_min", "cut_chi2dof_max"})


def _users_job(jp: Path) -> bool:
    """A job the user made in the editor (`wtracker web`: + New job, or saved as a new job): it was not imported from an
    old config, so there is nothing in the old code to compare it with."""
    from wtracker.config import toml_io
    head = [ln for ln in jp.read_text().splitlines()[:6] if ln.startswith("#")]
    return "imported_from" not in toml_io.read(jp)["job"] and any("by `wtracker web`" in ln for ln in head)


def _cases():
    out = []
    for jp in sorted((CONFIG / "jobs").glob("*.toml")):
        if jp.name in NATIVE or _users_job(jp):
            continue
        job = Job.load(jp)
        out += [(jp.name, run) for run in sorted(job.catalog.runs)]
    return out


CASES = _cases()


def test_there_are_curated_jobs():
    assert len({j for j, _ in CASES}) >= 10


def test_every_job_is_imported_or_native():
    """A job either says which old config it was imported from or is listed in NATIVE with the test covering it."""
    from wtracker.config import toml_io
    for jp in sorted((CONFIG / "jobs").glob("*.toml")):
        if _users_job(jp):
            continue
        imported = "imported_from" in toml_io.read(jp)["job"]
        assert imported != (jp.name in NATIVE), f"{jp.name}: imported_from and NATIVE disagree"
        if not imported:
            assert (Path(__file__).parent / NATIVE[jp.name]).exists()


@pytest.mark.parametrize("jobfile,run", CASES, ids=[f"{j}:{r}" for j, r in CASES])
def test_curated_job_matches_old_code(jobfile, run, tmp_path):
    jp = CONFIG / "jobs" / jobfile
    src = Job.load(jp)
    meta = legacy_source(jp)
    j = _meta(jp)
    text = _old_text(meta, tuple(j.get("filled_keys", [])), j.get("filled_from", ""), tuple(j.get("upgraded_keys", [])))
    template, _ = legacy.normalize_live_blocks(text)
    blocks = legacy.find_blocks(template.splitlines(keepends=True))
    per_run = legacy.per_run_text(text, run) if run in blocks else template
    om, oerr = old_map(per_run, tmp_path)
    assert oerr is None, f"the old code cannot load run {run} of {meta}: {oerr}"
    cfg = load(jp, run=run, data_root=None)
    new = dict(cfg.map)
    for k in NEW_ONLY:
        new.pop(k)
    for k in DROPPED_KEYS:   # removed keys (MULTIRUN.runnums)
        om.pop(k, None)
    for k in CHANGED.get(jobfile, ()):
        om.pop(k, None)
        new.pop(k, None)
    for k in OPTIONAL_MAP_KEYS - set(new):   # left out of the job (the old configs had every key)
        om.pop(k, None)
    diffs = _same(om, new)
    assert not diffs, f"{src.name} run {run}:\n" + "\n".join(diffs[:20])


@functools.lru_cache(maxsize=None)
def _old_text(meta: str, filled: tuple, filled_from: str, upgraded: tuple) -> str:
    """The old file; for a job with filled keys, upgraded and with those keys added, as the import did (the old
    code cannot load it as it is)."""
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


def _meta(jp: Path) -> dict:
    from wtracker.config import toml_io
    return toml_io.read(jp)["job"]


def legacy_source(jp: Path) -> str:
    from wtracker.config import toml_io
    return toml_io.read(jp)["job"]["imported_from"]


def legacy_filled(jp: Path) -> list:
    from wtracker.config import toml_io
    return toml_io.read(jp)["job"].get("filled_keys", [])


def test_filled_jobs_say_so():
    """The jobs imported with filled keys list them, and the old code really cannot load those files as they are."""
    import tempfile
    jobs = [jp for jp in sorted((CONFIG / "jobs").glob("*.toml")) if legacy_filled(jp)]
    assert len(jobs) == 2   # e320_mar2026, e320_nov2025 (the other five were removed on 22 Dec 2026)
    for jp in jobs:
        text = (LEGACY / legacy_source(jp)).read_text()
        template, _ = legacy.normalize_live_blocks(text)
        _, err = old_map(template, Path(tempfile.mkdtemp()))
        assert err is not None, jp.name
