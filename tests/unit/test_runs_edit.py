"""Adding runs to a job and its catalog, and the backups of the files changed in place."""
import shutil
from pathlib import Path

import pytest

from wtracker.config import backup, runs_edit
from wtracker.config.job import Job, load
from wtracker.errors import WTrackerError
from wtracker.web import api

CONFIG = Path(__file__).resolve().parents[2] / "config"
JOB = "eli_beam_sep2026_merged"
RAW = "data/eli_beam_Sep17_2026_merged/runs"


@pytest.fixture
def setup(tmp_path):
    cdir = tmp_path / "config"
    shutil.copytree(CONFIG, cdir, ignore=shutil.ignore_patterns(".backup", "local.toml"))
    data = tmp_path / "data_root"
    (data / RAW).mkdir(parents=True)
    for run in (1270, 1271, 1272, 1273):
        (data / RAW / f"tree_Run{run}.root").touch()
    (data / RAW / "tree_Run1272_noise.root").touch()  # not a raw file of the same form
    (data / RAW / "notes_1274.root").touch()
    return cdir / "jobs" / f"{JOB}.toml", data


def test_new_files_are_found(setup):
    job, data = setup
    assert runs_edit.find_new_runs(job, data) == [{"run": 1272, "file": f"{RAW}/tree_Run1272.root"},
                                                  {"run": 1273, "file": f"{RAW}/tree_Run1273.root"}]
    assert runs_edit.suggest_file(job, 1273, data) == f"{RAW}/tree_Run1273.root"
    assert runs_edit.suggest_file(job, 1280, data) == f"{RAW}/tree_Run1280.root"  # the only number in the name


def test_add_runs_writes_the_catalog_and_the_job_with_backups(setup):
    job, data = setup
    cat = Job.load(job).catalog.path
    before = cat.read_text()
    log = []
    added = runs_edit.add_runs(job, [{"run": 1272}, {"run": 1273, "description": "night run"}], data, log.append)
    assert added == [1272, 1273]
    j = Job.load(job)
    assert j.runs == [1270, 1271, 1272, 1273]
    assert j.catalog.runs[1273].file == f"{RAW}/tree_Run1273.root" and j.catalog.runs[1273].description == "night run"
    assert cat.read_text().startswith(before.rstrip("\n"))  # the old entries untouched, the new ones appended
    assert load(job, run=1273, data_root=data)["inputfile"].endswith("tree_Run1273.root")
    assert len(backup.backups(cat)) == 1 and len(backup.backups(job)) == 1
    assert backup.backups(cat)[0].read_text() == before
    assert runs_edit.find_new_runs(job, data) == []


def test_add_runs_refuses_mistakes_and_changes_nothing(setup):
    job, data = setup
    cat = Job.load(job).catalog.path
    texts = (job.read_text(), cat.read_text())
    with pytest.raises(WTrackerError, match="is run 1273"):
        runs_edit.add_runs(job, [{"run": 1272, "file": f"{RAW}/tree_Run1273.root"}], data)
    with pytest.raises(WTrackerError, match="never changed"):
        runs_edit.add_runs(job, [{"run": 1270, "file": f"{RAW}/tree_Run1271.root"}], data)
    with pytest.raises(WTrackerError, match="in the job already"):
        runs_edit.add_runs(job, [{"run": 1270}], data)
    assert (job.read_text(), cat.read_text()) == texts
    assert backup.backups(job) == [] and backup.backups(cat) == []


def test_a_missing_file_is_a_warning(setup):
    job, data = setup
    log = []
    runs_edit.add_runs(job, [{"run": 1290, "file": f"{RAW}/tree_Run1290.root"}], data, log.append)
    assert any("does not exist" in m for m in log)


def test_restore_puts_back_an_earlier_version(setup):
    job, data = setup
    first = job.read_text()
    runs_edit.add_runs(job, [{"run": 1272}], data)
    assert Job.load(job).runs == [1270, 1271, 1272]
    views = api.backups_view(job)
    assert {v["which"] for v in views} == {"job", "catalog"}
    name = next(v["name"] for v in views if v["which"] == "job")
    api.restore(job, "job", name, log=lambda *a: None)
    assert job.read_text() == first and Job.load(job).runs == [1270, 1271]
    assert len(backup.backups(job)) == 2  # the restore backed up the version it replaced
    with pytest.raises(WTrackerError, match="no backup"):
        api.restore(job, "job", "../../jobs/x.toml", log=lambda *a: None)


def test_remove_runs_from_the_job_then_from_the_catalog(setup, tmp_path):
    """23 Dec 2026, the user: runs can be taken out again. Out of the job's list always; out of the catalog only for a
    run that no job lists and that has no outputs (they were made with its entry)."""
    jp, data = setup
    out = tmp_path / "out"
    runs_edit.add_runs(jp, [{"run": 1272}, {"run": 1273}], data, log=lambda *a: None)
    cat = Job.load(jp).catalog.path
    before = cat.read_text()
    log = []
    assert runs_edit.remove_runs(jp, [1273], output_root=out, log=log.append) == [1273]
    assert Job.load(jp).runs == [1270, 1271, 1272] and 1273 in Job.load(jp).catalog.runs and cat.read_text() == before
    assert "taken out of the job eli_beam_sep2026_merged: runs 1273" in log
    (out / JOB / "run_0000001272").mkdir(parents=True)          # outputs of 1272: its entry stays
    runs_edit.remove_runs(jp, [1272], output_root=out, log=lambda *a: None)
    with pytest.raises(WTrackerError, match="1272 has outputs"):
        runs_edit.remove_runs(jp, [1272], from_catalog=True, output_root=out)
    with pytest.raises(WTrackerError, match="1270 is in the run list of eli_beam_sep2026_merged too"):
        other = jp.parent / "other.toml"
        other.write_text(jp.read_text().replace('name = "eli_beam_sep2026_merged"', 'name = "other"'))
        runs_edit.remove_runs(other, [1270], from_catalog=True, output_root=out)
    other.unlink()
    with pytest.raises(WTrackerError, match="1299 is not in the job"):
        runs_edit.remove_runs(jp, [1299])
    runs_edit.remove_runs(jp, [1273], from_catalog=True, output_root=out, log=lambda *a: None)
    cats = Job.load(jp).catalog
    assert 1273 not in cats.runs and {1270, 1271, 1272} <= set(cats.runs) and "[runs.1273]" not in cat.read_text()
    assert any(b.name.startswith(cat.stem) for b in backup.backups(cat))        # backed up first
    v = api.runs_view(jp, data, out)
    assert {r["run"]: (r["in_job"], r["other_jobs"], bool(r["outputs"])) for r in v["runs"]}[1272] == (False, [], True)
