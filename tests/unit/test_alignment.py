"""The pieces of the alignment fits (the whole fits are compared with the old code in tests/legacy/test_alignment_vs_old.py)."""
import math
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

from wtracker.errors import WTrackerError
from wtracker.io.rootenv import import_root

try:
    import_root()
except WTrackerError:
    pytest.skip("PyROOT not found", allow_module_level=True)

from wtracker.analysis.combine import butterfly_cut  # noqa: E402
from wtracker.alignment.chips_fit import axes_blocks, fit1, init_params  # noqa: E402
from wtracker.alignment.fast import EPS, TrackBatch, tilt_about  # noqa: E402
from wtracker.alignment.staves import angles_of, compose  # noqa: E402
from wtracker.config import load  # noqa: E402
from wtracker.config.resolve import stave_rotation  # noqa: E402
from wtracker.fitting.covariance import build_covariance_matrix_structure  # noqa: E402
from wtracker.fitting.material import Material  # noqa: E402
from wtracker.geometry import Geometry  # noqa: E402


def test_axes_blocks_in_the_fixed_order():
    assert axes_blocks("xytheta") == ["x", "y", "theta"]
    assert axes_blocks("thetayx") == ["x", "y", "theta"]
    assert axes_blocks("xyzthetatiltxtilty") == ["x", "y", "theta", "z", "tiltx", "tilty"]
    assert axes_blocks("tiltx") == ["tiltx"]  # not x
    for bad in ("xq", "xx", "", "tilt"):
        with pytest.raises(WTrackerError):
            axes_blocks(bad)


def test_init_params_splits_by_block():
    p = list(range(6))
    dx, dy, dt, dz, tx, ty, n = init_params("xytheta", 2, p)
    assert (dx, dy, dt, n) == ([0, 1], [2, 3], [4, 5], 3)
    assert dz == [0, 0] and tx == [0, 0] and ty == [0, 0]
    dx, dy, dt, dz, tx, ty, n = init_params("ztilty", 3, p)
    assert dz == [0, 1, 2] and ty == [3, 4, 5] and dx == [0, 0, 0] and n == 2


def test_stave_move_composition():
    rng = np.random.default_rng(3)
    for _ in range(20):
        old = np.concatenate([rng.normal(0, 0.5, 3), rng.normal(0, 0.01, 3)])
        inc = np.concatenate([rng.normal(0, 0.1, 3), rng.normal(0, 0.002, 3)])
        assert np.allclose(angles_of(stave_rotation(*old[3:])), old[3:], atol=1e-14)
        P = rng.normal(0, 50, 3)
        r = rng.normal(0, 20, 3)

        def move(p, x):
            return stave_rotation(*p[3:]) @ (x - P) + P + p[:3]
        assert np.allclose(move(compose(old, inc), r), move(inc, move(old, r)), atol=1e-12)


def test_tilt_about_the_centre_keeps_the_centre():
    x, y, z = tilt_about(np.array([1.]), np.array([2.]), np.array([3.]), 1., 2., 3., 0.01, -0.02)
    assert (x[0], y[0], z[0]) == (1., 2., 3.)
    x, y, z = tilt_about(np.array([11.]), np.array([2.]), np.array([3.]), 1., 2., 3., 0., 0.01)
    assert z[0] == pytest.approx(3. - 10. * math.sin(0.01))  # ay > 0 lowers +x towards -z


@pytest.fixture(scope="module")
def e320():
    cfg = load(Path(__file__).resolve().parents[2] / "config/jobs/e320_jun2026.toml", run=943, data_root="/nonexistent")
    return cfg, Material(cfg, Geometry(cfg))


def _direct_nll(x, y, z, ex, ey, theta2, w):
    """min over the line of -2lnL for one track, by whitening and least squares."""
    C = build_covariance_matrix_structure(z - z[0], w)
    out = 0.
    for h, e in ((x, ex), (y, ey)):
        V = np.diag(e ** 2 + EPS) + theta2 * C
        L = np.linalg.cholesky(np.linalg.inv(V))
        X = np.column_stack([np.ones_like(z), z - z[0]])
        coef, *_ = np.linalg.lstsq(L.T @ X, L.T @ h, rcond=None)
        r = h - X @ coef
        out += r @ np.linalg.solve(V, r) + np.linalg.slogdet(V)[1]
    return out


def test_track_batch_is_the_exact_line_fit(e320):
    cfg, material = e320
    rng = np.random.default_rng(7)
    dets = cfg["detectors"]
    z = np.array([cfg["rdetectors"][d][2] for d in dets], dtype=float)
    tracks, raw = [], []
    for _ in range(4):
        x = 1. + 0.002 * z + rng.normal(0, 0.005, len(z))
        y = -3. + 0.01 * z + rng.normal(0, 0.005, len(z))
        ex, ey = np.full(len(z), 0.005), np.full(len(z), 0.004)
        xX0 = np.full(len(z), cfg["fit_material"]["full"])
        coords = np.column_stack([x, y, z, ex, ey, xX0])
        tracks.append((dets, coords, None))
        raw.append((x, y, ex, ey, xX0))
    det_map = {d: i for i, d in enumerate(dets[1:])}  # the first chip is the reference
    batch = TrackBatch(tracks, det_map, cfg, material)
    zero = np.zeros(len(det_map))
    nll = batch.nll(zero, zero, zero, zero)
    for k, (x, y, ex, ey, xX0) in enumerate(raw):
        assert nll[k] == pytest.approx(_direct_nll(x, y, z, ex, ey, batch.theta2, material.scattering_weights(xX0)), rel=1e-9)
    # a shift of a chip is the same as moving its hits
    dx = np.array([0.01, 0., -0.02, 0.])
    x, y, ex, ey, xX0 = raw[0]
    xs = x + np.concatenate([[0.], dx])
    assert batch.nll(dx, zero, zero, zero)[0] == pytest.approx(
        _direct_nll(xs, y, z, ex, ey, batch.theta2, material.scattering_weights(xX0)), rel=1e-9)


def test_butterfly_cut():
    cl = SimpleNamespace(x=100., y=50.)
    track = SimpleNamespace(trkcls={"ALPIDE_0": cl})
    cfg = {"combine_butterfly": None, "combine_butterfly_center": None}
    assert butterfly_cut(track, cfg)
    cfg = {"combine_butterfly": {"b": 10., "c": 200., "t_deg": 0.}, "combine_butterfly_center": {"ALPIDE_0": [100., 45.]}}
    assert butterfly_cut(track, cfg)  # 5 pixels off the waist, inside b = 10
    cfg["combine_butterfly_center"]["ALPIDE_0"] = [100., 35.]
    assert not butterfly_cut(track, cfg)  # 15 off
    cfg["combine_butterfly_center"]["ALPIDE_0"] = [-300., 35.]
    assert butterfly_cut(track, cfg)  # far along the beam the wings open: 10*sqrt(1+(400/200)^2) = 22 > 15


def test_adopt_writes_a_new_layer_and_job(tmp_path):
    import shutil
    from wtracker.alignment.adopt import adopt
    from wtracker.config.job import Job, load
    from wtracker.errors import WTrackerError
    repo = Path(__file__).resolve().parents[2]
    shutil.copytree(repo / "config", tmp_path / "config")
    from wtracker.config import toml_io
    from wtracker.config.legacy import _subtables
    d = toml_io.read(tmp_path / "config" / "alignment" / "e320_jun2026.toml")
    d["ALIGNMENT"]["misalignment"]["ALPIDE_1"] = {"dx": 0.001, "dy": -0.002, "theta": 0.0003}
    fitted = tmp_path / "fit_alignment.toml"
    fitted.write_text(toml_io.dumps(d, subtable_keys=_subtables(d)))
    job = tmp_path / "config" / "jobs" / "e320_jun2026.toml"
    incomplete = tmp_path / "incomplete_alignment.toml"
    incomplete.write_text(toml_io.dumps({"ALIGNMENT": d["ALIGNMENT"]}, subtable_keys=_subtables(d)))
    with pytest.raises(WTrackerError, match="does not resolve"):
        adopt(incomplete, job, "e320_iter_bad", log=lambda *a: None)
    assert not (tmp_path / "config" / "jobs" / "e320_iter_bad.toml").exists()
    n = len(list((tmp_path / "config" / "alignment").glob("*.toml")))
    assert f"alignment: all {n}" in (tmp_path / "config" / "keys.toml").read_text()
    lay, jp = adopt(fitted, job, "e320_iter_test", log=lambda *a: None)
    assert lay == tmp_path / "config" / "alignment" / "e320_iter_test.toml"
    allk = (tmp_path / "config" / "keys.toml").read_text()   # updated with the new layer
    assert f"alignment: all {n + 1}" in allk and f"alignment: all {n}\n" not in allk and f"alignment: all {n}]" not in allk
    new, old = Job.load(jp), Job.load(job)
    assert new.layers[:-1] == old.layers[:-1] and new.layers[-1] == lay
    assert new.runs == old.runs and new.catalog.path == old.catalog.path and new.overrides == old.overrides
    assert new.inputs_from == ["e320_jun2026"]
    cfg = load(jp, run=new.runs[0])
    assert cfg["misalignment"]["ALPIDE_1"] == {"dx": 0.001, "dy": -0.002, "theta": 0.0003}
    with pytest.raises(WTrackerError, match="exists"):
        adopt(fitted, job, "e320_iter_test", log=lambda *a: None)
    with pytest.raises(WTrackerError, match="not an alignment layer"):
        adopt(tmp_path / "config" / "profiles" / "eli_beam.toml", job, "other", log=lambda *a: None)


def test_run_inputs_are_found_in_the_jobs_of_inputs_from(tmp_path):
    from wtracker.io.paths import RunPaths
    raw = tmp_path / "data" / "tree_Run943.root"
    p = RunPaths(tmp_path / "out", "iter3", 943, raw, (7, 7), "_h", inputs_from=["iter2", "base"])
    assert p.find_input(p.bad_triggers, "beam_quality/tree_Run943_BadTriggers.pkl") is None
    base = tmp_path / "out" / "base" / p.folder / "beam_quality" / "tree_Run943_BadTriggers.pkl"
    base.parent.mkdir(parents=True)
    base.touch()
    assert p.find_input(p.bad_triggers, "beam_quality/tree_Run943_BadTriggers.pkl") == base
    mid = tmp_path / "out" / "iter2" / p.folder / "beam_quality" / "tree_Run943_BadTriggers.pkl"
    mid.parent.mkdir(parents=True)
    mid.touch()
    assert p.find_input(p.bad_triggers, "beam_quality/tree_Run943_BadTriggers.pkl") == mid
    p.bad_triggers.parent.mkdir(parents=True)
    p.bad_triggers.touch()
    assert p.find_input(p.bad_triggers, "beam_quality/tree_Run943_BadTriggers.pkl") == p.bad_triggers


def test_fit1_survives_a_histogram_with_nothing_inside_the_axis():
    """23 Dec 2026: the E320 cosmics before any alignment put every pull of ALPIDE_0 outside the +-5 axis; ROOT
    segfaulted computing the band of the failed fit (wtracker combine). Now the fit says so and the band stays empty."""
    R = import_root()
    h = R.TH1D("h_fit1_empty", "", 50, -5, 5)
    for _ in range(30):
        h.Fill(20.)
    g, band, ok = fit1(h, R.kBlue, -5, 5)
    assert not ok and band.Integral() == 0
    h2 = R.TH1D("h_fit1_gaus", "", 50, -5, 5)
    rnd = R.TRandom3(7)
    for _ in range(500):
        h2.Fill(rnd.Gaus(0.3, 1.0))
    g, band, ok = fit1(h2, R.kBlue, -5, 5)
    assert ok and abs(g.GetParameter(1) - 0.3) < 0.2 and band.Integral() > 0


def test_adopt_in_place_keeps_the_iterations_of_one_job_together(tmp_path):
    """--in-place: the layer goes to config/alignment/<job>/iter<N>.toml, the job file points at it (backed up), and
    the iterations are numbered past every earlier one; a layer that does not resolve changes nothing."""
    import shutil
    from wtracker.alignment.adopt import adopt_in_place, next_iteration, suggest_name
    from wtracker.config import backup, toml_io
    from wtracker.config.job import Job, load
    from wtracker.config.legacy import _subtables
    from wtracker.errors import WTrackerError
    repo = Path(__file__).resolve().parents[2]
    shutil.copytree(repo / "config", tmp_path / "config")
    cdir = tmp_path / "config"
    job = cdir / "jobs" / "e320_jun2026.toml"
    before = job.read_text()
    nb = len(backup.backups(job))
    d = toml_io.read(cdir / "alignment" / "e320_jun2026.toml")
    incomplete = tmp_path / "incomplete_alignment.toml"
    incomplete.write_text(toml_io.dumps({"ALIGNMENT": d["ALIGNMENT"]}, subtable_keys=_subtables(d)))
    with pytest.raises(WTrackerError, match="does not resolve"):
        adopt_in_place(incomplete, job, log=lambda *a: None)
    assert job.read_text() == before and not (cdir / "alignment" / "e320_jun2026" / "iter1.toml").exists()
    assert len(backup.backups(job)) == nb
    fits = []
    for i, dx in enumerate((0.001, 0.002)):
        d["ALIGNMENT"]["misalignment"]["ALPIDE_1"] = {"dx": dx, "dy": -0.002, "theta": 0.0003}
        f = tmp_path / f"fit{i}_alignment.toml"
        f.write_text(toml_io.dumps(d, subtable_keys=_subtables(d)))
        fits.append(f)
    lay, jp = adopt_in_place(fits[0], job, tmp_path / "out", log=lambda *a: None)
    assert lay == cdir / "alignment" / "e320_jun2026" / "iter1.toml" and jp == job
    j = Job.load(job)
    assert j.alignment_iteration == 1 and j.layers[-1] == lay and j.name == "e320_jun2026"
    assert "alignment iteration 1 adopted" in job.read_text().split("[job]")[0]
    assert len(backup.backups(job)) == nb + 1 and backup.backups(job)[0].read_text() == before
    assert load(job, run=j.runs[0])["misalignment"]["ALPIDE_1"]["dx"] == 0.001
    lay2, _ = adopt_in_place(fits[1], job, log=lambda *a: None)
    assert lay2.name == "iter2.toml" and Job.load(job).alignment_iteration == 2
    assert load(job, run=j.runs[0])["misalignment"]["ALPIDE_1"]["dx"] == 0.002
    assert lay.read_text().count("dx = 0.001") == 1   # the earlier iteration's layer is unchanged
    # back to iteration 1 (an earlier job file): the next iteration is 3, not a second 2
    shutil.copy(backup.backups(job)[0], job)
    assert Job.load(job).alignment_iteration == 1 and next_iteration(Job.load(job)) == 3
    assert suggest_name(Job.load(job)) == "e320_jun2026_iter1"
    with pytest.raises(Exception, match="alignment_iteration"):
        bad = cdir / "jobs" / "bad.toml"
        bad.write_text(before.replace("[job]\n", "[job]\nalignment_iteration = -1\n", 1))
        Job.load(bad)


def test_rollback_and_what_adopt_in_place_refuses(tmp_path):
    """`wtracker align rollback` (the user, 24-25 Dec 2026): the job goes back to an earlier iteration with only its
    alignment layer and alignment_iteration changed, and everything the later iterations made is deleted (their
    layers, also the editor's edits of them, with a copy in config/.backup/; their alignment/ and combine/ outputs).
    Adopt in place refuses a fit that is one of the job's iterations already, or one made at another iteration; a
    job file whose iteration and layer disagree (edited by hand) is refused by adopt and the fits until rollback sets
    it right."""
    import re
    import shutil
    from wtracker.alignment import history
    from wtracker.alignment.adopt import (adopt_in_place, iteration_problem, iterations, layer_iteration, next_iteration,
                                          rollback)
    from wtracker.config import backup, toml_io
    from wtracker.config.job import Job, load
    from wtracker.config.legacy import _subtables
    from wtracker.errors import WTrackerError
    from wtracker.io.paths import iter_dir
    repo = Path(__file__).resolve().parents[2]
    shutil.copytree(repo / "config", tmp_path / "config")
    cdir, out, quiet = tmp_path / "config", tmp_path / "out", (lambda *a: None)
    J, job = "e320_jun2026", cdir / "jobs" / "e320_jun2026.toml"
    its = cdir / "alignment" / J
    d = toml_io.read(cdir / "alignment" / f"{J}.toml")
    dx0 = d["ALIGNMENT"]["misalignment"]["ALPIDE_1"]["dx"]

    def layer(dx, name=None, header=""):
        d["ALIGNMENT"]["misalignment"]["ALPIDE_1"] = {"dx": dx, "dy": -0.002, "theta": 0.0003}
        f = name or tmp_path / f"fit_{dx}_alignment.toml"
        f.parent.mkdir(parents=True, exist_ok=True)
        f.write_text(header + toml_io.dumps(d, subtable_keys=_subtables(d)))
        return f
    f0, f1, f2 = layer(0.001), layer(0.002), layer(0.003)
    dxnow = lambda: load(job, run=943)["misalignment"]["ALPIDE_1"]["dx"]   # noqa: E731
    adopt_in_place(f0, job, out, log=quiet)
    txt = job.read_text()
    assert txt.count("\nseed_nbins_thetax_low = ") == 1
    job.write_text(re.sub(r"\nseed_nbins_thetax_low = \d+", "\nseed_nbins_thetax_low = 77", txt))   # the user's own edit
    adopt_in_place(f1, job, out, log=quiet)
    assert Job.load(job).alignment_iteration == 2 and dxnow() == 0.002
    with pytest.raises(WTrackerError, match="the job's alignment already: its iteration 2"):
        adopt_in_place(f1, job, out, log=quiet)
    with pytest.raises(WTrackerError, match=f"adopted as iteration 1 of the job already.*rollback {J} --to 1"):
        adopt_in_place(f0, job, out, log=quiet)
    # a fit of this job made at iteration 1 (its folder) while the job is at 2: it would drop iteration 2
    old = out / J / "alignment" / "iter1" / "chips_refALPIDE_0" / "chips_refALPIDE_0_alltrks_alignment.toml"
    layer(0.004, old, "# alignment chips_refALPIDE_0_alltrks\n# written by `wtracker align chips` on 2026-12-24 10:00 from job "
          f"{J} (layers: a.toml, iter1.toml), runs 943\n")
    with pytest.raises(WTrackerError, match="made at iteration 1 of the job.*drop what came after iteration 1"):
        adopt_in_place(old, job, out, log=quiet)
    # an edit of iteration 2 in the web editor (the job then uses it), iteration 3 adopted on top of it
    made = "# made by `wtracker web` on 2026-12-25 10:00 for job " + J + ": alignment/" + J + "/{} with ALIGNMENT.x\n"
    ed2 = layer(0.0025, its / "iter2_edited.toml", made.format("iter2.toml"))
    job.write_text(job.read_text().replace(f"{J}/iter2.toml", f"{J}/iter2_edited.toml"))
    assert iteration_problem(Job.load(job)) is None and layer_iteration(Job.load(job), ed2) == 2 and dxnow() == 0.0025
    adopt_in_place(f2, job, out, log=quiet)
    ed3 = layer(0.0035, its / f"{J}_edited.toml", made.format("iter3.toml"))        # an edit of iteration 3, by name
    assert layer_iteration(Job.load(job), ed3) == 3 and iterations(Job.load(job))[2] == ed2
    pdfs = [out / J / "combine" / f"iter{n}" / "combined" / "combined_alltrks.pdf" for n in (2, 3)]
    for f in pdfs + [out / J / "alignment" / "iter3" / "chips_refnone" / "x_alignment.toml"]:
        f.parent.mkdir(parents=True, exist_ok=True)
        f.write_text("x")
    # back to 2: what iteration 3 made goes, the edit of iteration 2 is the layer again, the user's edit stays
    before = job.read_text()
    plan = rollback(job, 2, out, log=quiet, dry_run=True)
    assert job.read_text() == before and (its / "iter3.toml").exists()
    assert plan["target"] == ed2 and [q.name for q in plan["layers"]] == [f"{J}_edited.toml", "iter3.toml"]
    assert plan["outputs"] == [out / J / "alignment" / "iter3", out / J / "combine" / "iter3"]
    nb = len(backup.backups(job))
    rollback(job, 2, out, log=quiet)
    j = Job.load(job)
    assert j.alignment_iteration == 2 and j.layers[-1] == ed2 and dxnow() == 0.0025
    assert load(job, run=943)["seed_nbins_thetax_low"] == 77 and len(backup.backups(job)) == nb + 1
    assert "alignment rolled back to iteration 2 on" in job.read_text().split("[job]")[0]
    assert not (its / "iter3.toml").exists() and not ed3.exists() and not pdfs[1].parent.parent.exists()
    assert not (out / J / "alignment" / "iter3").exists() and pdfs[0].exists() and old.exists()
    assert [p.name.split(".")[0] for p in backup.backups(its / "iter3.toml")] == ["iter3"]      # the copy
    assert next_iteration(j, out) == 3
    with pytest.raises(WTrackerError, match=r"goes back to an earlier one \(0-1\)"):
        rollback(job, 2, out, log=quiet)
    with pytest.raises(WTrackerError, match="no alignment iteration 5 to go back to; its iterations: 0, 1, 2"):
        rollback(job, 5, out, log=quiet)
    rollback(job, 1, out, log=quiet)
    j = Job.load(job)
    assert dxnow() == 0.001 and sorted(iterations(j)) == [0, 1] and not pdfs[0].exists() and old.exists()
    assert history.status(j, load(job, run=943), cdir)["headline"] == "iteration 1 of this job"
    adopt_in_place(old, job, out, log=quiet)       # made at iteration 1: it can be now, as iteration 2 again
    assert Job.load(job).alignment_iteration == 2 and dxnow() == 0.004
    # the job file edited by hand: back on the original layer, its iteration left at 2
    job.write_text(job.read_text().replace(f"../alignment/{J}/iter2.toml", f"../alignment/{J}.toml"))
    j = Job.load(job)
    why = iteration_problem(j)
    assert f"says alignment iteration 2, but its alignment layer is alignment/{J}.toml" in why and "--to 0" in why
    with pytest.raises(WTrackerError, match="says alignment iteration 2"):
        adopt_in_place(f2, job, out, log=quiet)
    with pytest.raises(WTrackerError, match="says alignment iteration 2"):
        iter_dir(out / J / "alignment", j)
    assert history.status(j, load(job, run=943), cdir)["headline"].startswith("unclear: the job file says iteration 2")
    rollback(job, 0, out, log=quiet)
    j = Job.load(job)
    assert iteration_problem(j) is None and j.alignment_iteration == 0 and "alignment_iteration" not in job.read_text()
    assert dxnow() == dx0 and not its.exists() and not old.exists() and list(iterations(j)) == [0]
    (out / J / "combine" / "iter7").mkdir(parents=True)      # a stray output folder keeps its number
    assert next_iteration(j) == 1 and next_iteration(j, out) == 8


def test_fits_of_an_iteration_go_to_its_folder_and_refuse_stale_outputs(tmp_path):
    import json
    from types import SimpleNamespace
    from wtracker.io.paths import RunPaths, iter_dir, stale_alignment
    assert iter_dir(tmp_path, SimpleNamespace(alignment_iteration=0)) == tmp_path
    assert iter_dir(tmp_path, SimpleNamespace(alignment_iteration=3)) == tmp_path / "iter3"
    assert iter_dir(tmp_path, None) == tmp_path
    p = RunPaths(tmp_path / "out", "job", 943, tmp_path / "tree_Run943.root", (7, 7), "_h")
    mis = {"ALPIDE_0": {"dx": 0.0, "dy": 0.0, "theta": 0.0}, "ALPIDE_1": {"dx": 0.0012, "dy": -0.002, "theta": 3e-4}}
    cfg = SimpleNamespace(map={"misalignment": mis, "global_corr_dx": 0.0})
    assert stale_alignment(cfg, p) == []                     # no record (the old code's outputs): nothing to say
    p.config_used.parent.mkdir(parents=True)
    p.config_used.with_suffix(".json").write_text(json.dumps({"config": {"misalignment": mis, "global_corr_dx": 0.0}}))
    trk = p.dir / f"{p.stem}_alltrks.pkl"
    trk.write_bytes(b"")
    assert stale_alignment(cfg, p) == []
    other = {**mis, "ALPIDE_1": {**mis["ALPIDE_1"], "dx": 0.0013}}
    why = stale_alignment(SimpleNamespace(map={"misalignment": other, "global_corr_dx": 0.0}), p)
    assert len(why) == 1 and "ALIGNMENT.misalignment" in why[0]
    import os
    os.utime(trk, (1, 1))                                    # an analysis older than the reconstruction
    assert stale_alignment(cfg, p) == ["the analysis is older than the reconstruction"]


def test_adopt_names_the_fit_below_the_output_root_and_rollback_removes_layers_in_git(tmp_path):
    """The user, 25 Dec 2026: the layers go into git, so their header names the fit as <output_root>/... (no machine's
    folders); a rollback stages the removal of the layers git tracks."""
    import shutil
    import subprocess
    from wtracker.alignment import history
    from wtracker.alignment.adopt import adopt_in_place, file_header, rollback, shown_source
    from wtracker.config import toml_io
    from wtracker.config.legacy import _subtables
    if shutil.which("git") is None:
        pytest.skip("no git")
    repo = Path(__file__).resolve().parents[2]
    shutil.copytree(repo / "config", tmp_path / "config")
    cdir, out, quiet = tmp_path / "config", tmp_path / "out", (lambda *a: None)
    J, job = "e320_jun2026", cdir / "jobs" / "e320_jun2026.toml"
    assert shown_source(tmp_path / "elsewhere" / "x.toml", out) == str(tmp_path / "elsewhere" / "x.toml")
    d = toml_io.read(cdir / "alignment" / f"{J}.toml")

    def fit(n, dx):          # the fit made at iteration n, in its folder
        d["ALIGNMENT"]["misalignment"]["ALPIDE_1"] = {"dx": dx, "dy": -0.002, "theta": 0.0003}
        f = out / J / "alignment" / (f"iter{n}" if n else "") / "chips_refALPIDE_0" / "chips_refALPIDE_0_alltrks_alignment.toml"
        f.parent.mkdir(parents=True, exist_ok=True)
        f.write_text(toml_io.dumps(d, subtable_keys=_subtables(d)))
        return f
    git = lambda *a: subprocess.run(["git", "-C", str(tmp_path), *a], capture_output=True, text=True, check=True)  # noqa: E731
    git("init", "-q")
    lay1, _ = adopt_in_place(fit(0, 0.001), job, out, log=quiet)
    assert lay1.read_text().splitlines()[0].endswith(
        f"from <output_root>/{J}/alignment/chips_refALPIDE_0/chips_refALPIDE_0_alltrks_alignment.toml")
    src_it = lambda lay: history.src_iteration(history.parse_header(file_header(lay))["adopt"]["src"])  # noqa: E731
    assert src_it(lay1) == 0
    lay2, _ = adopt_in_place(fit(1, 0.002), job, out, log=quiet)
    assert f"from <output_root>/{J}/alignment/iter1/" in lay2.read_text().splitlines()[0] and src_it(lay2) == 1
    git("add", "-A")
    git("-c", "user.name=t", "-c", "user.email=t@t", "commit", "-q", "-m", "x")
    said = []
    rollback(job, 1, out, log=said.append)
    st = git("status", "--porcelain", "--", "config").stdout.splitlines()
    assert f"D  config/alignment/{J}/iter2.toml" in st and any(line.endswith(f"config/jobs/{J}.toml") for line in st)
    assert any(s.startswith("git: the removal of iter2.toml is staged") for s in said)
