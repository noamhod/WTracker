"""wtracker.geometry against tracker_lib/utils.py: bit-identical results on several configurations."""
import numpy as np
import pytest

from wtracker import geometry as G
from wtracker.config import load

from .oldcode import CONFIG, have_legacy, old, old_text, use_old_config

pytestmark = [pytest.mark.legacy, pytest.mark.root,
              pytest.mark.skipif(not have_legacy(), reason="the old code not found (legacy_root in local.toml)")]

JOBS = [("eli_cosmics_dec2025_synced_wmatmap_2200MeV.toml", 53),   # stave move + chip tilts and dz
        ("e320_jun2026.toml", 943),
        ("e320_mc_jun2026_HT1500.toml", 60)]


def _setup(jobfile, run, tmp_path):
    from wtracker.config.job import Job
    if run is None:
        run = sorted(Job.load(CONFIG / "jobs" / jobfile).catalog.runs)[0]
    om = use_old_config(old_text(jobfile, run), tmp_path)
    cfg = load(CONFIG / "jobs" / jobfile, run=run)
    return om, cfg, old("utils")




class FakeTrack:
    def __init__(self, params):
        self.params = params


@pytest.mark.parametrize("jobfile,run", JOBS, ids=[j for j, _ in JOBS])
def test_transforms(jobfile, run, tmp_path):
    om, cfg, U = _setup(jobfile, run, tmp_path)
    geo = G.Geometry(cfg)
    rng = np.random.default_rng(1)
    for det in cfg["detectors"]:
        for _ in range(20):
            x, y = rng.uniform(-15, 15), rng.uniform(-7.5, 7.5)
            for algn in (True, False):
                assert geo.to_lab([x, y, 3.], det, algn) == U.transform_to_real_space([x, y, 3.], det, algn)
            assert geo.align(det, x, y, 0.4) == U.align(det, x, y, 0.4)
            assert geo.to_noG([x, y, 0], det) == U.undo_global_offsets(U.transform_to_real_space([x, y, 0], det), det)
        assert geo.chip_bounds_noG(det) == U.get_chip_bounds_noG(det)
    assert geo.layer_overlaps_noG() == U.get_layer_overlap_noG()
    c2, o2 = geo.chips_2d(), U.getChips2D()
    assert c2.keys() == o2.keys() and all(np.array_equal(c2[d], o2[d]) for d in c2)
    assert all(np.array_equal(a, b) for a, b in zip(geo.chips_3d(), U.getChips(), strict=True))


@pytest.mark.parametrize("jobfile,run", JOBS, ids=[j for j, _ in JOBS])
def test_tracks_and_global_alignment(jobfile, run, tmp_path):
    om, cfg, U = _setup(jobfile, run, tmp_path)
    geo = G.Geometry(cfg)
    rng = np.random.default_rng(2)
    for _ in range(20):
        params = [rng.uniform(-5, 5), rng.uniform(-0.01, 0.01), rng.uniform(-5, 5), rng.uniform(-0.01, 0.01)]
        t = FakeTrack(params)
        for det in cfg["detectors"]:
            assert geo.track_at_det(det, params) == U.get_track_at_det(det, t)
            assert geo.track_at_det_noG(det, params) == U.get_track_at_det_noG(det, t)
        if cfg["beam_line"]:
            new = geo.track_at_extremes(params)
            assert all(list(a) == list(b) for a, b in zip(new, U.get_track_point_at_extremes(t), strict=True))
    # a non-zero global alignment, set in both maps
    for k, v in {"global_corr_thetax": 1e-3, "global_corr_thetay": -2e-3, "global_corr_thetaz": 3e-3,
                 "global_corr_dx": 0.1, "global_corr_dy": -0.2, "global_corr_dz": 0.3}.items():
        om[k] = v
        cfg.map[k] = v
    for _ in range(20):
        v = list(rng.uniform(-50, 50, 3))
        assert geo.global_alignment_to_point(list(v)) == U.apply_global_alignment_to_r(list(v))
        d, c = rng.uniform(-1, 1, 3), rng.uniform(-50, 50, 3)
        nd, nc = geo.global_alignment_to_line(d, c)
        od, oc = U.apply_global_alignment_to_p(d, c)
        assert np.array_equal(nd, od) and np.array_equal(nc, oc)


def test_lines_and_residuals(tmp_path):
    om, cfg, U = _setup(*JOBS[0], tmp_path)
    rng = np.random.default_rng(3)
    for _ in range(50):
        r1, r2 = list(rng.uniform(-9, 9, 3)), list(rng.uniform(-9, 9, 3))
        z = rng.uniform(-100, 100)
        assert G.xyofz(r1, r2, z) == U.xyofz(r1, r2, z)
        assert G.yofx(r1, r2, z) == U.yofx(r1, r2, z)
        c, d = rng.uniform(-9, 9, 3), rng.uniform(-1, 1, 3)
        assert G.pars_from_centroid_and_direction(c, d) == U.get_pars_from_centroid_and_direction(c, d)
        assert G.line(z, [1., 2., 3., 4.]) == U.line(z, [1., 2., 3., 4.])
        assert G.rotate(0.1, *r1[:2]) == U.rotate(0.1, *r1[:2])
        assert G.tilt(0.01, -0.02, *r1) == U.tilt(0.01, -0.02, *r1)
    dets = cfg["detectors"][:4]
    pts, errs = rng.uniform(-9, 9, (4, 3)), rng.uniform(0.001, 0.01, (4, 3))
    pts[:, 2] = [10., 20., 30., 40.]
    d, c = rng.uniform(-1, 1, 3), rng.uniform(-9, 9, 3)
    for det in dets:
        assert G.residual_track_to_cluster(det, dets, pts, d, c) == U.res_track2cluster(det, dets, pts, d, c)
        assert G.residual_track_to_cluster(det, dets, pts, d, c, errors=errs) == U.res_track2clusterErr(det, dets, pts, errs, d, c)
    assert G.residual_track_to_vertex([1., 2., 3.], d, c) == U.res_track2vertex([1., 2., 3.], d, c)
    objs = {det: [1] if i % 3 else [] for i, det in enumerate(cfg["detectors"])}
    assert G.Geometry(cfg).count_active_layers(objs) == U.count_active_tandem_layers(objs)
