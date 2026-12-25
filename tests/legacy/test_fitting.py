"""wtracker.fitting against the old fits (svd_fit, chi2_fit, mle_fit, candidate, utils.clserr_*): the clusters of
tracks stored in old pickles are refitted with both, for every fit method and material option; results must be
identical."""
import pickle

import numpy as np
import pytest

from wtracker.config import load
from wtracker.fitting.track_fit import TrackFitter
from wtracker.geometry import Geometry
from wtracker.objects import TrackSeed

from .oldcode import CONFIG, LEGACY, have_legacy, old, old_text, use_old_config

pytestmark = [pytest.mark.legacy, pytest.mark.root,
              pytest.mark.skipif(not have_legacy(), reason="the old code not found (legacy_root in local.toml)")]

D = LEGACY / "data"
CASES = [("e320_jun2026.toml", 943, D / "e320_prototype_beam_Jun102026_alignment/runs/run_0000943/tree_Run943_0.pkl"),
         ("e320_mc_jun2026_HT1500.toml", 60, D / "e320_dkstudy/MC943v5_misaligned_wbkg/runs/run_0000060/tree_Run60_0.pkl"),
         ("eli_cosmics_dec2025_synced_wmatmap_2200MeV.toml", 53,
          D / "eli_cosmics_Dec2025_synced_wmatmap_2200MeV/runs/run_000000053/tree_Run53_0.pkl")]
VARIANTS = [dict(fit_method="SVD"), dict(fit_method="CHI2"),
            dict(fit_method="MLE", fit_material_layers=False, fit_chi2_with_theta2=False),
            dict(fit_method="MLE", fit_material_layers=True, fit_chi2_with_theta2=True),
            dict(fit_method="MLE", fit_material_layers=False, fit_fixtheta2=True, doVtx=True)]
# the hit errors: the constant (the default, 5 um), the cluster resolution, the cluster size - whatever the job sets
ERRORS = [dict(use_const_clserr_for_algnmnt=0.005, use_large_clserr_for_algnmnt=False),
          dict(use_const_clserr_for_algnmnt=0.0, use_large_clserr_for_algnmnt=False),
          dict(use_const_clserr_for_algnmnt=0.0, use_large_clserr_for_algnmnt=True)]
NTRACKS = 12


def stored_tracks(path, n):
    out = []
    with open(path, "rb") as f:
        while len(out) < n:
            try:
                obj = pickle.load(f)
            except EOFError:
                break
            for ev in (obj if isinstance(obj, list) else [obj]):
                out += [t for t in ev.tracks if len(t.detectors) >= 3]
    return out[:n]


def old_fit(seed, clusters, om):
    """The fit block of the old multiproc_analyzer.py."""
    cand, svd, chi2, mle, U = old("candidate"), old("svd_fit"), old("chi2_fit"), old("mle_fit"), old("utils")
    vtx = [om["xVtx"], om["yVtx"], om["zVtx"]] if om["doVtx"] else []
    evtx = [om["exVtx"], om["eyVtx"], om["ezVtx"]] if om["doVtx"] else []
    if om["use_const_clserr_for_algnmnt"] > 0:
        xe = {d: om["use_const_clserr_for_algnmnt"] for d in seed.dx}
        ye = {d: om["use_const_clserr_for_algnmnt"] for d in seed.dy}
    else:
        xe = seed.xsize if om["use_large_clserr_for_algnmnt"] else seed.dx
        ye = seed.ysize if om["use_large_clserr_for_algnmnt"] else seed.dy
    r = dict(nll=None, theta2=None, paramerr=None, paramcov=None)
    if om["fit_method"] == "SVD":
        p, e = cand.SVD_candidate(seed.detectors, seed.x, seed.y, seed.z, xe, ye, vtx, evtx)
        r["chisq"], r["ndof"], r["direction"], r["centroid"] = svd.fit_3d_SVD(p, e)
        r["params"] = U.get_pars_from_centroid_and_direction(r["centroid"], r["direction"])
        r["success"], r["points"], r["errors"] = True, p, e
    elif om["fit_method"] == "CHI2":
        p, e = cand.Chi2_candidate(seed.detectors, seed.x, seed.y, seed.z, xe, ye, vtx, evtx)
        (r["chisq"], r["ndof"], r["direction"], r["centroid"], r["params"], r["paramerr"], r["paramcov"],
         r["success"]) = chi2.fit_3d_chi2err(p, e, None)
        r["points"], r["errors"] = cand.Candidate_Chi2toSVD(p, e)
    else:
        p, e = cand.Chi2_candidate(seed.detectors, seed.x, seed.y, seed.z, xe, ye, vtx, evtx)
        xX0 = mle.clusters_xX0([clusters[d][seed.clsids[d]] for d in seed.detectors], nvtx=len(p[0]) - len(seed.detectors))
        (r["theta2"], r["nll"], r["chisq"], r["ndof"], r["direction"], r["centroid"], r["params"], r["paramerr"],
         r["paramcov"], r["success"]) = mle.fit_3d_mle(p, e, xX0)
        r["points"], r["errors"] = cand.Candidate_Chi2toSVD(p, e)
    return r


def eq(a, b, what):
    if a is None or b is None:
        assert a is b, what
        return
    assert np.array_equal(np.asarray(a, dtype=float), np.asarray(b, dtype=float), equal_nan=True), f"{what}: {a} != {b}"


@pytest.mark.parametrize("job,run,pkl", CASES, ids=[c[0].removesuffix(".toml") for c in CASES])
def test_refit_stored_tracks(job, run, pkl, tmp_path):
    if not pkl.exists():
        pytest.skip(f"{pkl} not found")
    om = use_old_config(old_text(job, run), tmp_path)
    old("objects")
    tracks = stored_tracks(pkl, NTRACKS)
    assert tracks
    cfg = load(CONFIG / "jobs" / job, run=run)
    geo = Geometry(cfg)
    base = {k: om[k] for k in ("fit_method", "fit_material_layers", "fit_chi2_with_theta2", "fit_fixtheta2", "doVtx")}
    for errs, var in [(e, v) for e in ERRORS for v in VARIANTS]:
        if var.get("fit_material_layers") and "fit_board" not in om:
            continue  # the layer model needs the board description (ELI setups only)
        var = {**var, **errs}
        for k, v in {**base, **var}.items():
            om[k] = v
            cfg.map[k] = v
        old("mle_fit")._FRAMES["cfg"] = None
        fitter = TrackFitter(cfg, geo)
        for t in tracks:
            clusters = {d: [t.trkcls[d]] for d in t.detectors}
            ids = {d: 0 for d in t.detectors}
            oseed = old("objects").TrackSeed(ids, 7, {}, clusters, 3)
            nseed = TrackSeed(ids, 7, {}, clusters, 3)
            o = old_fit(oseed, clusters, om)
            n = fitter.fit_seed(nseed, clusters)
            for k in ("chisq", "ndof", "nll", "theta2", "params", "paramerr", "paramcov", "direction", "centroid",
                      "points", "errors"):
                eq(o[k], getattr(n, k), f"{var} {k}")
            assert o["success"] == n.success
            if var["fit_method"] == "MLE":
                ol, nl = old("mle_fit").loo_track(n), fitter.loo_track(n)
                assert ol.keys() == nl.keys()
                for d in ol:
                    eq(ol[d], nl[d], f"{var} loo {d}")
            for d in t.detectors:
                assert old("utils").clserr_x(t.trkcls[d]) == fitter.errors.x(t.trkcls[d])
                assert old("utils").clserr_y(t.trkcls[d]) == fitter.errors.y(t.trkcls[d])
