"""The BDT machinery (wtracker.bdt) on synthetic data, the spec of the June 2026 model, and the cut's guards."""
from __future__ import annotations

from types import SimpleNamespace

import numpy as np
import pytest

from wtracker.bdt.model import FoldedBDT, diff_settings, reco_settings
from wtracker.bdt.spec import Spec
from wtracker.bdt.train import particle_curve
from wtracker.config import load
from wtracker.errors import ConfigError
from wtracker.settings import REPO


def J(name):
    return str(REPO / "config" / "jobs" / f"{name}.toml")

FAST = dict(max_iter=40, learning_rate=0.2, max_leaf_nodes=7, min_samples_leaf=10, random_state=0)


def _toy(n=1200, seed=1):
    rng = np.random.default_rng(seed)
    Xs = rng.normal(0, 1, (n, 3))
    Xb = rng.normal(0.8, 1.3, (n, 3))
    return Xs, rng.integers(0, 10_000, n), Xb, rng.integers(0, 10_000, n)


def test_spec_of_the_june_2026_model():
    sp = Spec.load("e320_jun2026_darkcurrent_HT1500")
    assert sp.inputs == ["xD", "yD", "thx", "thy", "x0", "y0"] and sp.nfold == 5
    assert sp.applies_to == ["e320_jun2026", "e320_jun2026_*"] and sp.wp_reference == "mc_signal"
    assert [s.label for s in sp.of_role("signal")] == ["Run943"]
    assert sp.of_role("background")[0].runs == (934, 936, 937, 938, 939)
    assert sp.of_role("background")[0].views["Run934"] == (934,)
    assert sp.base == {"cut_chi2dof": [-1.0, 1e30], "cut_maxcls": 4.0}
    for s in sp.samples:   # every sample's job resolves for its runs
        for r in s.runs:
            load(sp.job_file(s.job), run=r)


def test_spec_errors(tmp_path):
    good = (tmp_path / "x.toml")
    body = '[[sample]]\nlabel = "s"\nrole = "signal"\njob = "j"\nruns = [1]\n'
    for extra, msg in (('[bdt]\ninputs = ["nope"]\n', "unknown inputs"),
                       ("[bdt]\n", "no background"),
                       ('[bdt]\nwp_reference = "mc_signal"\n' + body.replace("signal", "background").replace('"s"', '"b"'),
                        "needs an mc_signal")):
        good.write_text(extra + body)
        with pytest.raises(ConfigError, match=msg):
            Spec.load(good)


def test_every_track_scored_by_its_own_fold():
    Xs, Gs, Xb, Gb = _toy()
    m, ss, sb = FoldedBDT.fit(Xs, Gs, Xb, Gb, ["a", "b", "c"], 5, FAST)
    assert len(m.models) == 5
    # the training rows: out-of-fold, and exactly what score() gives (one model per trigger fold)
    assert np.array_equal(m.score(Xs, Gs), ss) and np.array_equal(m.score(Xb, Gb), sb)
    # it separates the toy, and a row's score depends on its trigger's fold only through the model used
    from wtracker.bdt.report import auc
    assert auc(ss, sb) > 0.65
    x = Xs[:1]
    assert m.score(x, [3]) == m.score(x, [8]) and m.score(x, [3])[0] == m.score_one(x[0], 13)


def test_working_point_thresholds():
    curve = np.arange(1, 101) / 100.        # 100 particles, the i-th found at a score of i/100
    t = FoldedBDT.threshold_from_curve
    assert t(curve, 0.10) == 0.10 and t(curve, 0.05) == 0.05 and t(curve, 1.0) == 1.0
    assert t(curve, 0.001) == 0.01           # never below the first
    assert (curve <= t(curve, 0.25)).mean() == 0.25


def test_particle_curve_keeps_each_particles_best_track():
    keys = [("a",), ("a",), None, ("b",)]
    assert particle_curve([0.4, 0.2, 0.0, 0.7], keys).tolist() == [0.2, 0.7]
    assert particle_curve([0.4, 0.2, 0.0, 0.7], keys, ok=[True, False, True, True]).tolist() == [0.4, 0.7]


def test_the_cut_refuses_other_jobs_and_other_reconstructions(tmp_path):
    Xs, Gs, Xb, Gb = _toy(400)
    m, _, _ = FoldedBDT.fit(Xs, Gs, Xb, Gb, ["xD", "yD", "thx"], 5, FAST)
    cfg = load(J("e320_jun2026_HT1500"), run=943)
    m.meta = {"name": "toy", "applies_to": ["e320_jun2026", "e320_jun2026_*"], "reco": reco_settings(cfg), "curve": [0.1, 0.5]}
    m.check(cfg, "e320_jun2026_HT1500")                    # its own settings: fine
    with pytest.raises(ConfigError, match="applies only to"):
        m.check(cfg, "e320_feb2025")
    other = load(J("e320_jun2026"), run=943)          # HT2500
    with pytest.raises(ConfigError, match="seed_nbins"):
        m.check(other, "e320_jun2026")
    assert any(k.startswith("seed_nbins") for k in diff_settings(reco_settings(cfg), reco_settings(other)))
    res = load(J("e320_jun2026_HT1500"), run=943, set_items=["CLUSTER.use_const_clserr_for_algnmnt=0"])
    with pytest.raises(ConfigError, match="use_const_clserr_for_algnmnt"):   # tracks fitted with other hit errors
        m.check(res, "e320_jun2026_HT1500")
    p = tmp_path / "model.pkl"
    m.save(p)
    m2 = FoldedBDT.load(p)
    assert np.array_equal(m2.score(Xs, Gs), m.score(Xs, Gs)) and m2.meta["name"] == "toy"


def test_cut_bdt_keys():
    c = load(J("e320_jun2026_HT1500"), run=943)
    assert c["cut_bdt"] is False and c["cut_bdt_model"] == "e320_jun2026_darkcurrent_HT1500" and c["cut_bdt_wp"] == 0.10
    with pytest.raises(ConfigError, match="cannot be used for ELI"):
        load(J("eli_beam_sep2026_merged"), set_items=["CUTS.cut_bdt=true", "CUTS.cut_bdt_model=x"])
    with pytest.raises(ConfigError, match="needs cut_bdt_model"):
        load(J("e320_jun2026"), run=943, set_items=["CUTS.cut_bdt=true"])
    with pytest.raises(ConfigError, match="applies only to the jobs e320_jun2026, e320_jun2026_"):
        load(J("e320_feb2025"), run=502,
             set_items=["CUTS.cut_bdt=true", "CUTS.cut_bdt_model=e320_jun2026_darkcurrent_HT1500"])
    with pytest.raises(ConfigError, match="no BDT spec"):
        load(J("e320_jun2026_HT1500"), run=943, set_items=["CUTS.cut_bdt=true", "CUTS.cut_bdt_model=nosuch"])
    load(J("e320_jun2026_HT1500"), run=943, set_items=["CUTS.cut_bdt=true"])
    with pytest.raises(ConfigError, match="must be in"):
        load(J("e320_jun2026_HT1500"), run=943, set_items=["CUTS.cut_bdt=true", "CUTS.cut_bdt_wp=1.5"])


def test_cli_bdt_commands():
    from wtracker.cli import build_parser
    p = build_parser()
    for cmd in ("features", "train", "test", "validate", "plot"):
        a = p.parse_args(["bdt", cmd, "e320_jun2026_darkcurrent_HT1500"])
        assert a.cmd == cmd and a.spec == "e320_jun2026_darkcurrent_HT1500"
    assert p.parse_args(["bdt", "train", "x", "--force"]).force


def test_report_auc():
    from wtracker.bdt.report import auc
    assert auc([0.1, 0.2], [0.8, 0.9]) == 1.0 and auc([0.9], [0.1]) == 0.0
    assert np.isnan(auc([], [0.1]))


def test_inputs_of_a_track():
    """track_inputs: the dipole-exit and first-chip points (global alignment applied) and the angles in mrad."""
    from wtracker.bdt.features import NAMES, track_inputs
    from wtracker.geometry import Geometry
    cfg = load(J("e320_jun2026_HT1500"), run=943)
    geo = Geometry(cfg)
    params = [1.0, 0.002, -2.0, 0.03]        # x = 1 + 0.002 z, y = -2 + 0.03 z
    d = np.array([0.002, 0.03, 1.0])
    trk = SimpleNamespace(params=params, direction=d / np.linalg.norm(d), chi2ndof=0.7, maxcls=3)
    v = dict(zip(NAMES, track_inputs(trk, geo)))
    r0, _, _, _, rD = geo.track_at_extremes(params)
    assert v["xD"] == rD[0] and v["yD"] == rD[1] and v["x0"] == r0[0] and v["y0"] == r0[1]
    assert v["thx"] == pytest.approx(1e3 * np.arctan(0.002), rel=1e-9) and v["thy"] == pytest.approx(1e3 * np.arctan(0.03), rel=1e-9)
    assert v["chi2dof"] == 0.7 and v["maxcls"] == 3
