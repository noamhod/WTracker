"""The BDT machinery (wtracker.bdt) against the old dark-current study, final scheme "data raw6" (bdt_final.py).

1. bdt.features.extract on the study's reconstructed event files (read only) gives, run by run, exactly the tracks,
   inputs, butterfly flags and MC truth labels of the study's feature files after its base selection.
2. FoldedBDT.fit on those features gives exactly the study's scores of every sample and its working points.
3. The test and validation tables and the plots: a few numbers of the study's log.
And first: the configuration of each of the ten runs (the *_HT1500 jobs) equals the study's conf/*.txt.
"""
from __future__ import annotations

import math
import pickle
import shutil

import numpy as np
import pytest

from .oldcode import LEGACY, have_legacy

pytestmark = [pytest.mark.legacy, pytest.mark.root, pytest.mark.slow,
              pytest.mark.skipif(not have_legacy() or not (LEGACY / "dkstudy/bdt_final_HT1500.pkl").exists(),
                                 reason="the old code or the dark-current study not found (legacy_root in local.toml)")]

SPEC = "e320_jun2026_darkcurrent_HT1500"
# the study's event files were fitted with the cluster resolution as the hit error; the jobs now use the default 5 um
# (user, 22 Dec 2026), so the study is reproduced with its own value
STUDY_SET = ["CLUSTER.use_const_clserr_for_algnmnt=0"]
DK = LEGACY / "data" / "e320_dkstudy"
# (job, run, the study's reco folder, its feature file)
CASES = ([("e320_jun2026_HT1500", 943, "HT1500c", "HT1500c_943"),
          ("e320_jun2026_darkcurrent_HT1500", 940, "HT1500", "HT1500_940")]
         + [("e320_jun2026_bkg_HT1500", r, "BKG1500", f"BKG1500_{r}") for r in (934, 936, 937, 938, 939)]
         + [("e320_mc_jun2026_HT1500", 60, "MC943v5_misaligned_wbkg", "MC943v5_60"),
            ("e320_mc_jun2026_HT1500", 51, "MCBoff_misaligned_wbkg", "MCBoff_51"),
            ("e320_mc_jun2026_HT1500", 52, "MCBon_misaligned_wbkg", "MCBon_52")])


# ----------------------------------------------------------------------------- the study's base selection (evaluate.py)
def _best_per_tunnel(trks):
    best = {}
    for i, t in enumerate(trks):
        if t["tnl"] not in best or trks[best[t["tnl"]]]["c2"] > t["c2"]:
            best[t["tnl"]] = i
    keep = set(best.values())
    return [t for i, t in enumerate(trks) if i in keep]


def _remove_shared(trks):
    best = {}
    for i, t in enumerate(trks):
        for det, c in t["cl"].items():
            k = (det, c[0])
            if k not in best or trks[best[k]]["c2"] > t["c2"]:
                best[k] = i
    return [t for i, t in enumerate(trks) if all(best[(det, c[0])] == i for det, c in t["cl"].items())]


def _old_base(E):
    acc = [t for t in E["trk"] if t["ok"] and t["maxcls"] <= 4 and -1 <= t["c2"] <= 1e30 and t["geo"]]
    return _remove_shared(_best_per_tunnel(acc))


def _old_butterfly():
    src = (LEGACY / "scripts/alignment_fitter_multirun.py").read_text()
    i = src.index("\nbutterfly = {") + 1
    depth = 0
    for j in range(i, len(src)):
        depth += {"{": 1, "}": -1}.get(src[j], 0)
        if src[j] == "}" and depth == 0:
            break
    ns = {"np": np}
    exec(src[i:j + 1], ns)
    return ns["butterfly"][943]


def _in_butterfly(trk, B):
    if B["b"] < 0 or B["c"] < 0:
        return True
    ct, st = math.cos(B["t"]), math.sin(B["t"])
    for det, c in trk["cl"].items():
        dx, dy = c[1] - B["X0"][det], c[2] - B["Y0"][det]
        xp, yp = dx * ct + dy * st, -dx * st + dy * ct
        if abs(yp) > B["b"] * math.sqrt(1 + (xp / B["c"]) ** 2):
            return False
    return True


def _old_label(trk, g, truth):
    cnt = {}
    for c in trk["cl"].values():
        if c[11] >= 0:
            cnt[c[11]] = cnt.get(c[11], 0) + 1
    if not cnt or max(cnt.values()) != 5:
        return -1
    q = truth.get((g, max(cnt, key=cnt.get)))
    return q[0] if q is not None else -1


# ----------------------------------------------------------------------------- the tests
@pytest.fixture(scope="module")
def output_root(tmp_path_factory):
    """The features of the ten runs, extracted from the study's event files, under a scratch output_root."""
    from wtracker.bdt import features as F
    from wtracker.bdt.model import reco_settings
    from wtracker.bdt.spec import Spec
    from wtracker.config import load
    from wtracker.io import eventstore
    root = tmp_path_factory.mktemp("bdt_out")
    spec = Spec.load(SPEC)
    bf_cfg = load(spec.job_file("e320_jun2026_HT1500"), run=943, set_items=STUDY_SET)
    fdir = spec.outdir(root) / "features"
    fdir.mkdir(parents=True)
    for job, run, var, _ in CASES:
        cfg = load(spec.job_file(job), run=run, set_items=STUDY_SET)
        rdir = DK / var / "runs" / f"run_{run:07d}"
        files = sorted(p for p in rdir.glob(f"tree_Run{run}_[0-9]*.pkl") if eventstore.is_event_stream(p))
        bt = rdir / "beam_quality" / f"tree_Run{run}_BadTriggers.pkl"
        bad = eventstore.load(bt) if cfg["checkbadtriggers"] else []
        truth = F.mc_truth(rdir.parent / f"tree_Run{run}.root", 5) if cfg["isMC"] else None
        rf = F.extract(F.stream(files), cfg, spec.base, bf_cfg, bad, truth, job, run, reco_settings(cfg))
        rf.save(fdir / f"{job}_run{run}.npz")
    return root


@pytest.mark.parametrize("job,run,var,feat", CASES, ids=[f"{c[1]}" for c in CASES])
def test_features_equal_the_study(output_root, job, run, var, feat):
    from wtracker.bdt import features as F
    from wtracker.bdt.spec import Spec
    rf = F.RunFeatures.load(Spec.load(SPEC).outdir(output_root) / "features" / f"{job}_run{run}.npz")
    old = pickle.load(open(LEGACY / "dkstudy/feat" / f"{feat}.pkl", "rb"))
    T, G = [], []
    for E in old["events"]:
        for t in _old_base(E):
            T.append(t)
            G.append(E["trg"])
    X = np.array([[t["rD"][0], t["rD"][1], t["thx"] * 1e3, t["thy"] * 1e3, t["r0"][0], t["r0"][1], t["c2"], t["maxcls"]]
                  for t in T]).reshape(len(T), 8)
    assert rf.ngood == len(old["events"])
    assert np.array_equal(rf.trigger, np.array(G)) and np.array_equal(rf.X, X)
    B = _old_butterfly()
    assert np.array_equal(rf.butterfly, np.array([_in_butterfly(t, B) for t in T], bool))
    if rf.match_pop is not None and len(rf.match_pop):
        truth = F.mc_truth(DK / var / "runs" / f"tree_Run{run}.root", 5)
        assert np.array_equal(rf.match_pop, np.array([_old_label(t, g, truth) for g, t in zip(G, T)]))


@pytest.mark.parametrize("job,run,var,feat", CASES, ids=[f"{c[1]}" for c in CASES])
def test_configs_equal_the_study(job, run, var, feat, tmp_path):
    """Each run's configuration map equals the study's conf/<sample>.txt (the input file aside)."""
    from wtracker.bdt.spec import Spec
    from wtracker.config import load
    from .test_config_equivalence import NEW_ONLY, _same, old_map
    conf = {"HT1500c_943": "HT1500c_943", "MC943v5_60": "MC943v5", "MCBoff_51": "MCBoff", "MCBon_52": "MCBon"}
    om, err = old_map((LEGACY / "dkstudy/conf" / f"{conf.get(feat, feat)}.txt").read_text(), tmp_path)
    assert err is None, err
    nm = dict(load(Spec.load(SPEC).job_file(job), run=run, set_items=STUDY_SET))
    from wtracker.config.resolve import DROPPED_KEYS
    # fit_material: 23 Dec 2026, the E320 setups and the fast MC carry the FR-4 board on chip rows 427-511 (the user);
    # the study fitted the bare chip. Outputs made before then are the study's.
    for k in NEW_ONLY | DROPPED_KEYS | {"inputfile", "fit_material"}:
        om.pop(k, None)
        nm.pop(k, None)
    # 23 Dec 2026, the user: the beam profiles have no [NOISE] (no beam job applies the noise mask)
    from wtracker.config.schema import NOISE_KEYS
    if nm["skipmasking"]:
        for k in NOISE_KEYS:
            om.pop(k, None)
    # 24 Dec 2026: the old alignment fitter's hard-coded strip is the catalog's per-run cut_strip_* with cut_strip
    # off; while the strip is off in both, its centre and width do nothing
    if not om.get("cut_strip") and not nm.get("cut_strip"):
        for k in ("cut_strip_xcenter", "cut_strip_ycenter", "cut_strip_xwidth", "cut_strip_ywidth"):
            om.pop(k, None)
            nm.pop(k, None)
    if feat == "HT1500c_943":
        # conf/HT1500c_943.txt has only the PMT3060 window on, but the study's Run943 bad-trigger list was not made
        # with it: it is the one old Run943 list (e320_jun2026 windows, -maxocc 2000), which the catalog now gives
        from wtracker.config.schema import SCHEMA
        for k in (k.name for k in SCHEMA if k.section == "BEAMQUALITY"):
            om.pop(k, None)
            nm.pop(k, None)
    assert _same(om, nm) == []


def test_training_equals_the_study(output_root):
    from wtracker.bdt.spec import Spec
    from wtracker.bdt.train import train
    spec = Spec.load(SPEC)
    model, scores, _ = train(spec, output_root, log=lambda *a: None)
    old = pickle.load(open(LEGACY / "dkstudy/bdt_final_HT1500.pkl", "rb"))["res"]["data raw6"]
    names = {"Run943": "Run943", "Runs 934-939": "Runs934-939", "Run940": "Run940", "MC signal": "MC sig",
             "MC background, beam off": "MC bkg off", "MC background, beam on": "MC bkg on"}
    for new, o in names.items():
        assert np.array_equal(scores[new], old["scores"][o]), new
    for e, c in old["cuts"].items():
        assert model.threshold(e) == c
    assert (model.meta["npool"], model.meta["ntruth"]) == (old["npool"], old["ncore"])


def test_test_and_validate_reproduce_the_study_log(output_root):
    """A few numbers of dkstudy/logs/bdt_final_HT1500.log ("data raw6"), and that test/validate/plot run."""
    from wtracker.bdt.plots import plot
    from wtracker.bdt.report import Evaluation
    from wtracker.bdt.spec import Spec
    ev = Evaluation(Spec.load(SPEC), output_root)
    t = ev.test()
    STG = ("BDT", "+chi2", "+bfly")
    r943 = t["wp"]["0.95"]["rows"]["Run943 (OOF)"]
    assert [round(100 * r943[st]["of_base"], 3) for st in STG] == [81.418, 80.556, 63.034]
    r940 = t["wp"]["0.5"]["rows"]["Run940"]
    assert [round(r940[st]["per_trigger"], 4) for st in STG] == [0.0271, 0.0268, 0.0244]
    assert [round(f["signal_per_trigger"], 2) for f in t["fom"].values()] == [15.84, 12.48, 9.38, 7.82, 5.79, 4.58]
    v = ev.validate()
    w95 = v["wp"]["0.95"]["stages"]
    assert [round(100 * w95[st]["core_wrt_baseline"], 2) for st in STG] == [95.00, 94.93, 85.70]
    assert [round(v["closure"]["0.05"][st], 3) for st in STG] == [1.199, 1.197, 1.202]
    ev.write("test", t)
    ev.write("validate", v)
    assert plot(ev).exists()
    shutil.rmtree(output_root, ignore_errors=True)
