"""wtracker.reco.selections against tracker_lib/selections.py on tracks stored in old pickles, with every cut switched
on and off."""
import itertools
import pickle

import pytest

from wtracker.config import load
from wtracker.geometry import Geometry
from wtracker.reco import selections as S

from .oldcode import CONFIG, LEGACY, have_legacy, old, old_text, use_old_config

pytestmark = [pytest.mark.legacy, pytest.mark.root,
              pytest.mark.skipif(not have_legacy(), reason="the old code not found (legacy_root in local.toml)")]

D = LEGACY / "data"
CASES = [("e320_jun2026.toml", 943, D / "e320_prototype_beam_Jun102026_alignment/runs/run_0000943/tree_Run943_0.pkl"),
         ("e320_mc_jun2026_HT1500.toml", 60, D / "e320_dkstudy/MC943v5_misaligned_wbkg/runs/run_0000060/tree_Run60_0.pkl")]
SWITCHES = ["cut_RoI_spot", "cut_allow_negative_yz_slope", "cut_theta2", "cut_windowaprtr", "cut_flangeaprtr",
            "cut_dipoleaprtr", "cut_spot", "cut_strip", "cut_dk_algn", "cut_antidk_algn"]


def stored_events(path, n):
    out = []
    with open(path, "rb") as f:
        while len(out) < n:
            try:
                obj = pickle.load(f)
            except EOFError:
                break
            out += [ev for ev in (obj if isinstance(obj, list) else [obj]) if ev.tracks]
    return out[:n]


@pytest.mark.parametrize("job,run,pkl", CASES, ids=[c[0].removesuffix(".toml") for c in CASES])
def test_selections(job, run, pkl, tmp_path):
    if not pkl.exists():
        pytest.skip(f"{pkl} not found")
    om = use_old_config(old_text(job, run), tmp_path)
    old("objects")
    OS = old("selections")
    events = stored_events(pkl, 8)
    tracks = [t for ev in events for t in ev.tracks][:300]
    assert tracks
    cfg = load(CONFIG / "jobs" / job, run=run)
    sel = S.Selections(cfg, Geometry(cfg))
    # every switch alone, all on, and the configuration's own setting
    variants = [{}] + [{k: True} for k in SWITCHES] + [{k: True for k in SWITCHES}] + \
               [{k: False for k in SWITCHES} | {"seed_maxholes": 0}]
    npass = 0
    base = {k: cfg[k] for k in SWITCHES + ["seed_maxholes"]}
    # 24 Dec 2026: the catalogs carry the strip of the old alignment fitter (cut_strip off), the old config another one
    base |= {k: cfg[k] for k in ("cut_strip_xcenter", "cut_strip_ycenter", "cut_strip_xwidth", "cut_strip_ywidth") if k in cfg.map}
    counts = []
    for var in variants:
        for k, v in (base | var).items():
            om[k] = v
            cfg.map[k] = v
        n0 = npass
        for t in tracks:
            for skip in (True, False):
                o = OS.pass_geoacc_selection(t, ismultiproc=skip)
                assert o == sel.geoacc(t, skip_global=skip), (var, skip)
                npass += o
            assert OS.tilted_butterfly_RoI_cut(t) == sel.butterfly(t)
            assert OS.pass_holes_selection(t) == sel.holes(t)
            assert OS.tilted_eliptic_RoI_cut(t) == sel.ellipse(t)
            for c in t.trkcls.values():
                assert OS.tilted_butterfly_RoI_cut_from_xy(c.x, c.y, c.det) == sel.butterfly_xy(c.x, c.y, c.det)
            x, y = t.params[0], t.params[2]
            assert OS.spot_cut(x, y) == S.spot_cut(x, y, cfg) and OS.strip_cut(x, y) == S.strip_cut(x, y, cfg)
            for mode, stave in itertools.product(("all", "cross", "single"), (-1, 0, 1)):
                om["alignment_stave_tracks"], om["alignment_stave"] = mode, stave
                cfg.map["alignment_stave_tracks"], cfg.map["alignment_stave"] = mode, stave
                assert OS.pass_stave_tracks(t) == sel.stave_tracks(t)
        counts.append(npass - n0)
    print(f"passing (of {2 * len(tracks)}) per variant:", counts)
    assert npass > 0 and len(set(counts)) > 2  # the cuts do change the outcome
    for ev in events:
        ids = lambda ts: [id(t) for t in ts]  # noqa: E731
        assert ids(OS.keep_best_chi2_track_per_tunnel(ev.tracks)) == ids(S.keep_best_chi2_track_per_tunnel(ev.tracks))
        assert ids(OS.remove_tracks_with_shared_clusters(ev.tracks)) == ids(S.remove_tracks_with_shared_clusters(ev.tracks))
        assert ids(OS.remove_tracks_with_shared_clusters_iterative(ev.tracks)) == \
            ids(S.remove_tracks_with_shared_clusters_iterative(ev.tracks))
        for a, b in itertools.product((False, True), repeat=2):
            om["cut_allow_shared_clusters"] = cfg.map["cut_allow_shared_clusters"] = a
            om["cut_allow_shared_clusters_iterative"] = cfg.map["cut_allow_shared_clusters_iterative"] = b
            assert ids(OS.resolve_shared_clusters(ev.tracks)) == ids(S.resolve_shared_clusters(ev.tracks, cfg))
