"""The cuts of combine and the alignment fits (no [COMBINE] section since 24 Dec 2026, the user): the CUTS applied
again to the analysed tracks, only narrower; the old names, the importer, the order of the cuts."""
import json
from pathlib import Path
from types import SimpleNamespace

import pytest

from wtracker.config import legacy, load
from wtracker.config.schema import BY_PATH, REMOVED, RENAMED, SECTIONS
from wtracker.errors import ConfigError
from wtracker.io.paths import cuts_vs_analysis, loosened_cuts

CONFIG = Path(__file__).resolve().parents[2] / "config"
JOB = CONFIG / "jobs" / "eli_beam_sep2026_merged.toml"


def test_renamed_keys_point_at_existing_keys():
    assert "COMBINE" not in SECTIONS
    for old, new in RENAMED.items():
        assert old not in BY_PATH and new in BY_PATH
        assert new.startswith(("CUTS.combine_", "SEED.seed_cls_mult_", "CLUSTER.use_", "GLOBALIGNMENT.global_corr_", "WORLD.world_")), new
    for gone in ("COMBINE.combine_chi2dof", "COMBINE.combine_maxcls", "COMBINE.combine_strip", "COMBINE.combine_spot",
                 "ALIGNMENT.chi2dofalgnrange"):
        assert gone in REMOVED and gone not in BY_PATH


def test_the_window_is_the_analysis_window():
    cfg = load(JOB, run=1270, set_items=["CUTS.cut_chi2dof=[0.01, 4]", "CUTS.cut_maxcls=50"])
    assert cfg["chi2dofalgnrange"] == [0.01, 4.0] and (cfg["chi2dofalgn_min"], cfg["chi2dofalgn_max"]) == (0.01, 4.0)
    assert "combine_maxcls" not in cfg.map and cfg["cut_maxcls"] == 50
    cfg = load(JOB, run=1270, set_items=["CUTS.combine_stave_tracks=single", "CUTS.combine_stave_id=1"])
    assert (cfg["alignment_stave_tracks"], cfg["alignment_stave"]) == ("single", 1)
    with pytest.raises(ConfigError, match="combine_stave_id=1 needs combine_stave_tracks=single"):
        load(JOB, run=1270, set_items=["CUTS.combine_stave_id=1"])


def test_an_old_name_says_the_new_one():
    for item, msg in (("ALIGNMENT.alignment_stave=0", r"ALIGNMENT.alignment_stave is now CUTS.combine_stave_id"),
                      ("COMBINE.combine_stave=0", r"COMBINE.combine_stave is now CUTS.combine_stave_id"),
                      ("COMBINE.combine_stave_tracks=cross", r"is now CUTS.combine_stave_tracks"),
                      ("COMBINE.combine_chi2dof=[0.1, 1]", r"COMBINE.combine_chi2dof was removed: combine and the alignment fits apply CUTS.cut_chi2dof"),
                      ("ALIGNMENT.chi2dofalgnrange=[0.1, 1]", r"was removed: combine and the alignment fits apply CUTS.cut_chi2dof"),
                      ("COMBINE.combine_maxcls=3", r"CUTS.cut_maxcls"),
                      ("COMBINE.combine_strip={xcenter=0.0, ycenter=0.0, xwidth=1.0, ywidth=1.0}", r"CUTS.cut_strip")):
        with pytest.raises(ConfigError, match=msg):
            load(JOB, run=1270, set_items=[item])


OLD = """[RUN]
# ### begin 7
# inputfile = data/x/tree_Run7.root
# ### end 7
# ### begin 8
# inputfile = data/x/tree_Run8.root
# [CUTS]
# cut_chi2dof = 0.1 9
# ### end 8

[ALIGNMENT]
chi2dofalgnrange = 0.1 9
alignment_stave_tracks = single

[CUTS]
cut_chi2dof = 0.1 9
"""


def test_the_importer_drops_the_alignment_window():
    imp = legacy.import_text(OLD, "old.txt", facility="E320")
    assert ("ALIGNMENT", "chi2dofalgnrange") not in imp.values and not any("chi2dofalgnrange" in w for w in imp.warnings)
    assert imp.values[("CUTS", "combine_stave_tracks")] == "single"
    # a window of its own is dropped too, with a warning that names it
    imp = legacy.import_text(OLD.replace("chi2dofalgnrange = 0.1 9", "chi2dofalgnrange = 0.5 2"), "old.txt", facility="E320")
    assert ("ALIGNMENT", "chi2dofalgnrange") not in imp.values
    w = [x for x in imp.warnings if "chi2dofalgnrange" in x]
    assert len(w) == 1 and "[0.5, 2.0]" in w[0] and "the template" in w[0] and "run 7" in w[0]
    # a run that changes only the analysis window: that run's windows differ
    imp = legacy.import_text(OLD.replace("# cut_chi2dof = 0.1 9", "# cut_chi2dof = 0.1 20"), "old.txt", facility="E320")
    w = [x for x in imp.warnings if "chi2dofalgnrange" in x]
    assert len(w) == 1 and "run 8" in w[0] and "run 7" not in w[0]
    assert all(("ALIGNMENT", "chi2dofalgnrange") not in e["overrides"] for e in imp.runs.values())


def test_the_cuts_in_order():
    from wtracker.analysis.combine import CUT_NAMES, failed_cut
    assert CUT_NAMES == ("fit failed", "chi2/dof", "max cluster", "acceptance", "staves", "butterfly")
    cfg = {"chi2dofalgn_min": 0.2, "chi2dofalgn_max": 2., "cut_maxcls": 6}
    passing = SimpleNamespace(geoacc=lambda t: True, stave_tracks=lambda t: True)
    cerr = SimpleNamespace(check_track=lambda t: None)

    def track(**kw):
        return SimpleNamespace(**{"success": True, "chi2ndof": 1., "maxcls": 3, **kw})
    assert failed_cut(track(), cfg, passing, cerr) is None
    assert failed_cut(track(success=False, chi2ndof=9.), cfg, passing, cerr) == "fit failed"
    assert failed_cut(track(chi2ndof=0.1, maxcls=9), cfg, passing, cerr) == "chi2/dof"
    assert failed_cut(track(maxcls=9), cfg, passing, cerr) == "max cluster"
    noacc = SimpleNamespace(geoacc=lambda t: False, stave_tracks=lambda t: False)
    assert failed_cut(track(), cfg, noacc, cerr) == "acceptance"
    nostave = SimpleNamespace(geoacc=lambda t: True, stave_tracks=lambda t: False)
    assert failed_cut(track(), cfg, nostave, cerr) == "staves"
    assert failed_cut(track(), cfg, nostave, cerr, stave_split=False) is None


ANA = {"cut_chi2dof": [0.1, 6.0], "cut_maxcls": 10.0, "cut_allow_shared_clusters": False,
       "cut_allow_shared_clusters_iterative": False, "cut_allow_multiple_trks_per_tunnel": False, "cut_bdt": False,
       "cut_bdt_model": "", "cut_bdt_wp": 0.1, "cut_allow_negative_yz_slope": False, "cut_strip": True,
       "cut_strip_xcenter": 1.0, "cut_strip_ycenter": -7.0, "cut_strip_xwidth": 5.0, "cut_strip_ywidth": 5.0,
       "cut_spot": False, "cut_dk_algn": False, "cut_antidk_algn": True, "cut_dk_algn_det": "ALPIDE_0",
       "cut_dk_algn_dxmin": -1.0, "cut_dk_algn_dxmax": 1.0, "cut_dk_algn_dymin": -1.0, "cut_dk_algn_dymax": 1.0}


def test_cuts_can_only_be_narrowed():
    """combine and the fits read the tracks the analysis kept: a narrower cut is fine, a wider one, or a change of
    a cut of the analysis only, is named."""
    assert loosened_cuts(dict(ANA), ANA) == []
    narrow = {**ANA, "cut_chi2dof": (0.5, 3.0), "cut_maxcls": 4.0, "cut_strip_xwidth": 2.0, "cut_spot": True,
              "cut_dk_algn_dxmin": -2.0, "cut_bdt_wp": 0.3}   # cut_bdt off: its working point does not matter
    assert loosened_cuts(narrow, ANA) == []
    for change, word in (({"cut_chi2dof": [0.05, 6.0]}, "reaches outside the analysis window"),
                         ({"cut_maxcls": 11.0}, "above the analysis value"),
                         ({"cut_strip": False}, "cut_strip is off, but the analysis applied it"),
                         ({"cut_strip_xcenter": 2.0}, "the strip in x (2 +- 5) reaches outside"),
                         ({"cut_allow_shared_clusters": True}, "acts in the analysis only"),
                         ({"cut_bdt": True}, "acts in the analysis only"),
                         ({"cut_allow_negative_yz_slope": True}, "the analysis removed those tracks"),
                         ({"cut_dk_algn_dymax": 0.5}, "does not cover the analysis window"),
                         ({"cut_dk_algn_det": "ALPIDE_1"}, "cut_dk_algn_det changed")):
        out = loosened_cuts({**ANA, **change}, ANA)
        assert len(out) == 1 and word in out[0], (change, out)
    assert loosened_cuts({"cut_chi2dof": [0.0, 99.0]}, {}) == []       # keys the record lacks: not compared


def test_cuts_against_the_records_of_a_run(tmp_path):
    """The analysis record first; an analysis without one (before 24 Dec 2026): the reconstruction's, flagged so."""
    d = tmp_path / "config_used"
    d.mkdir()
    paths = SimpleNamespace(analysis_used=d / "tree_Run7_analysis.json", config_used=d / "tree_Run7_config.pkl")
    cfg = SimpleNamespace(map={**ANA, "cut_chi2dof": [0.0, 9.0]})
    assert cuts_vs_analysis(cfg, paths) == ([], None)
    (d / "tree_Run7_config.json").write_text(json.dumps({"config": ANA}))
    loose, rec = cuts_vs_analysis(cfg, paths)
    assert rec == "reconstruction" and "cut_chi2dof" in loose[0]
    paths.analysis_used.write_text(json.dumps({"config": {**ANA, "cut_chi2dof": [0.0, 10.0]}}))
    assert cuts_vs_analysis(cfg, paths) == ([], "analysis")


def test_the_cuts_given_to_the_step_are_named_by_key():
    """The log line of combine and the fits: the --set cuts by their key names (the stave keys go into the map
    under their old names; reading them from the map crashed the single-stave fit, 24 Dec 2026)."""
    from wtracker.analysis.combine import step_cuts, step_cuts_text
    cfg = load(JOB, run=1270, set_items=["CUTS.combine_stave_tracks=single", "CUTS.combine_stave_id=1",
                                         "CUTS.cut_chi2dof=[0.2, 3]"])
    assert step_cuts(cfg) == ["cut_chi2dof", "combine_stave_tracks", "combine_stave_id"]
    assert step_cuts_text(cfg) == "  (changed for this step: cut_chi2dof = [0.2, 3.0], combine_stave_tracks = single, combine_stave_id = 1)"
    assert step_cuts_text(load(JOB, run=1270)) == ""
