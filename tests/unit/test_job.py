"""Loading a job: layers, the run catalog, overrides and their order."""
import textwrap

import pytest

from wtracker.config import load
from wtracker.config.job import Job, parse_set
from wtracker.errors import ConfigError


def test_curated_job_loads(cosmics_job):
    cfg = load(cosmics_job, run=53, data_root="/data")
    assert cfg["facility"] == "ELI-NP" and cfg["chip_pads"] == "number" and not cfg["beam_line"]
    assert cfg["fit_theta2_pMeV"] == 2200.0
    assert cfg["inputfile"].startswith("/data/")
    assert cfg.run == 53 and cfg.job.name == "eli_cosmics_dec2025_synced_wmatmap_2200MeV"


def test_every_curated_job_resolves_every_run(config_root):
    n = 0
    for jp in sorted((config_root / "jobs").glob("*.toml")):
        job = Job.load(jp)
        for run in job.catalog.runs:
            load(jp, run=run, data_root="/data")
            n += 1
    assert n > 40   # 16 jobs, 47 catalog runs on 22 Dec 2026


def test_unknown_run(cosmics_job):
    with pytest.raises(ConfigError, match="not in the catalog"):
        load(cosmics_job, run=999999)


def test_set_overrides_everything(cosmics_job):
    base = load(cosmics_job, run=53)
    cfg = load(cosmics_job, run=53, set_items=["FIT.fit_theta2_pMeV=1000", "RUN.nmax2process=10"])
    assert base["fit_theta2_pMeV"] == 2200.0 and cfg["fit_theta2_pMeV"] == 1000.0
    assert cfg["nmax2process"] == 10
    assert cfg.sources["FIT.fit_theta2_pMeV"] == "--set"


def test_set_errors(cosmics_job):
    with pytest.raises(ConfigError, match="unknown key"):
        load(cosmics_job, run=53, set_items=["FIT.no_such_key=1"])
    with pytest.raises(ConfigError, match="SECTION.key=value"):
        parse_set(["fit_theta2_pMeV=1"])
    with pytest.raises(ConfigError, match="expected"):
        load(cosmics_job, run=53, set_items=["RUN.doVtx=7"])


def test_parse_set_values():
    assert parse_set(["A.b=1", "A.c=0.5", "A.d=[1, 2]", "A.e=word", 'A.f="x y"', "A.g=true"]) == \
        {"A": {"b": 1, "c": 0.5, "d": [1, 2], "e": "word", "f": "x y", "g": True}}


def _write(tmp_path, cosmics_job, job_extra="", layer_extra="", catalog_extra=""):
    """A small job on top of the curated cosmics layers, with extra TOML in the job, a new layer and the catalog."""
    cur = Job.load(cosmics_job)
    (tmp_path / "extra.toml").write_text(textwrap.dedent(layer_extra))
    (tmp_path / "cat.toml").write_text(textwrap.dedent("""
        [catalog]
        name = "t"
        data_dir = "some/dir"
        file_pattern = "tree_Run{run}.root"
        [runs.1]
        [runs.2]
        file = "other/tree_Run2.root"
        first2process = 5
        nmax2process = 7
        """) + textwrap.dedent(catalog_extra))
    layers = ", ".join(f'"{p}"' for p in cur.layers + [tmp_path / "extra.toml"])
    jp = tmp_path / "job.toml"
    jp.write_text(f'[job]\nname = "t"\nlayers = [{layers}]\ncatalog = "cat.toml"\nruns = [1]\n' + textwrap.dedent(job_extra))
    return jp


def test_catalog_file_pattern_and_entries(tmp_path, cosmics_job):
    jp = _write(tmp_path, cosmics_job)
    c1 = load(jp, run=1, data_root="/d")
    c2 = load(jp, run=2, data_root="/d")
    assert c1["inputfile"] == "/d/some/dir/tree_Run1.root" and c1["first2process"] == 0
    assert c2["inputfile"] == "/d/other/tree_Run2.root" and (c2["first2process"], c2["nmax2process"]) == (5, 7)


def test_priority_layer_catalog_job_cli(tmp_path, cosmics_job):
    jp = _write(tmp_path, cosmics_job,
                layer_extra="[FIT]\nfit_theta2_pMeV = 1\n[CUTS]\ncut_dk_algn_dxmin = 11.0\n",
                catalog_extra="[runs.1.overrides.FIT]\nfit_theta2_pMeV = 2\n",
                job_extra="[CUTS]\ncut_dk_algn_dxmin = 12.0\n")
    cfg = load(jp, run=1)
    assert cfg["fit_theta2_pMeV"] == 2.0          # the run's override beats the layers
    assert cfg["cut_dk_algn_dxmin"] == 12.0             # the job beats the layers
    assert load(jp, run=2)["fit_theta2_pMeV"] == 1.0  # only run 1 has the override
    assert load(jp, run=1, set_items=["CUTS.cut_dk_algn_dxmin=13.0"])["cut_dk_algn_dxmin"] == 13.0


def test_run_keys_are_not_allowed_in_layers(tmp_path, cosmics_job):
    jp = _write(tmp_path, cosmics_job, layer_extra="[RUN]\nnmax2process = 3\n")
    with pytest.raises(ConfigError, match="per run"):
        load(jp, run=1)


def test_unknown_keys_and_entries(tmp_path, cosmics_job):
    with pytest.raises(ConfigError, match="unknown key FIT.fit_typo"):
        load(_write(tmp_path, cosmics_job, layer_extra="[FIT]\nfit_typo = 1\n"), run=1)
    with pytest.raises(ConfigError, match="unknown entries"):
        load(_write(tmp_path, cosmics_job, catalog_extra="[runs.3]\nfiel = 'x'\n"), run=1)


def test_missing_required_key(tmp_path, cosmics_job):
    jp = tmp_path / "job.toml"
    jp.write_text('[job]\nname = "t"\nlayers = []\n')
    with pytest.raises(ConfigError, match="missing required keys"):
        load(jp, inputfile="x.root", run=None)


def test_explicit_input_file(cosmics_job):
    cfg = load(cosmics_job, run=53, inputfile="/abs/tree_Run53.root", first=2, nmax=3)
    assert (cfg["inputfile"], cfg["first2process"], cfg["nmax2process"]) == ("/abs/tree_Run53.root", 2, 3)


def test_catalog_wide_overrides(tmp_path, cosmics_job):
    jp = _write(tmp_path, cosmics_job,
                layer_extra="[FIT]\nfit_theta2_pMeV = 1\n",
                catalog_extra="[runs.1.overrides.FIT]\nfit_theta2_pMeV = 2\n[overrides.FIT]\nfit_theta2_pMeV = 3\n")
    assert load(jp, run=1)["fit_theta2_pMeV"] == 2.0   # the run's own override beats the catalog-wide one
    assert load(jp, run=2)["fit_theta2_pMeV"] == 3.0   # the catalog-wide one beats the layers
    c = load(jp, run=2)
    assert c.sources["FIT.fit_theta2_pMeV"].startswith("catalog")


def test_unknown_catalog_table(tmp_path, cosmics_job):
    with pytest.raises(ConfigError, match="unknown tables"):
        load(_write(tmp_path, cosmics_job, catalog_extra="[override.FIT]\nfit_theta2_pMeV = 3\n"), run=1)


def test_moved_and_removed_keys_22dec():
    """CLUSTERSMULT is now SEED.seed_cls_mult_* (the map keeps cls_mult_*, which the seeder reads); the cluster
    errors are in CLUSTER (default: a constant 5 um); MULTIRUN.runnums is gone."""
    from wtracker.config.resolve import DROPPED_KEYS
    from wtracker.config.schema import BY_PATH
    from pathlib import Path
    CONFIG = Path(__file__).resolve().parents[2] / "config"
    jp = CONFIG / "jobs" / "eli_beam_sep2026_merged.toml"
    cfg = load(jp, run=1270, set_items=["SEED.seed_cls_mult_low=50"])
    assert cfg["cls_mult_low"] == 50 and cfg["cls_mult_inf"] == 50000 and "seed_cls_mult_low" not in cfg.map
    assert "runnums" not in cfg.map and DROPPED_KEYS == {"runnums", "cut_ROI_xmin", "cut_ROI_xmax", "cut_ROI_ymin", "cut_ROI_ymax"}
    assert BY_PATH["CLUSTER.use_const_clserr_for_algnmnt"].default == 0.005
    assert BY_PATH["CLUSTER.use_large_clserr_for_algnmnt"].default is False
    assert cfg["use_const_clserr_for_algnmnt"] == 0.005 and cfg.sources["CLUSTER.use_const_clserr_for_algnmnt"] == "default"
    for job, run in (("e320_jun2026", 943), ("e320_feb2025", 502), ("e320_mc_jun2026_HT1500", 60), ("eli_cosmics_dec2025_synced_wmatmap_2200MeV", 53)):
        c = load(CONFIG / "jobs" / f"{job}.toml", run=run)   # user, 22 Dec: 5 um in every job, E320 data included
        assert c["use_const_clserr_for_algnmnt"] == 0.005 and c.sources["CLUSTER.use_const_clserr_for_algnmnt"] == "default"
    for old, msg in (("CLUSTERSMULT.cls_mult_low=5", "is now SEED.seed_cls_mult_low"),
                     ("ALIGNMENT.use_const_clserr_for_algnmnt=0.01", "is now CLUSTER.use_const_clserr_for_algnmnt"),
                     ("MULTIRUN.runnums=[1]", "MULTIRUN.runnums was removed")):
        with pytest.raises(ConfigError, match=msg):
            load(jp, run=1270, set_items=[old])


def test_world_window_and_optional_cuts_22dec(tmp_path, config_root, cosmics_job):
    """User, 22 Dec 2026: GLOBALALIGNMENT is GLOBALIGNMENT; WINDOW and BEAMPIPE are WORLD.world_* and optional (the
    ELI setups leave them out); a cut is applied only when its switch is on, and a job may leave a cut out with its
    keys (the ELI profiles leave out the butterfly and its Btrfly stage)."""
    from wtracker.config.resolve import OPTIONAL_MAP_KEYS
    from wtracker.geometry import Geometry
    eli = load(cosmics_job, run=53)
    geo = Geometry(eli)
    assert "zWindow" not in eli.map and "Rpipe" not in eli.map and "cut_RoI_btrfly_xcenter" not in eli.map
    assert not geo.has_window and not geo.has_pipe and geo.window_bounds() is None and geo.window_outline() == []
    assert geo.track_at_extremes([0., 0.01, 0., 0.02])[2] is None      # no window point
    assert "Btrfly" not in eli["cuts"] and eli["cut_RoI_btrfly"] is False and eli["cut_spot"] is False
    e320 = load(config_root / "jobs" / "e320_jun2026.toml", run=943)
    assert e320["zWindow"] == 0.0 and e320["yZero2PipeTop"] == 51.65 and e320.sources["WORLD.world_zWindow"] != "default"
    assert Geometry(e320).has_window and Geometry(e320).has_pipe
    assert {"zWindow", "Rpipe", "cut_spot_xcenter", "cut_RoI_btrfly_xcenter"} <= OPTIONAL_MAP_KEYS
    # a switched-on cut needs its keys; the butterfly needs its stage; the window goes as a whole; known stages only
    for sets, msg in ((["CUTS.cut_spot=true"], "cut_spot is on but cut_spot_radius_x, .* are not set"),
                      (["CUTS.cut_theta2=true", "FIT.fit_fixtheta2=false"], "cut_theta2 is on but cut_theta2_max is not set"),
                      (["CUTS.cut_windowaprtr=true"], "cut_windowaprtr is on but WORLD|world_zWindow"),
                      (["WORLD.world_zWindow=10"], "the window needs all of"),
                      (['CUTS.cuts=["All", "Geo", "Foo"]'], "unknown stage"),
                      (['CUTS.cuts=["All", "Geo", "Geo"]'], "twice")):
        with pytest.raises(ConfigError, match=msg):
            load(cosmics_job, run=53, set_items=sets)
    spot = ["CUTS.cut_spot=true", "CUTS.cut_spot_radius_x=1", "CUTS.cut_spot_radius_y=2", "CUTS.cut_spot_xcenter=0",
            "CUTS.cut_spot_ycenter=0"]
    with pytest.raises(ConfigError, match="cut_spot is on but zDipoleExit is not set"):   # the spot is at the dipole exit
        load(cosmics_job, run=53, set_items=spot)
    cfg = load(config_root / "jobs" / "e320_jun2026.toml", run=943, set_items=spot)
    assert cfg["cut_spot"] and cfg["cut_spot_radius_y"] == 2.0
    ht = config_root / "jobs" / "e320_jun2026_HT1500.toml"
    assert load(ht, run=943)["cut_RoI_btrfly"] is True
    with pytest.raises(ConfigError, match='no "Btrfly" stage'):
        load(ht, run=943, set_items=['CUTS.cuts=["All", "Geo"]'])
    load(ht, run=943, set_items=['CUTS.cuts=["All", "Geo"]', "CUTS.cut_RoI_btrfly=false"])
    # E320 needs the pipe top (the global y offset)
    jp = _write(tmp_path, cosmics_job, layer_extra='[RUN]\nfacility = "E320"\n')
    with pytest.raises(ConfigError, match="E320 needs WORLD.world_yZero2PipeTop"):
        load(jp, run=1)
    # the old names
    for old, msg in (("GLOBALALIGNMENT.global_corr_dx=0", "is now GLOBALIGNMENT.global_corr_dx"),
                     ("WINDOW.zWindow=1", "is now WORLD.world_zWindow"),
                     ("BEAMPIPE.Rpipe=1", "is now WORLD.world_Rpipe")):
        with pytest.raises(ConfigError, match=msg):
            load(cosmics_job, run=53, set_items=[old])


def test_dipole_optional_and_roi_removed_23dec(tmp_path, config_root, cosmics_job):
    """User, 23 Dec 2026: the [DIPOLE] keys are optional (the ELI setups leave them out; E320 needs them; all twelve or
    none); CUTS.cut_ROI_* (never read) are removed."""
    from wtracker.config.resolve import OPTIONAL_MAP_KEYS
    from wtracker.config.schema import DIPOLE_KEYS
    from wtracker.geometry import Geometry
    eli = load(cosmics_job, run=53)
    geo = Geometry(eli)
    assert not any(k in eli.map for k in DIPOLE_KEYS) and set(DIPOLE_KEYS) <= OPTIONAL_MAP_KEYS
    assert not geo.has_dipole and geo.dipole_exit_bounds() is None and geo.dipole_flange_bounds() is None
    assert geo.dipole_outline() == [] and geo.track_at_extremes([0., 0.01, 0., 0.02])[3:] == (None, None)
    e320 = load(config_root / "jobs" / "e320_jun2026.toml", run=943)
    assert Geometry(e320).has_dipole and all(k in e320.map for k in DIPOLE_KEYS)
    assert None not in Geometry(e320).track_at_extremes([0., 0.01, 0., 0.02])[3:]
    for sets, msg in ((["DIPOLE.zDipoleExit=100"], "the dipole needs all of the \\[DIPOLE\\] keys or none"),
                      (["CUTS.cut_dipoleaprtr=true"], "cut_dipoleaprtr is on but zDipoleExit, xDipoleExitMin"),
                      (["CUTS.cut_flangeaprtr=true"], "cut_flangeaprtr is on but zFlangeExit"),
                      (["CUTS.cut_strip=true", "CUTS.cut_strip_xcenter=0", "CUTS.cut_strip_ycenter=0",
                        "CUTS.cut_strip_xwidth=1", "CUTS.cut_strip_ywidth=1"], "cut_strip is on but zDipoleExit is not set"),
                      (["CUTS.cut_ROI_xmin=0"], "CUTS.cut_ROI_xmin was removed")):
        with pytest.raises(ConfigError, match=msg):
            load(cosmics_job, run=53, set_items=sets)
    jp = _write(tmp_path, cosmics_job, layer_extra='[RUN]\nfacility = "E320"\n[WORLD]\nworld_yZero2PipeTop = 51.65\n')
    with pytest.raises(ConfigError, match="E320 needs the \\[DIPOLE\\] keys"):
        load(jp, run=1)


def _drop_table(text: str, section: str) -> str:
    import re
    return re.sub(rf"(?ms)^\[{section}\]\n.*?(?=^\[(?!{section}\.)|\Z)", "", text)


def test_beamquality_and_noise_optional_23dec(tmp_path, config_root):
    """User, 23 Dec 2026: [BEAMQUALITY] is optional (cosmics need no beam-quality windows) and [NOISE] too (beam runs
    skip the noise mask); each all or none, and [NOISE] is needed when the mask is applied."""
    import shutil
    from wtracker.config.resolve import OPTIONAL_MAP_KEYS
    from wtracker.config.schema import BEAMQUALITY_KEYS, NOISE_KEYS
    from wtracker.errors import WTrackerError
    from wtracker.reco.pixels import load_noise_mask
    d = tmp_path / "config"
    shutil.copytree(config_root, d, ignore=shutil.ignore_patterns(".backup"))
    for prof, secs in (("eli_beam", ("NOISE", "BEAMQUALITY")), ("eli_cosmics", ("BEAMQUALITY",))):
        p = d / "profiles" / f"{prof}.toml"
        t = p.read_text()
        for s in secs:
            t = _drop_table(t, s)
            assert f"\n[{s}]\n" not in "\n" + t     # no such table (a comment may name it)
        p.write_text(t)
    assert set(NOISE_KEYS) | set(BEAMQUALITY_KEYS) <= OPTIONAL_MAP_KEYS and len(BEAMQUALITY_KEYS) == 18
    beam = load(d / "jobs" / "eli_beam_sep2026_merged.toml", run=1270)
    assert not any(k in beam.map for k in NOISE_KEYS + BEAMQUALITY_KEYS) and beam["maxocc"] == 1e7 and beam["skipmasking"]
    with pytest.raises(WTrackerError, match="the noise mask needs the \\[NOISE\\] keys"):
        load_noise_mask(tmp_path / "none.root", beam)
    cos = load(d / "jobs" / "eli_cosmics_dec2025_synced_wmatmap_2200MeV.toml", run=53)
    assert "toro_direction" not in cos.map and cos["nSigma"] > 0 and not cos["skipmasking"]
    for job, run, sets, msg in (
            ("eli_beam_sep2026_merged", 1270, ["NOISE.nSigma=3"], "the noise mask needs all of the \\[NOISE\\] keys or none"),
            ("eli_beam_sep2026_merged", 1270, ["RUN.skipmasking=false"], "skipmasking is off .* no \\[NOISE\\]"),
            ("eli_cosmics_dec2025_synced_wmatmap_2200MeV", 53, ['BEAMQUALITY.toro_direction="both"'],
             "needs all of the \\[BEAMQUALITY\\] windows and directions or none")):
        with pytest.raises(ConfigError, match=msg):
            load(d / "jobs" / f"{job}.toml", run=run, set_items=sets)


def test_no_butterfly_for_cosmics_23dec(tmp_path):
    """The butterfly is a beam shape: a cosmics job cannot switch it on (the user, 23 Dec 2026), and the editor does
    not list its keys."""
    import shutil
    from pathlib import Path
    from wtracker.config import load
    from wtracker.web import api
    cfgdir = tmp_path / "config"
    shutil.copytree(Path(__file__).resolve().parents[2] / "config", cfgdir, ignore=shutil.ignore_patterns(".backup"))
    jp = cfgdir / "jobs" / "eli_cosmics_dec2025_synced_wmatmap_2200MeV.toml"
    with pytest.raises(ConfigError, match="butterfly cut is for beam runs"):
        load(jp, run=53, set_items=["CUTS.cut_RoI_btrfly=true"])
    v = api.job_view(jp, 53, cfgdir)
    assert not [k for k in v["keys"] if "btrfly" in k["path"] or "butterfly" in k["path"]]
    beam = api.job_view(cfgdir / "jobs" / "e320_jun2026.toml", 943, cfgdir)
    assert [k for k in beam["keys"] if k["path"] == "CUTS.cut_RoI_btrfly"]
