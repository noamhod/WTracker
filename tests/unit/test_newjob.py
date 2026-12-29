"""The "+ New job" form of `wtracker web` (user, 23 Dec 2026): a brand new job, block by block."""
import shutil
from pathlib import Path

import pytest

from wtracker.config import load, newjob
from wtracker.errors import ConfigError
from wtracker.geometry import Geometry

REPO = Path(__file__).resolve().parents[2]


@pytest.fixture
def cfgdir(tmp_path):
    d = tmp_path / "config"
    shutil.copytree(REPO / "config", d, ignore=shutil.ignore_patterns(".backup"))
    return d


def _from(opts, layer, stem):
    return {b["section"]: stem for b in opts["layers"][layer]["blocks"] if stem in b["files"]}


def test_options_mark_the_needed_blocks(cfgdir):
    o = newjob.options(cfgdir)
    setup = {b["section"]: b for b in o["layers"]["setup"]["blocks"]}
    assert setup["CHIP"]["mandatory"] and not setup["DIPOLE"]["mandatory"] and "E320 needs it" in setup["DIPOLE"]["note"]
    assert setup["DIPOLE"]["files"] == [f for f in o["layers"]["setup"]["files"] if f.startswith("e320_")]
    assert not setup["DIPOLE"]["defaults"]          # all its keys have no default: "defaults" would be no dipole
    prof = {b["section"]: b for b in o["layers"]["profile"]["blocks"]}
    assert prof["SEED"]["mandatory"] and prof["PLOT"]["defaults"] and "COMBINE" not in prof
    # optional since 23 Dec 2026 (the user): cosmics need no beam-quality windows, beam runs no noise mask
    assert not prof["BEAMQUALITY"]["mandatory"] and "beam-quality" in prof["BEAMQUALITY"]["note"]
    assert not prof["NOISE"]["mandatory"] and "skipmasking" in prof["NOISE"]["note"]
    assert [b["section"] for b in o["layers"]["alignment"]["blocks"]] == ["ALIGNMENT", "GLOBALIGNMENT"]
    cat = next(c for c in o["catalogs"] if c["name"] == "eli_beam_sep2026_merged")
    assert cat["file_pattern"] == "tree_Run{run}.root" and cat["data_dir"].endswith("runs")
    assert next(c for c in o["catalogs"] if c["name"] == "e320_jun2026")["override_sections"] == ["BEAMQUALITY"]
    job = next(j for j in o["jobs"] if j["name"] == "e320_jun2026")
    assert job["setup"] == "e320_jun2026" and job["profile"] == "e320_beam_2026" and job["catalog"] == "e320_jun2026"


def test_eli_job_with_a_dipole(cfgdir):
    """The user's example: the ELI beam setup with the dipole of an E320 setup, not aligned yet, new runs."""
    o = newjob.options(cfgdir)
    spec = {"name": "eli_dipole", "description": "ELI with a dipole",
            "layers": {"setup": {"blocks": _from(o, "setup", "eli_beam_sep2026") | {"DIPOLE": "e320_jun2026"}},
                       "profile": {"blocks": _from(o, "profile", "eli_beam") | {"PLOT": "@defaults"}},
                       "alignment": {"blocks": {"ALIGNMENT": "@zeros", "GLOBALIGNMENT": "@zeros"}}},
            "catalog": {"new": {"data_dir": "data/eli_x", "file_pattern": "tree_Run{run}.root", "runs": "5-6"}}}
    log = []
    jp = newjob.create(cfgdir, spec, log.append)
    assert jp == cfgdir / "jobs" / "eli_dipole.toml" and "updated keys.toml" in log
    assert sorted(p.relative_to(cfgdir).as_posix() for p in cfgdir.glob("*/eli_dipole.toml")) == [
        "alignment/eli_dipole.toml", "jobs/eli_dipole.toml", "profiles/eli_dipole.toml", "runs/eli_dipole.toml",
        "setups/eli_dipole.toml"]
    cfg = load(jp, run=6)
    assert cfg["facility"] == "ELI-NP" and Geometry(cfg).has_dipole and cfg["inputfile"].endswith("data/eli_x/tree_Run6.root")
    zero = {p: 0.0 for p in ("dx", "dy", "dz", "theta", "tiltx", "tilty")}
    assert all(v == zero for v in cfg["misalignment"].values())        # all zero: every constant, no alignment assumed
    assert cfg.values["stavepivot"] == {0: [0.0, 27.4, 60.0], 1: [0.05, 0.0, 27.2]}   # the stave centres (3 chips each)
    assert all(cfg.values[k] == {0: 0.0, 1: 0.0} for k in ("deltax", "deltay", "deltaz", "deltathetax", "deltathetay", "deltathetaz"))
    assert not any(m["on"] for m in cfg["stave_move"].values()) and cfg["global_corr_dx"] == 0.0
    assert "[DIPOLE] from setups/e320_jun2026.toml" in (cfgdir / "setups" / "eli_dipole.toml").read_text()
    cat = (cfgdir / "runs" / "eli_dipole.toml").read_text()                 # every run with its event range
    assert cat.count("first2process = 0\nnmax2process = 0\n") == 2
    with pytest.raises(ConfigError, match="exists"):
        newjob.create(cfgdir, spec)


def test_e320_job_takes_beamquality_from_the_catalog(cfgdir):
    o = newjob.options(cfgdir)
    spec = {"name": "e320_new",
            "layers": {"setup": {"blocks": _from(o, "setup", "e320_jun2026")},
                       "profile": {"blocks": _from(o, "profile", "e320_beam_2026") | {"BEAMQUALITY": "@catalog"}},
                       "alignment": {"share": "e320_jun2026"}},
            "catalog": {"new": {"data_dir": "data/x", "file_pattern": "tree_Run{run}.root", "runs": "990",
                                "overrides_from": "e320_jun2026"}}}
    files = newjob.build(cfgdir, spec)
    assert "alignment/e320_new.toml" not in files and "[overrides.BEAMQUALITY]" in files["runs/e320_new.toml"]
    newjob.check(cfgdir, files)
    bad = dict(spec, catalog={"new": dict(spec["catalog"]["new"], overrides_from="")})
    with pytest.raises(ConfigError, match=r"no \[overrides.BEAMQUALITY\]"):
        newjob.build(cfgdir, bad)
    nodip = {**spec, "layers": {**spec["layers"], "setup": {"blocks": {k: v for k, v in _from(o, "setup", "e320_jun2026").items() if k != "DIPOLE"}}}}
    with pytest.raises(ConfigError, match=r"does not resolve for run 990.*E320 needs the \[DIPOLE\]"):
        newjob.create(cfgdir, nodip)
    assert not list(cfgdir.glob("*/e320_new.toml"))          # nothing written


def test_shared_layers_and_catalog(cfgdir):
    spec = {"name": "eli_variant", "layers": {"setup": {"share": "eli_beam_sep2026"}, "profile": {"share": "eli_beam"},
                                             "alignment": {"share": "eli_cosmics_dec2025_synced_wmatmap_2200MeV"}},
            "catalog": {"share": "eli_beam_sep2026_merged", "runs": "all"}}
    files = newjob.build(cfgdir, spec)
    assert list(files) == ["jobs/eli_variant.toml"] and "runs = [1270, 1271]" in files["jobs/eli_variant.toml"]
    newjob.check(cfgdir, files)
    for change, msg in (({"name": "bad name"}, "bad job name"),
                        ({"catalog": {"share": "eli_beam_sep2026_merged", "runs": "99"}}, "has no run 99"),
                        ({"layers": {**spec["layers"], "profile": {"blocks": {"RUN": "eli_beam"}}}}, r"profile \[SEED\] is needed"),
                        ({"catalog": {"new": {"runs": "1-2"}}}, "file pattern")):
        with pytest.raises(ConfigError, match=msg):
            newjob.build(cfgdir, {**spec, **change})


def test_cosmics_job_without_beamquality_and_beam_job_without_noise(cfgdir):
    """23 Dec 2026, the user: [BEAMQUALITY] and [NOISE] are optional; NOISE is needed only with the noise mask on."""
    o = newjob.options(cfgdir)
    al = {"share": "eli_cosmics_dec2025_synced_wmatmap_2200MeV"}
    cos = {"name": "cos_nobq", "layers": {"setup": {"share": "eli_cosmics_dec2025"}, "alignment": al,
                                          "profile": {"blocks": {k: v for k, v in _from(o, "profile", "eli_cosmics").items() if k != "BEAMQUALITY"}}},
           "catalog": {"share": "eli_cosmics_dec2025_synced_wmatmap_2200MeV", "runs": "all"}}
    files = newjob.build(cfgdir, cos)
    assert "[BEAMQUALITY]" not in files["profiles/cos_nobq.toml"]
    newjob.check(cfgdir, files)
    nonoise = {**cos, "name": "cos_nonoise", "layers": {**cos["layers"], "profile": {"blocks": {k: v for k, v in _from(o, "profile", "eli_cosmics").items() if k != "NOISE"}}}}
    with pytest.raises(ConfigError, match=r"skipmasking is off .* no \[NOISE\]"):     # the cosmics mask the noisy pixels
        newjob.check(cfgdir, newjob.build(cfgdir, nonoise))
    beam = {"name": "beam_nonoise", "layers": {"setup": {"share": "eli_beam_sep2026"}, "alignment": al,
                                               "profile": {"blocks": {k: v for k, v in _from(o, "profile", "eli_beam").items() if k not in ("NOISE", "BEAMQUALITY")}}},
            "catalog": {"share": "eli_beam_sep2026_merged", "runs": "1270"}}
    newjob.check(cfgdir, newjob.build(cfgdir, beam))      # skipmasking = true: no noise threshold needed
