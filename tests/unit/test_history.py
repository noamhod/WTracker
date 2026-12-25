"""Where a job's alignment comes from (alignment.history): the layer headers, the chain behind a layer, the parts of
the constants and who set them (the banner of the command card, the user, 24 Dec 2026)."""
import shutil
from pathlib import Path

import pytest

from wtracker.alignment import history
from wtracker.alignment.adopt import adopt_in_place
from wtracker.config import load
from wtracker.config.job import Job

REPO = Path(__file__).resolve().parents[2]
JOB = "e320_jun2026"


@pytest.fixture
def cfgdir(tmp_path):
    d = tmp_path / "config"
    shutil.copytree(REPO / "config", d)
    return d


def test_the_header_formats():
    h = history.parse_header([
        "alignment iteration 2 of job J: adopted on 2026-12-23 23:27 from /o/J/alignment/iter1/chips_refALPIDE_0/x_alignment.toml",
        "(the job's alignment before: alignment/J/iter1.toml)",
        "alignment chips_refALPIDE_0_alltrks",
        "written by `wtracker align chips` on 2026-12-23 23:09 from job J (layers: a.toml, b.toml, iter1.toml), runs 1304, 1305, 1306",
        "axes2align = xyztheta, references: ALPIDE_0"])
    assert h["adopt"] == {"iteration": 2, "job": "J", "date": "2026-12-23 23:27",
                          "src": "/o/J/alignment/iter1/chips_refALPIDE_0/x_alignment.toml"}
    assert h["before"] == "alignment/J/iter1.toml"
    f = h["fit"]
    assert (f["step"], f["job"], f["runs"], f["axes"], f["ref"], f["iteration"]) == \
        ("chips", "J", [1304, 1305, 1306], "xyztheta", ["ALPIDE_0"], 1)          # the iteration from the fit's folder
    assert history.fit_label(f) == ("chip fit (xyztheta, reference ALPIDE_0) on runs 1304-1306 of job J at its "
                                    "iteration 1, 2026-12-23 23:09")
    s = history.parse_header(["written by `wtracker align staves` on 2026-12-20 10:00 from job E, runs 53, 54: stave 1 moved, stave 0 fixed"])["fit"]
    assert (s["step"], s["moved"], s["fixed"], s["runs"]) == ("staves", "1", "0", [53, 54])
    assert history.parse_header(["imported from the old conf/x.txt"])["import"] == "conf/x.txt"
    n = history.parse_header(["made by `wtracker web` (new job) on 2026-12-23 16:29, block by block:",
                              "  [ALIGNMENT] from alignment/e320_jun2026.toml", "  [GLOBALIGNMENT] all zero (no alignment assumed)",
                              "edited in `wtracker web` on 2026-12-23 17:31: ALIGNMENT.misalignment: ALPIDE_1.dx = 0.0"])
    assert n["made"]["blocks"] == {"ALIGNMENT": "from alignment/e320_jun2026.toml",
                                   "GLOBALIGNMENT": "all zero (no alignment assumed)"}
    assert n["edits"] == [{"date": "2026-12-23 17:31", "what": "ALIGNMENT.misalignment: ALPIDE_1.dx = 0.0"}]
    assert history.axes_parts("xytheta") == ["single-stave"] and history.axes_parts("tiltxtilty") == ["tilts"]
    assert history.edit_parts("ALIGNMENT.deltax = 0.1, GLOBALIGNMENT.global_corr_dx = 0.2, ALIGNMENT.misalignment: "
                              "ALPIDE_2.tilty = 0.001") == ["cross-staves", "tilts", "global"]
    assert history.src_iteration("/o/J/alignment/chips_refnone/x.toml") == 0


def test_the_chain_of_an_adopted_fit_and_of_a_job_that_borrows_it(cfgdir, tmp_path):
    """A fit (with its record) adopted in place: iteration 1 of the job, based on the fit's data and on the layer
    before; another job on the same layer says whose alignment it is."""
    jp = cfgdir / "jobs" / f"{JOB}.toml"
    cfg = load(jp, run=943, set_items=["CUTS.cut_chi2dof=[0.5, 3]"])
    body = (cfgdir / "alignment" / f"{JOB}.toml").read_text()
    fit = tmp_path / "out" / JOB / "alignment" / "chips_refALPIDE_0" / "chips_refALPIDE_0_alltrks_alignment.toml"
    fit.parent.mkdir(parents=True)
    rec = history.fit_record(cfg, "chips", [943, 945], axes="xytheta", ref=["ALPIDE_0"])
    fit.write_text(f"# alignment chips_refALPIDE_0_alltrks\n# {rec}\n{body}")
    f = history.parse_header([rec])["fit"]
    assert f["base"] == f"alignment/{JOB}.toml" and f["iteration"] == 0 and f["set"] == {"cut_chi2dof": [0.5, 3.0]}
    adopt_in_place(fit, jp, tmp_path / "out", log=lambda *a: None)
    job = Job.load(jp)
    st = history.status(job, load(jp, run=943), cfgdir)
    assert st["own"] and st["headline"] == "iteration 1 of this job" and st["layer"] == f"alignment/{JOB}/iter1.toml"
    assert [c["file"] for c in st["chain"]] == [f"alignment/{JOB}/iter1.toml", f"alignment/{JOB}.toml"]
    assert st["chain"][0]["iteration"] == 1 and st["chain"][1]["origin"].startswith("imported from the old conf/")
    parts = {p["part"]: p for p in st["parts"]}
    assert parts["single-stave"]["value"].startswith("4 of 5 chips moved")
    assert "iteration 1 adopted on" in parts["single-stave"]["by"]
    assert ("chip fit (xytheta, reference ALPIDE_0) on runs 943,945 of job e320_jun2026 at its iteration 0 with "
            "cut_chi2dof = [0.5, 3.0] for the fit") in parts["single-stave"]["by"]
    assert parts["cross-staves"]["value"] == "- (one stave)" and parts["cross-staves"]["by"] == ""
    assert parts["tilts"]["value"] == "none" and parts["global"]["value"] == "none"
    # a job that runs on another job's alignment
    other = cfgdir / "jobs" / "e320_jun2026_HT1500.toml"
    st = history.status(Job.load(other), load(other, run=943), cfgdir)
    assert not st["own"] and st["headline"] == "the alignment of job e320_jun2026; this job is at its own iteration 0"
    # the ELI beam data on the cosmics alignment: all four parts but the global one, imported
    eli = cfgdir / "jobs" / "eli_beam_sep2026_merged.toml"
    st = history.status(Job.load(eli), load(eli, run=1270), cfgdir)
    assert st["owner"] == "eli_cosmics_dec2025_synced_wmatmap_2200MeV" and not st["own"]
    parts = {p["part"]: p for p in st["parts"]}
    assert parts["cross-staves"]["value"] == "stave 1 moved" and "tilted" in parts["tilts"]["value"]
    assert parts["tilts"]["by"].startswith("alignment/eli_cosmics_dec2025_synced_wmatmap_2200MeV.toml: imported")
