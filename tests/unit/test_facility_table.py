"""config/facilities.toml (the user, 29 Dec 2026): the facilities are a table, not E320/ELI in the code. ELI is now
ELI-NP (the old name still read), WLAB (the Weizmann lab) is added, and a config folder can add its own (ELI-BL)."""
import shutil
from pathlib import Path

import pytest

from wtracker.config import facilities, load
from wtracker.errors import ConfigError, WTrackerError
from wtracker.io.runs import format_run_number

REPO = Path(__file__).resolve().parents[2]
E320_JOB = REPO / "config" / "jobs" / "e320_jun2026.toml"


def test_the_shipped_facilities_keep_what_the_code_did_for_e320_and_eli():
    """The E320 and ELI-NP tables reproduce the old hard-coded branches exactly."""
    e, n = facilities.find("E320"), facilities.find("ELI-NP")
    assert (e.beam_line, e.chip_pads, e.track_slopes_x, e.track_slopes_y, e.material_layers, e.wall_page, e.run_digits) == \
        (True, "order", (-0.015, 0.015), (0.0, 0.05), False, False, (7, 7))
    assert (n.beam_line, n.chip_pads, n.chip_grid, n.track_slopes_x, n.track_slopes_y, n.material_layers, n.wall_page,
            n.run_digits) == (False, "number", (5, 2), (-0.25, 0.25), (-0.45, 0.45), True, True, (9, 10))
    assert e.boards("cosmics") and not e.boards("beam") and n.boards("beam") and n.boards("cosmics")
    assert facilities.find("ELI") is n                      # the old name
    assert facilities.names() == ["E320", "ELI-NP", "WLAB"]
    w = facilities.find("WLAB")
    assert not w.beam_line and w.chip_pads == "order" and w.boards("cosmics") and w.material_layers and not w.wall_page
    with pytest.raises(ConfigError, match="'CERN' is not in .*one of E320, ELI-NP, WLAB"):
        facilities.find("CERN")


def test_run_folders_as_the_old_code_named_them():
    for run in (0, 7, 53, 943, 999, 1000, 1270, 127010, 9999999):
        assert facilities.run_folder(run, (7, 7)) == format_run_number(run, "E320")
        assert facilities.run_folder(run, (9, 10)) == format_run_number(run, "ELI")
    assert facilities.run_folder(53, (9, 10)) == "run_000000053" and facilities.run_folder(1270, (9, 10)) == "run_0000001270"
    with pytest.raises(WTrackerError, match="7-digit"):
        facilities.run_folder(10 ** 7, (7, 7))


def test_jobs_resolve_their_facility(cosmics_job):
    eli = load(cosmics_job, run=53)
    assert eli["facility"] == "ELI-NP" and eli["chip_pads"] == "number" and eli["wall_page"] and eli["boards_in_displays"]
    assert eli["track_slopes"] == {"mx": (-0.25, 0.25), "my": (-0.45, 0.45)} and eli["run_digits"] == (9, 10)
    old = load(cosmics_job, run=53, set_items=["RUN.facility=ELI"])           # a file still saying ELI
    assert old["facility"] == "ELI-NP" and old.map == eli.map
    e = load(E320_JOB, run=943)
    assert e["beam_line"] and e["yGlobalOffset"] != e["yOffset0"] and not e["boards_in_displays"]
    # the same E320 setup as a WLAB one: no beam line, so the plain global offsets; the chips in order, the boards
    w = load(E320_JOB, run=943, set_items=["RUN.facility=WLAB"])
    assert w["facility"] == "WLAB" and not w["beam_line"] and w["chip_pads"] == "order" and w["boards_in_displays"]
    assert (w["xGlobalOffset"], w["yGlobalOffset"], w["zGlobalOffset"]) == (w["xOffset0"], w["yOffset0"], w["zOffset0"])
    assert w["fit_material_layers"] is True and w["run_digits"] == (7, 7)
    with pytest.raises(ConfigError, match="cut_bdt is the E320 dark-current BDT: it cannot be used for WLAB"):
        load(E320_JOB, run=943, set_items=["RUN.facility=WLAB", "CUTS.cut_bdt=true", 'CUTS.cut_bdt_model="x"'])


def test_a_config_folder_can_add_a_facility(tmp_path):
    cfg = tmp_path / "config"
    shutil.copytree(REPO / "config", cfg)
    text = (cfg / "facilities.toml").read_text()
    eli = text[text.index("[ELI-NP]"):text.index("[WLAB]")]
    (cfg / "facilities.toml").write_text(text + "\n" + eli.replace("[ELI-NP]", "[ELI-BL]").replace('aliases = ["ELI"]', "aliases = []")
                                         .replace("wall_page = true", "wall_page = false"))
    job = cfg / "jobs" / "eli_cosmics_dec2025_synced_wmatmap_2200MeV.toml"
    c = load(job, run=53, set_items=["RUN.facility=ELI-BL"])
    assert c["facility"] == "ELI-BL" and c["chip_pads"] == "number" and not c["wall_page"]
    assert facilities.names(cfg) == ["E320", "ELI-NP", "WLAB", "ELI-BL"]
    with pytest.raises(ConfigError, match="ELI-BL"):          # the repository's table does not have it
        load(REPO / "config" / "jobs" / job.name, run=53, set_items=["RUN.facility=ELI-BL"])


@pytest.mark.parametrize("change, match", [
    (('chip_pads = "order"', 'chip_pads = "rows"'), "chip_pads must be one of order, number"),
    (("wall_page = false\nrun_digits = [7, 7]\n\n[ELI-NP]", "run_digits = [7, 7]\n\n[ELI-NP]"), r"\[E320\]: missing wall_page"),
    (("beam_line = true", "beam_line = true\nbeamline = true"), "unknown beamline"),
    (("track_slopes_x = [-0.015, 0.015]", "track_slopes_x = 0.015"), "track_slopes_x must be two numbers"),
    (('aliases = ["ELI"]', 'aliases = ["E320"]'), "'E320' is used by both E320 and ELI-NP"),
])
def test_the_table_is_checked(tmp_path, change, match):
    text = (REPO / "config" / "facilities.toml").read_text()
    assert change[0] in text
    (tmp_path / "facilities.toml").write_text(text.replace(change[0], change[1], 1))
    with pytest.raises(ConfigError, match=match):
        facilities.load(tmp_path)
