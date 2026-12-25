"""The fit's printout at the end of the alignment layer (alignment/fitlog.py; the user, 25 Dec 2026): everything the
fit printed goes in as comments, the constants are unchanged, and `align adopt` carries the block into the job."""
import shutil
import tomllib
from pathlib import Path

from wtracker.alignment import history
from wtracker.alignment.adopt import adopt_in_place, file_header
from wtracker.alignment.fitlog import POINTER, FitLog, comment_block
from wtracker.config import toml_io
from wtracker.config.legacy import _subtables

REPO = Path(__file__).resolve().parents[2]
J = "e320_jun2026"


def test_the_log_passes_every_line_on_and_records_it():
    seen = []
    log = FitLog(seen.append)
    log("Tracks used: 114")
    log("\n----\nParameters: [1 2\n 3 4]")
    assert seen == ["Tracks used: 114", "\n----\nParameters: [1 2\n 3 4]"]
    assert log.lines == ["Tracks used: 114", "", "----", "Parameters: [1 2", " 3 4]"]


def test_the_block_is_comments_and_names_no_machine_folder(tmp_path):
    out = tmp_path / "out"
    block = comment_block("the fit", ["", f"output: {out}/J/alignment/x.pdf", "Success?     True", "", ""], out)
    assert block == "\n# ======== the fit ========\n# output: <output_root>/J/alignment/x.pdf\n# Success?     True\n"
    assert tomllib.loads(block) == {}


def test_adopt_carries_the_report_and_the_constants_are_unchanged(tmp_path):
    shutil.copytree(REPO / "config", tmp_path / "config")
    cdir, out = tmp_path / "config", tmp_path / "out"
    d = toml_io.read(cdir / "alignment" / f"{J}.toml")
    d["ALIGNMENT"]["misalignment"]["ALPIDE_1"] = {"dx": 0.0123, "dy": -0.002, "theta": 0.0003}
    fit = out / J / "alignment" / "chips_refALPIDE_0" / "chips_refALPIDE_0_alltrks_alignment.toml"
    fit.parent.mkdir(parents=True)
    header = ("alignment chips_refALPIDE_0_alltrks\nwritten by `wtracker align chips` on 2026-12-25 12:00 from job "
              f"{J} (layers: a.toml), runs 943\naxes2align = xytheta, references: ALPIDE_0\n" + POINTER)
    report = comment_block("the fit: what `wtracker align chips` printed",
                           ["Tracks used: 500", "Success?     True", "Minuit status of the best minimum: valid=True, EDM=1e-06",
                            "  ALPIDE_1   dx     +1.2e-02 +- 6.0e-04  ->  +1.230000e-02"], out)
    fit.write_text(toml_io.dumps(d, header=header, subtable_keys=_subtables(d)) + report)
    assert tomllib.loads(fit.read_text())["ALIGNMENT"]["misalignment"]["ALPIDE_1"]["dx"] == 0.0123
    layer, _ = adopt_in_place(fit, cdir / "jobs" / f"{J}.toml", output_root=out, log=lambda *a: None)
    text = layer.read_text()
    assert text.endswith(report) and "# Tracks used: 500" in text and "# Minuit status of the best minimum" in text
    assert tomllib.loads(text)["ALIGNMENT"]["misalignment"]["ALPIDE_1"]["dx"] == 0.0123
    h = history.parse_header(file_header(layer))     # the header the history reads is untouched by the report
    assert h["adopt"]["iteration"] == 1 and h["fit"]["step"] == "chips" and h["fit"]["axes"] == "xytheta"
