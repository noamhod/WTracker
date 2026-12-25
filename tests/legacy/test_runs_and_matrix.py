"""Run-folder names, run numbers from file names, and the pixel-matrix bin numbers, against the old code / ROOT."""
import numpy as np
import pytest

from wtracker.io import runs
from wtracker.reco.pixels import PixelMatrix

from .oldcode import have_legacy, old, old_text, use_old_config

pytestmark = [pytest.mark.legacy, pytest.mark.root,
              pytest.mark.skipif(not have_legacy(), reason="the old code not found (legacy_root in local.toml)")]

RUNS = [0, 1, 9, 10, 99, 100, 943, 999, 1000, 1270, 9999, 10000, 127010, 999999, 1000000, 9999999]


@pytest.mark.parametrize("job,run", [("e320_jun2026.toml", 943), ("eli_cosmics_dec2025_synced_wmatmap_2200MeV.toml", 53)])
def test_run_names(job, run, tmp_path):
    om = use_old_config(old_text(job, run), tmp_path)
    U = old("utils")
    fac = runs.facility_of(om["inputfile"])
    for r in RUNS:
        assert runs.format_run_number(r, fac) == U.format_run_number(r)
    for name in ["data/x_y/runs/tree_Run943.root", "tree_09_17_2026_15_30_49_Run1270_10.root", "tree_Run53.root",
                 "a/tree_09_02_2024_21_39_47_Run128.root"]:
        try:
            o = U.get_run_from_file(name)
        except ValueError:
            with pytest.raises(ValueError):
                runs.run_from_file(name, om["is_file_per_shot"])
            continue
        assert runs.run_from_file(name, om["is_file_per_shot"]) == o


def test_pixel_matrix_matches_th2(tmp_path):
    use_old_config(old_text("e320_jun2026.toml", 943), tmp_path)
    h = old("hists").GetPixMatrix()
    th2 = next(iter(h.values()))
    m = PixelMatrix(th2.GetNbinsX() - 1, th2.GetNbinsY() - 1)
    rng = np.random.default_rng(4)
    for ix, iy in [(0, 0), (-1, 0), (1023, 511), (1024, 512), (2000, 3)] + [tuple(v) for v in rng.integers(-3, 1030, (500, 2))]:
        assert m.find_bin(int(ix), int(iy)) == th2.FindBin(int(ix), int(iy))
    for b in range(th2.GetNbinsX() + 2):
        assert m.bin_center_x(b) == th2.GetXaxis().GetBinCenter(b)
    for b in range(th2.GetNbinsY() + 2):
        assert m.bin_center_y(b) == th2.GetYaxis().GetBinCenter(b)
