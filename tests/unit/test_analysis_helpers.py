"""The small functions of the analysis step and the output names (the whole step is compared with the old code in
tests/legacy/test_pipeline_vs_old.py)."""
import math
from pathlib import Path

import pytest

from wtracker.errors import WTrackerError
from wtracker.io.paths import RunPaths
from wtracker.io.rootenv import import_root

try:
    ROOT = import_root()
except WTrackerError:
    pytest.skip("PyROOT not found", allow_module_level=True)

from wtracker.analysis import helpers as H  # noqa: E402


def test_axis_findbin_follows_root_conventions():
    ax = ROOT.TAxis(10, -1., 3.)
    for v in (-5, -1., -0.999, 0., 0.4, 1.2, 2.999, 3., 7.):
        assert H.axis_findbin(v, 10, -1., 3.) == ax.FindFixBin(v), v
    lo, hi = H.axis_edges(4, 10, -1., 3.)
    assert lo == pytest.approx(ax.GetBinLowEdge(4)) and hi == pytest.approx(ax.GetBinUpEdge(4))


def test_th2_lsq_slope_recovers_a_line():
    h = ROOT.TH2D("h_lsq_test", "", 100, -10, 10, 100, -50, 50)
    for i in range(200):
        x = -9 + 18 * i / 199.
        h.Fill(x, 2.5 * x - 1. + (0.3 if i % 2 else -0.3))
    b, e, xm, ym = H.th2_lsq_slope(h)
    assert b == pytest.approx(2.5, abs=1e-3) and e > 0
    assert ym == pytest.approx(2.5 * xm - 1., abs=1e-2)
    h2 = ROOT.TH2D("h_lsq_few", "", 10, 0, 1, 10, 0, 1)
    h2.Fill(0.5, 0.5)
    assert H.th2_lsq_slope(h2) == (None, None, None, None)


def test_waves_intersection_is_the_line_through_two_points():
    # the Hough point of two clusters: rho = k sin(theta) + z cos(theta) for both
    k1, z1, k2, z2 = 1.3, 0., 2.1, 40.
    theta, rho = H.find_waves_intersect(k1, z1, k2, z2)
    for k, z in ((k1, z1), (k2, z2)):
        assert k * math.sin(theta) + z * math.cos(theta) == pytest.approx(rho)
    A, B = H.get_par_lin(theta, rho)  # k = A z + B
    assert A * z1 + B == pytest.approx(k1) and A * z2 + B == pytest.approx(k2)


def test_pz_from_the_bending_angle():
    # p = 0.3 B L / sin(theta): 0.175 T over 0.914 m at 10 mrad is ~4.8 GeV
    assert H.get_pz_from_fit(0.01, 0.175, 0.914) == pytest.approx(0.3 * 0.175 * 0.914 / math.sin(0.01))


def test_track_types_by_stave():
    cfg = {"det2stvchp": {"A": (0, 0), "B": (0, 2), "C": (1, 0)}}

    class T:
        def __init__(self, dets):
            self.detectors = dets
    h = ROOT.TH1D("h_types_test", "", 4, -0.5, 3.5)
    for dets in (["A", "B"], ["C"], ["A", "C"]):
        H.fill_track_type(cfg, h, T(dets))
    assert [h.GetBinContent(b) for b in range(1, 5)] == [3, 1, 1, 1]


def test_display_names_follow_the_old_ones():
    p = RunPaths("/out", "job", 943, Path("/data/runs/tree_Run943.root"), (7, 7), "_multiprocess_histograms")
    assert p.display_page(17).name == "Run943_17.html"
    assert p.display_page(17, "offline").name == "Run943_offline_17.html"
    q = RunPaths("/out", "job", 127010, Path("/d/tree_09_17_2026_15_30_49_Run1270_10.root"), (9, 10), "_multiprocess_histograms")
    assert q.display_page(10).name == "09_17_2026_15_30_49_Run1270_10_10.html"


def test_trigger_counters():
    from wtracker.analysis.counters import COUNTERS, TriggerCounters
    c = TriggerCounters()
    for trg in (5, 6):
        c.counters_x_trg.append(trg)
        c.append_global_counters()
    c.set_global_counter("Track Seeds", 1, 7)
    assert list(c.counters_y_val["Track Seeds"]) == [0, 7]
    assert set(c.counters_y_val) == set(COUNTERS)
