# WTracker - written by Noam Tal Hod (noam.hod@weizmann.ac.il)
"""The Hough plots of the analysis and combine pages: ranges from the detector and the seeding binning."""
import math
from types import SimpleNamespace

import pytest

hp = pytest.importorskip("wtracker.analysis.hough_plots")

CLASSES = ("low", "mid", "hgh", "inf")


def cfg_for(nbins, zs=(0., 20., 40., 60., 80.), runtype="beam", slopes=0.05, rho=72., ycentre=0.):
    dets = [f"ALPIDE_{i}" for i in range(len(zs))]
    c = {"detectors": dets, "rdetectors": {d: [0., ycentre, z] for d, z in zip(dets, zs)},
         "chipX": 29.94176, "chipY": 13.76256, "runtype": runtype, "chip_pads": "order",
         "track_slopes": {"mx": (-slopes, slopes), "my": (0., slopes)}}
    for k in ("x", "y"):
        for m in CLASSES:
            c[f"seed_theta{k}_range_{m}"] = [0.6, 2.5]
            c[f"seed_rho{k}_range_{m}"] = [-rho, rho]
            c[f"seed_nbins_theta{k}_{m}"] = nbins
            c[f"seed_nbins_rho{k}_{m}"] = nbins
    return c


def test_nice_ceil():
    assert [hp.nice_ceil(v) for v in (0.093, 0.1, 0.101, 0.13, 0.7, 2.1, 9.1, 101.8, 0)] == \
           [0.1, 0.1, 0.12, 0.15, 0.8, 2.5, 10, 120, 1]


def test_the_waves_reach_a_bit_beyond_the_farthest_chip():
    assert hp.wave_rho_limit(cfg_for(500), "x") == 100          # E320: 80 mm deep -> hypot(15, 80) x 1.05 = 85.5
    deep = cfg_for(500, zs=(0., 70., 140., 210.))                # the lab: ~70 mm apart
    assert hp.wave_rho_limit(deep, "x") == 250                   # hypot(15, 210) x 1.05 = 221
    assert hp.wave_rho_limit(cfg_for(500, rho=150.), "y") == 200  # the drawn seeding window is inside


def test_the_tunnel_axis_follows_the_binning_and_the_chip():
    lims = {n: [hp.tunnel_width_limit(cfg_for(n, runtype="cosmics" if n <= 100 else "beam"), f"ALPIDE_{i}")
                for i in range(5)] for n in (20, 100, 500, 2500)}
    for n, v in lims.items():
        assert v == sorted(v), (n, v)                           # wider downstream (z dtheta grows)
    assert lims[2500][-1] < 0.25 < lims[500][-1] < 1.5 < lims[100][-1] < 8 < lims[20][-1] < 40
    # the coarsest class sets it
    c = cfg_for(2500)
    c["seed_nbins_thetax_hgh"] = c["seed_nbins_rhox_hgh"] = 500
    assert hp.tunnel_width_limit(c, "ALPIDE_4") == hp.tunnel_width_limit(cfg_for(500), "ALPIDE_4")


def _track(cfg, thx, rhox, thy, rhoy):
    """A straight track on the Hough point (theta, rho) in zx and zy, with a cluster on every chip."""
    cls = {}
    for d in cfg["detectors"]:
        z = cfg["rdetectors"][d][2]
        x = (rhox - z * math.cos(thx)) / math.sin(thx)
        y = (rhoy - z * math.cos(thy)) / math.sin(thy)
        cls[d] = SimpleNamespace(xTnoGmm=x, yTnoGmm=y, zTnoGmm=z)
    return SimpleNamespace(detectors=list(cfg["detectors"]), trkcls=cls, hough_coords=(thx, rhox, thy, rhoy))


@pytest.mark.parametrize("nbins,runtype", [(20, "cosmics"), (100, "cosmics"), (500, "beam"), (2500, "beam")])
def test_the_tunnel_widths_of_steep_and_straight_tracks_fit_on_the_axis(nbins, runtype):
    cfg = cfg_for(nbins, runtype=runtype, slopes=0.45 if runtype == "cosmics" else 0.05)
    hs = {"zx_xbins": nbins, "zx_xmin": 0.6, "zx_xmax": 2.5, "zx_ybins": nbins, "zx_ymin": -72., "zx_ymax": 72.,
          "zy_xbins": nbins, "zy_xmin": 0.6, "zy_xmax": 2.5, "zy_ybins": nbins, "zy_ymin": -72., "zy_ymax": 72.}
    histos = hp.book(cfg)
    m = 0.45 if runtype == "cosmics" else 0.05
    for slope in (-m, 0., m):
        th = math.pi / 2 + math.atan(slope)
        tr = _track(cfg, th, 3., th, -5.)
        hp.fill_tunnel_widths(histos, cfg, tr, hs)
        hp.fill_intersections(histos, tr)
        for d in cfg["detectors"]:
            hp.fill_waves(histos, tr, d)
    assert histos["h_hough_class"].GetBinContent(1) == 3 and histos["h_hough_class"].GetEntries() == 3   # low
    for d in cfg["detectors"]:
        for k in "xy":
            h = histos[f"h_tunnel_width_{k}_{d}"]
            assert h.GetEntries() == 3 and h.GetBinContent(h.GetNbinsX() + 1) == 0, (d, k)
            assert h.GetMean() > 0.1 * h.GetXaxis().GetXmax(), (d, k, h.GetMean())   # not squeezed into the start
    n = len(cfg["detectors"])
    assert histos["hWaves_zx"].GetEntries() == 3 * n * hp.NBINS_WAVES
    assert histos["hWaves_zx_intersections"].GetEntries() == 3 * n * (n - 1) // 2
    # every intersection of a straight track is its own Hough point
    assert histos["hWaves_zx_intersections"].Integral() == 3 * n * (n - 1) // 2


def _space(cfg, c):
    return {f"z{k}_{a}{q}": v for k in "xy" for a, (n, lo, hi) in
            zip("xy", ((cfg[f"seed_nbins_theta{k}_{c}"], *cfg[f"seed_theta{k}_range_{c}"]),
                       (cfg[f"seed_nbins_rho{k}_{c}"], *cfg[f"seed_rho{k}_range_{c}"])))
            for q, v in (("bins", n), ("min", lo), ("max", hi))}


def test_the_class_of_a_track_comes_from_its_events_hough_axes():
    """The user, 31 Dec 2026: the window drawn was always the mid class's, while most events are seeded in the low
    class; the pages now show the classes the tracks were seeded in, with their binning from the configuration."""
    cfg = cfg_for(500)
    cfg["seed_nbins_thetax_mid"] = cfg["seed_nbins_rhox_mid"] = 1000
    cfg["seed_rhoy_range_hgh"] = [-20., 180.]
    assert hp.hough_class(cfg, _space(cfg, "low")) == "low"
    assert hp.hough_class(cfg, _space(cfg, "mid")) == "mid"
    assert hp.hough_class(cfg, _space(cfg, "hgh")) == "hgh"
    assert hp.hough_class(cfg, _space(cfg, "inf")) == "low"                 # the same axes as low
    assert hp.class_names(cfg, "inf") == "low = inf" and hp.class_names(cfg, "mid") == "mid"
    other = _space(cfg, "low")
    other["zy_ybins"] = 250                                                  # reco ran with other SEED settings
    assert hp.hough_class(cfg, other) == hp.OTHER
    assert hp.binning_text(cfg, "mid", "x") == "#theta_{zx}: 1000 bins in [0.6, 2.5], #rho_{zx}: 1000 bins in [-72, 72] mm"
    e320 = {**cfg, "seed_thetay_range_low": [0.6283185307179586, 2.5132741228718345],
            "seed_rhoy_range_low": [-61.870507404703886, 61.86576750442943]}
    assert hp.binning_text(e320, "low", "y") == "#theta_{zy}: 500 bins in [0.628, 2.51], #rho_{zy}: 500 bins in [-61.87, 61.87] mm"


def test_the_pages_show_the_classes_used(tmp_path):
    cfg = cfg_for(500)
    cfg["seed_nbins_thetax_mid"] = cfg["seed_nbins_rhox_mid"] = 1000
    histos = hp.book(cfg)
    # no track yet (or a combine of track lists without their Hough axes): every distinct class, no count
    assert hp.used_classes(cfg, histos)[:2] == ([("low", None), ("mid", None)], 0)
    th = math.pi / 2
    for c, n in (("low", 4), ("mid", 1)):
        for _ in range(n):
            hp.fill_tunnel_widths(histos, cfg, _track(cfg, th, 3., th, -5.), _space(cfg, c))
    odd = _space(cfg, "low")
    odd["zx_xmax"] = 2.6
    hp.fill_tunnel_widths(histos, cfg, _track(cfg, th, 3., th, -5.), odd)
    assert hp.used_classes(cfg, histos)[:2] == ([("low", 4), ("mid", 1)], 1)
    pdf = tmp_path / "hough.pdf"
    hp.draw_pages(histos, cfg, str(pdf) + "(")
    hp.draw_pages(histos, cfg, str(pdf), last=True)
    assert pdf.stat().st_size > 1000
