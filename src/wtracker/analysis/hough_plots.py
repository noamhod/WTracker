# WTracker - written by Noam Tal Hod (noam.hod@weizmann.ac.il)
"""The Hough-transform plots of the analysis and combine pages, for the selected tracks:

  hWaves_zx, hWaves_zy                  the wave rho = k sin(theta) + z cos(theta) (k = x or y) of every cluster of
                                        the track, over theta in [0, pi]
  hWaves_zx/zy_intersections            the Hough point of the line through each pair of the track's clusters
  h_tunnel_width_x/y_<det>              the x (y) extent at the chip of the tunnel of the track's Hough cell (the
                                        lines through two corners of the cell), i.e. how wide a road the seeding
                                        opened around the track there

The ranges follow the detector and the seeding binning (the user, 29 Dec 2026; before, they were fixed: rho
+-90 mm and tunnel widths up to 0.35-0.95 mm by layer, which the 20^4-100^4 cells of the cosmics and the 500^4
cells of the ELI beam overflowed):
  - rho of the waves: a wave reaches |rho| = sqrt(k^2 + z^2), so the farthest chip corner (|chip centre| + half the
    chip, at the chip's z) sets it; it is a bit more than z(last layer) - z(first layer) when the first layer sits at
    z ~ 0. The page draws the seeding window of the middle multiplicity class (seed_rho*_range_mid), so the range takes
    it in too (not those of the other classes: the cosmics profiles have rho_y in [-20, 180] for hgh/inf). +5%.
  - tunnel widths: for a cell of dtheta x drho, the extent at the chip is about drho sqrt(1+m^2) + (z + |k| |m|)
    dtheta (m: the track slope, at most the facility's track_slopes, and 0.5 in cosmics runs; k: the chip's |centre|
    + half the chip). The axis goes to 1.3 x that for the coarsest
    multiplicity class of the job, so every class of a job fits (one class with 5x finer cells uses a fifth of it).
Both are rounded up to 1, 1.2, 1.5, 2, 2.5, 3, 4, 5, 6 or 8 x 10^n.
"""
from __future__ import annotations

import math

import numpy as np

from ..io.rootenv import import_root
from ..plotting import det_canvas, det_pad
from .helpers import axis_edges, axis_findbin, fill_pair, get_edges_from_theta_rho_corners, wave_thetas

ROOT = import_root()

CLASSES = ("low", "mid", "hgh", "inf")
NBINS_WAVES = 500   # theta and rho
NBINS_TUNNEL = 100
COSMICS_SLOPE = 0.5  # the steepest track slope the tunnel-width axis allows for, at least, in cosmics runs
_NICE = (1, 1.2, 1.5, 2, 2.5, 3, 4, 5, 6, 8, 10)


def nice_ceil(v: float) -> float:
    """The smallest of 1, 1.2, 1.5, 2, 2.5, 3, 4, 5, 6, 8 x 10^n that is >= v."""
    if v <= 0:
        return 1.0
    e = math.floor(math.log10(v))
    for n in _NICE:
        if n * 10 ** e >= v * (1 - 1e-12):
            return float(f"{n * 10 ** e:.6g}")
    return 10.0 ** (e + 1)


def _half_chip(cfg) -> float:
    return max(cfg["chipX"], cfg["chipY"]) / 2.


def wave_rho_limit(cfg, k: str) -> float:
    """|rho| of the waves plot for k = "x" or "y" (see the module text)."""
    i = 0 if k == "x" else 1
    r = max(math.hypot(abs(cfg["rdetectors"][d][i]) + _half_chip(cfg), cfg["rdetectors"][d][2])
            for d in cfg["detectors"])
    r = max(r, *(abs(v) for v in cfg[f"seed_rho{k}_range_mid"]))   # the window drawn on the page
    return nice_ceil(1.05 * r)


def tunnel_width_limit(cfg, det: str) -> float:
    """The upper end of the tunnel-width axis of chip det (see the module text)."""
    z = abs(cfg["rdetectors"][det][2])
    m = max(abs(v) for pair in cfg["track_slopes"].values() for v in pair)
    if cfg["runtype"] == "cosmics":   # the facility's slopes are those of its beam (E320: <= 0.05)
        m = max(m, COSMICS_SLOPE)
    w = 0.
    for i, k in enumerate(("x", "y")):
        kmax = abs(cfg["rdetectors"][det][i]) + _half_chip(cfg)
        for c in CLASSES:
            th, rh = cfg[f"seed_theta{k}_range_{c}"], cfg[f"seed_rho{k}_range_{c}"]
            dth = (th[1] - th[0]) / cfg[f"seed_nbins_theta{k}_{c}"]
            drh = (rh[1] - rh[0]) / cfg[f"seed_nbins_rho{k}_{c}"]
            w = max(w, drh * math.sqrt(1 + m * m) + (z + kmax * m) * dth)
    return nice_ceil(1.3 * w)


def book(cfg) -> dict:
    """The histograms (same names and titles as before)."""
    h = {}
    for k in ("x", "y"):
        rl = wave_rho_limit(cfg, k)
        for name in (f"hWaves_z{k}", f"hWaves_z{k}_intersections"):
            h[name] = ROOT.TH2D(name, f";#theta_{{z{k}}};#rho_{{z{k}}};", NBINS_WAVES, 0, np.pi, NBINS_WAVES, -rl, rl)
    for det in cfg["detectors"]:
        lim = tunnel_width_limit(cfg, det)
        for k in ("x", "y"):
            name = f"h_tunnel_width_{k}_{det}"
            h[name] = ROOT.TH1D(name, det + ";Tunnel width [mm];Tracks", NBINS_TUNNEL, 0., lim)
    return h


def fill_waves(histos, track, det) -> None:
    """The waves of the track's cluster on chip det."""
    c = track.trkcls[det]
    thx, thy = wave_thetas(histos["hWaves_zx"]), wave_thetas(histos["hWaves_zy"])
    ones = np.ones(len(thx))
    histos["hWaves_zx"].FillN(len(thx), thx, c.xTnoGmm * np.sin(thx) + c.zTnoGmm * np.cos(thx), ones)
    histos["hWaves_zy"].FillN(len(thy), thy, c.yTnoGmm * np.sin(thy) + c.zTnoGmm * np.cos(thy), ones)


def fill_intersections(histos, track) -> None:
    """The Hough points of all pairs of the chips the track used (in z order; with two staves they are not
    ALPIDE_<pivot>..<pivot+4>)."""
    dets = sorted(track.detectors, key=lambda d: track.trkcls[d].zTnoGmm)
    for i in range(len(dets)):
        for j in range(i + 1, len(dets)):
            fill_pair(dets[i], dets[j], track, histos["hWaves_zx_intersections"], histos["hWaves_zy_intersections"])


def fill_tunnel_widths(histos, cfg, track, hough_space) -> None:
    """The tunnel widths of the track's Hough cell at every chip; hough_space: the event's Hough axes
    (pkl_event.hough_space: zx_xbins, zx_xmin, ... of the event's multiplicity class)."""
    hs = hough_space
    axes = [(hs["zx_xbins"], hs["zx_xmin"], hs["zx_xmax"]), (hs["zx_ybins"], hs["zx_ymin"], hs["zx_ymax"]),
            (hs["zy_xbins"], hs["zy_xmin"], hs["zy_xmax"]), (hs["zy_ybins"], hs["zy_ymin"], hs["zy_ymax"])]
    # hough_coords = (theta_x, rho_x, theta_y, rho_y); theta is on the x axis and rho on the y axis of these spaces
    edges = [list(axis_edges(axis_findbin(v, *ax), *ax)) for v, ax in zip(track.hough_coords, axes)]
    for det in cfg["detectors"]:
        xmin, xmax, ymin, ymax = get_edges_from_theta_rho_corners(cfg, det, *edges)
        histos[f"h_tunnel_width_x_{det}"].Fill(xmax - xmin)
        histos[f"h_tunnel_width_y_{det}"].Fill(ymax - ymin)


def _window(cfg, k):
    """The seeding window of the middle multiplicity class, drawn on the waves."""
    th, rh = cfg[f"seed_theta{k}_range_mid"], cfg[f"seed_rho{k}_range_mid"]
    w = ROOT.TPolyLine()
    for t, r in ((th[0], rh[0]), (th[0], rh[1]), (th[1], rh[1]), (th[1], rh[0]), (th[0], rh[0])):
        w.SetNextPoint(t, r)
    w.SetLineColor(ROOT.kBlue)
    w.SetLineWidth(1)
    return w


def draw_pages(histos, cfg, pdf: str, last: bool = False) -> None:
    """Two pages into the open multi-page pdf: the waves and their intersections (with the seeding window of the
    middle multiplicity class), and the tunnel widths per chip (x black, y red). last: close the pdf."""
    wins = {k: _window(cfg, k) for k in ("x", "y")}
    cnv = ROOT.TCanvas("cnv_hough_waves", "", 1000, 1000)
    cnv.Divide(2, 2)
    for pad, (name, k) in enumerate((("hWaves_zx", "x"), ("hWaves_zy", "y"), ("hWaves_zx_intersections", "x"),
                                     ("hWaves_zy_intersections", "y")), start=1):
        cnv.cd(pad)
        ROOT.gPad.SetLogz()
        ROOT.gPad.SetTicks(1, 1)
        ROOT.gPad.SetLeftMargin(0.15)    # room for the rho title
        histos[name].GetYaxis().SetTitleOffset(1.5)
        histos[name].Draw("colz")
        wins[k].Draw()
        ROOT.gPad.RedrawAxis()
    cnv.Update()
    cnv.SaveAs(pdf)
    del cnv

    leg = ROOT.TLegend(0.2, 0.7, 0.55, 0.8)
    leg.SetFillStyle(4000)
    leg.SetFillColor(0)
    leg.SetTextFont(42)
    leg.SetTextSize(0.037)
    leg.SetBorderSize(0)
    cnv = det_canvas(cfg, "cnv_hough_tunnels", 3, 2, 1500, 1000)
    for idet, det in enumerate(cfg["detectors"]):
        cnv.cd(det_pad(cfg, idet, det))
        ROOT.gPad.SetTicks(1, 1)
        hx, hy = histos[f"h_tunnel_width_x_{det}"], histos[f"h_tunnel_width_y_{det}"]
        hmax = 1.2 * max(hx.GetMaximum(), hy.GetMaximum())
        for h, col, opt in ((hx, ROOT.kBlack, "hist"), (hy, ROOT.kRed, "hist same")):
            h.SetMinimum(0)
            h.SetMaximum(hmax)
            h.SetLineColor(col)
            h.Draw(opt)
        if idet == 0:
            leg.AddEntry(hx, "k=x", "l")
            leg.AddEntry(hy, "k=y", "l")
        leg.Draw("same")
        ROOT.gPad.RedrawAxis()
    cnv.Update()
    cnv.SaveAs(pdf + (")" if last else ""))
    del cnv
