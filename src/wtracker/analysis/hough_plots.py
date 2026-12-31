# WTracker - written by Noam Tal Hod (noam.hod@weizmann.ac.il)
"""The Hough-transform plots of the analysis and combine pages, for the selected tracks:

  hWaves_zx, hWaves_zy                  the wave rho = k sin(theta) + z cos(theta) (k = x or y) of every cluster of
                                        the track, over theta in [0, pi]
  hWaves_zx/zy_intersections            the Hough point of the line through each pair of the track's clusters
  h_tunnel_width_x/y_<det>              the x (y) extent at the chip of the tunnel of the track's Hough cell (the
                                        lines through two corners of the cell), i.e. how wide a road the seeding
                                        opened around the track there
  h_hough_class                         the tracks per seeding class (low, mid, hgh, inf: the Hough space the seeder
                                        took for the event, by its cluster multiplicity, seed_cls_mult_*), found from
                                        the event's Hough axes; "not in config": axes that match no class of the
                                        configuration now (the reconstruction ran with other SEED settings)

The waves page draws the window of each class the tracks were seeded in (seed_theta*_range_<class>,
seed_rho*_range_<class>), and both pages give that class's binning from the configuration (the user, 31 Dec 2026;
before, the window of the mid class only, as in the old code, while most events are seeded in the low class).

The ranges follow the detector and the seeding binning (the user, 29 Dec 2026; before, they were fixed: rho
+-90 mm and tunnel widths up to 0.35-0.95 mm by layer, which the 20^4-100^4 cells of the cosmics and the 500^4
cells of the ELI beam overflowed):
  - rho of the waves: a wave reaches |rho| = sqrt(k^2 + z^2), so the farthest chip corner (|chip centre| + half the
    chip, at the chip's z) sets it; it is a bit more than z(last layer) - z(first layer) when the first layer sits at
    z ~ 0. The range also takes in the rho windows of the low and mid classes, drawn on the page (not those of hgh
    and inf, drawn cut at the axis: the cosmics profiles have rho_y in [-20, 180] there). +5%.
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
OTHER = "not in config"     # the last bin of h_hough_class
CLASS_COLORS = {"low": ROOT.kBlue, "mid": ROOT.kMagenta + 1, "hgh": ROOT.kGreen + 2, "inf": ROOT.kOrange + 7}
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
    r = max(r, *(abs(v) for c in ("low", "mid") for v in cfg[f"seed_rho{k}_range_{c}"]))   # windows on the page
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
    h["h_hough_class"] = ROOT.TH1D("h_hough_class", ";Seeding class (cluster multiplicity);Tracks",
                                   len(CLASSES) + 1, 0, len(CLASSES) + 1)
    for i, c in enumerate(CLASSES + (OTHER,)):
        h["h_hough_class"].GetXaxis().SetBinLabel(i + 1, c)
    return h


def _class_axes(cfg, c) -> tuple:
    """The Hough axes of class c in the configuration, in the order of hough_space_axes."""
    out = []
    for k in ("x", "y"):
        th, rh = cfg[f"seed_theta{k}_range_{c}"], cfg[f"seed_rho{k}_range_{c}"]
        out += [(cfg[f"seed_nbins_theta{k}_{c}"], th[0], th[1]), (cfg[f"seed_nbins_rho{k}_{c}"], rh[0], rh[1])]
    return tuple(out)


def hough_space_axes(hs) -> tuple:
    """((nbins, min, max) of theta_x, rho_x, theta_y, rho_y) of an event's hough_space."""
    return ((hs["zx_xbins"], hs["zx_xmin"], hs["zx_xmax"]), (hs["zx_ybins"], hs["zx_ymin"], hs["zx_ymax"]),
            (hs["zy_xbins"], hs["zy_xmin"], hs["zy_xmax"]), (hs["zy_ybins"], hs["zy_ymin"], hs["zy_ymax"]))


def _same_axes(a, b) -> bool:
    return all(int(x[0]) == int(y[0]) and math.isclose(x[1], y[1], rel_tol=1e-9, abs_tol=1e-12)
               and math.isclose(x[2], y[2], rel_tol=1e-9, abs_tol=1e-12) for x, y in zip(a, b))


def hough_class(cfg, hough_space) -> str:
    """The seeding class whose Hough axes in the configuration are the event's (the first, when classes share them),
    else OTHER."""
    axes = hough_space_axes(hough_space)
    return next((c for c in CLASSES if _same_axes(_class_axes(cfg, c), axes)), OTHER)


def class_names(cfg, c) -> str:
    """c and the classes with the same Hough axes in the configuration, e.g. "low = mid"."""
    return " = ".join(o for o in CLASSES if _same_axes(_class_axes(cfg, o), _class_axes(cfg, c)))


def binning_text(cfg, c, k) -> str:
    """The binning of class c in z-k from the configuration, for the pages."""
    th, rh = cfg[f"seed_theta{k}_range_{c}"], cfg[f"seed_rho{k}_range_{c}"]
    return (f"#theta_{{z{k}}}: {cfg[f'seed_nbins_theta{k}_{c}']} bins in [{th[0]:.3g}, {th[1]:.3g}], "
            f"#rho_{{z{k}}}: {cfg[f'seed_nbins_rho{k}_{c}']} bins in [{rh[0]:.4g}, {rh[1]:.4g}] mm")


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
    axes = hough_space_axes(hough_space)
    histos["h_hough_class"].Fill((CLASSES + (OTHER,)).index(hough_class(cfg, hough_space)) + 0.5)
    # hough_coords = (theta_x, rho_x, theta_y, rho_y); theta is on the x axis and rho on the y axis of these spaces
    edges = [list(axis_edges(axis_findbin(v, *ax), *ax)) for v, ax in zip(track.hough_coords, axes)]
    for det in cfg["detectors"]:
        xmin, xmax, ymin, ymax = get_edges_from_theta_rho_corners(cfg, det, *edges)
        histos[f"h_tunnel_width_x_{det}"].Fill(xmax - xmin)
        histos[f"h_tunnel_width_y_{det}"].Fill(ymax - ymin)


def _window(cfg, c, k, h):
    """The seeding window of class c in z-k, cut at the axes of h (a window wider than the plot runs along its
    frame)."""
    xa, ya = h.GetXaxis(), h.GetYaxis()
    clip = lambda v, a: min(max(v, a.GetXmin()), a.GetXmax())
    th, rh = cfg[f"seed_theta{k}_range_{c}"], cfg[f"seed_rho{k}_range_{c}"]
    w = ROOT.TPolyLine()
    for t, r in ((th[0], rh[0]), (th[0], rh[1]), (th[1], rh[1]), (th[1], rh[0]), (th[0], rh[0])):
        w.SetNextPoint(clip(t, xa), clip(r, ya))
    w.SetLineColor(CLASS_COLORS[c])
    w.SetLineWidth(2)
    return w


def used_classes(cfg, histos) -> tuple[list, int, bool]:
    """([(class, tracks)] of the classes the tracks were seeded in, one per set of axes in the configuration; the
    tracks with axes in no class; whether the classes are known at all). Without any track (or without their axes:
    combine of track lists made before 29 Dec 2026), every class of the configuration, with no count."""
    h = histos["h_hough_class"]
    counts = {c: int(round(h.GetBinContent(i + 1))) for i, c in enumerate(CLASSES)}
    other = int(round(h.GetBinContent(len(CLASSES) + 1)))
    if sum(counts.values()) == 0:
        seen, out = set(), []
        for c in CLASSES:
            key = class_names(cfg, c)
            if key not in seen:
                seen.add(key)
                out.append((c, None))
        return out, other, False
    return [(c, n) for c, n in counts.items() if n > 0], other, True


def _legend(x1, y1, x2, y2, size):
    leg = ROOT.TLegend(x1, y1, x2, y2)
    leg.SetFillStyle(4000)
    leg.SetFillColor(0)
    leg.SetTextFont(42)
    leg.SetTextSize(size)
    leg.SetBorderSize(0)
    leg.SetMargin(0.06)
    return leg


def _count(n) -> str:
    return "tracks not recorded" if n is None else f"{n} track{'s' if n != 1 else ''}"


def draw_pages(histos, cfg, pdf: str, last: bool = False) -> None:
    """Two pages into the open multi-page pdf: the waves and their intersections, with the seeding window of each
    class the tracks were seeded in and its binning, and the tunnel widths per chip (x black, y red) with the same
    binning. last: close the pdf."""
    used, other, _ = used_classes(cfg, histos)
    keep = []   # the windows and legends must live until the canvas is saved
    note = (f"{other} track{'s' if other != 1 else ''} seeded in a Hough space that is in no class of the "
            "configuration now: rerun reco") if other else ""
    cnv = ROOT.TCanvas("cnv_hough_waves", "", 1000, 1000)
    cnv.Divide(2, 2)
    for pad, (name, k) in enumerate((("hWaves_zx", "x"), ("hWaves_zy", "y"), ("hWaves_zx_intersections", "x"),
                                     ("hWaves_zy_intersections", "y")), start=1):
        cnv.cd(pad)
        nlines = 2 * len(used) + (1 if note else 0)
        top = 0.05 + 0.042 * nlines
        ROOT.gPad.SetLogz()
        ROOT.gPad.SetTicks(1, 1)
        ROOT.gPad.SetLeftMargin(0.15)    # room for the rho title
        ROOT.gPad.SetRightMargin(0.14)   # and for the labels of the colour scale
        ROOT.gPad.SetTopMargin(top)      # room for the classes and their binning
        h = histos[name]
        h.GetYaxis().SetTitleOffset(1.5)
        h.Draw("colz")
        leg = _legend(0.02, 1 - top + 0.01, 0.98, 0.99, 0.031)
        for c, n in used:
            w = _window(cfg, c, k, h)
            w.Draw()
            keep.append(w)
            leg.AddEntry(w, f"seeding class {class_names(cfg, c)} ({_count(n)}), its Hough-space binning:", "l")
            leg.AddEntry(ROOT.nullptr, binning_text(cfg, c, k), "")
        if note:
            leg.AddEntry(ROOT.nullptr, "#color[2]{" + note + "}", "")
        leg.Draw()
        keep.append(leg)
        ROOT.gPad.RedrawAxis()
    cnv.Update()
    cnv.SaveAs(pdf)
    del cnv

    cnv = det_canvas(cfg, "cnv_hough_tunnels", 3, 2, 1500, 1000)
    for idet, det in enumerate(cfg["detectors"]):
        cnv.cd(det_pad(cfg, idet, det))
        nlines = 3 * len(used) + (1 if note else 0)
        top = 0.1 + 0.038 * nlines       # under the chip's name
        ROOT.gPad.SetTicks(1, 1)
        ROOT.gPad.SetTopMargin(top)
        ROOT.gPad.SetLeftMargin(0.15)    # room for the title next to 4-digit counts
        hx, hy = histos[f"h_tunnel_width_x_{det}"], histos[f"h_tunnel_width_y_{det}"]
        hx.GetYaxis().SetTitleOffset(1.6)
        hmax = 1.2 * max(hx.GetMaximum(), hy.GetMaximum())
        for h, col, opt in ((hx, ROOT.kBlack, "hist"), (hy, ROOT.kRed, "hist same")):
            h.SetMinimum(0)
            h.SetMaximum(hmax)
            h.SetLineColor(col)
            h.Draw(opt)
        leg = _legend(0.02, 1 - top + 0.01, 0.98, 0.91, 0.03)
        for c, n in used:
            leg.AddEntry(ROOT.nullptr, f"seeding class {class_names(cfg, c)} ({_count(n)}), its Hough-space binning:", "")
            leg.AddEntry(hx, "k=x, " + binning_text(cfg, c, "x"), "l")
            leg.AddEntry(hy, "k=y, " + binning_text(cfg, c, "y"), "l")
        if note:
            leg.AddEntry(ROOT.nullptr, "#color[2]{" + note + "}", "")
        leg.Draw()
        keep.append(leg)
        ROOT.gPad.RedrawAxis()
    cnv.Update()
    cnv.SaveAs(pdf + (")" if last else ""))
    del cnv
