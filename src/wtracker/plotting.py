# WTracker - written by Noam Tal Hod (noam.hod@weizmann.ac.il)
"""Canvas helpers shared by the analysis and alignment pages."""
from __future__ import annotations

from .analysis.helpers import th2_lsq_slope
from .io.rootenv import import_root

ROOT = import_root()


def det_canvas(cfg, name, nx, ny, w, h):
    """Per-chip canvases (the facility's chip_pads): "order" keeps the nx x ny grid with the detectors in config order
    (E320). "number" is always the facility's chip_grid (ELI-NP: 5x2, 500 px a pad) with the pad fixed by the chip
    number (ALPIDE_n -> pad n+1), so a run with disabled chips (Sep 2026: 6 of 10) leaves their pads empty (and
    labelled) instead of shifting the rest."""
    bynumber = cfg["chip_pads"] == "number"
    if bynumber:
        nx, ny = cfg["chip_grid"]
        w, h = 500 * nx, 500 * ny
    cnv = ROOT.TCanvas(name, "", w, h)
    cnv.Divide(nx, ny)
    if bynumber:
        for ichip in range(nx * ny):
            if f"ALPIDE_{ichip}" in cfg["detectors"]:
                continue
            cnv.cd(ichip + 1)
            t = ROOT.TLatex()
            t.SetNDC()
            t.SetTextAlign(22)
            t.SetTextSize(0.07)
            t.SetTextColor(ROOT.kGray + 1)
            t.DrawLatex(0.5, 0.5, f"ALPIDE_{ichip} not in config")
    return cnv


def det_pad(cfg, idet, det):
    return int(det.split("_")[-1]) + 1 if cfg["chip_pads"] == "number" else idet + 1


def draw_slope_fit(h):
    """The least-squares line of the residual vs the track slope from the histogram moments (unbinned, plotted range),
    printed in um per unit track slope. Not a profile fit: with few tracks most profile bins hold one or two entries."""
    b, e, xm, ym = th2_lsq_slope(h)
    if b is None:
        return
    xa, xb = h.GetXaxis().GetXmin(), h.GetXaxis().GetXmax()
    ln = ROOT.TLine(xa, ym + b * (xa - xm), xb, ym + b * (xb - xm))
    ln.SetLineColor(ROOT.kBlue)
    ln.SetLineWidth(2)
    ln.Draw()
    lt = ROOT.TLatex()
    lt.SetNDC()
    lt.SetTextSize(0.05)
    lt.SetTextColor(ROOT.kBlue)
    lt.DrawLatex(0.17, 0.85, f"slope {1e3 * b:+.1f}#pm{1e3 * e:.1f} #mum")
    ROOT.SetOwnership(ln, False)
    ROOT.SetOwnership(lt, False)


def draw_profile(h):
    """A red profile (mean residual per position bin) on top of a residual-vs-position scatter; the fine zoom binning
    is merged to ~100 bins."""
    pr = h.ProfileX(f"pr_{h.GetName()}")
    nrb = max(1, pr.GetNbinsX() // 100)
    if nrb > 1 and pr.GetNbinsX() % nrb == 0:
        pr.Rebin(nrb)
    pr.SetLineColor(ROOT.kRed)
    pr.SetMarkerColor(ROOT.kRed)
    pr.SetMarkerStyle(20)
    pr.SetMarkerSize(0.5)
    pr.Draw("same")
    ROOT.SetOwnership(pr, False)


def set_style():
    """The ROOT style of the old analysis and alignment scripts: batch mode, no stat or fit boxes, the dark-body
    palette, wider pad margins for the axis titles and colour bars, grey grids, errors only."""
    ROOT.gROOT.SetBatch(1)
    ROOT.gStyle.SetOptFit(0)
    ROOT.gStyle.SetOptStat(0)
    ROOT.gStyle.SetPalette(ROOT.kDarkBodyRadiator)
    ROOT.gStyle.SetPadBottomMargin(0.15)
    ROOT.gStyle.SetPadLeftMargin(0.13)
    ROOT.gStyle.SetPadRightMargin(0.16)
    ROOT.gStyle.SetGridColor(ROOT.kGray)
    ROOT.gStyle.SetGridWidth(1)
    ROOT.gErrorIgnoreLevel = ROOT.kError
