# WTracker - written by Noam Tal Hod (noam.hod@weizmann.ac.il)
"""The Kalman pages of the analysis (FIT.fit_kalman): <run>_kalman.pdf and the h_kalman_* histograms, filled with
the final selected tracks (the ones of the zeroshrcls pages). A track from a reconstruction without fit_kalman is
fitted here."""
from __future__ import annotations

import numpy as np

from ..fitting.material import highland_theta_p
from ..io.rootenv import import_root

ROOT = import_root()


def book(cfg) -> dict:
    h = {}

    def h1(name, title, n, lo, hi):
        h[name] = ROOT.TH1D(name, title, n, lo, hi)

    p = cfg["fit_kalman_pMeV"]
    th0 = 1e3 * highland_theta_p(cfg["fit_material"]["full"]) / p   # mrad, one full chip
    h1("h_kalman_chi2dof", f"Kalman, p = {p:g} MeV;#chi^{{2}}/N_{{DoF}} (with scattering);Tracks", 200, 0, 5)
    h1("h_kalman_prob", f"Kalman, p = {p:g} MeV;P(#chi^{{2}}, N_{{DoF}});Tracks", 50, 0, 1)
    h1("h_kalman_dchi2dof", ";#chi^{2}/N_{DoF} (Kalman) - #chi^{2}/N_{DoF} (main fit);Tracks", 200, -2, 2)
    for det in cfg["detectors"]:
        for ax in ("x", "y"):
            h1(f"h_kalman_pull_{ax}_{det}", f"{det};({ax}_{{trk}}^{{excl}}-{ax}_{{cls}})/#sigma;Tracks", 60, -6, 6)
            h1(f"h_kalman_kink_{ax}_{det}", f"{det} (#theta_{{0}} = {th0:.3f} mrad);smoothed kink #Delta d{ax}/dz [mrad];Tracks",
               100, -5 * th0, 5 * th0)
    for v in h.values():
        v.SetDirectory(0)
    return h


def fill(histos, cfg, track, kal):
    from scipy.stats import chi2 as chi2dist
    if kal.ndof > 0:
        c2 = kal.chisq / kal.ndof
        histos["h_kalman_chi2dof"].Fill(c2)
        histos["h_kalman_prob"].Fill(chi2dist.sf(kal.chisq, kal.ndof))
        histos["h_kalman_dchi2dof"].Fill(c2 - track.chi2ndof)
    dets = list(track.detectors)
    order = np.argsort(kal.z, kind="stable")
    for i, det in enumerate(dets):
        if np.isfinite(kal.pulls[i, 0]):
            histos[f"h_kalman_pull_x_{det}"].Fill(kal.pulls[i, 0])
            histos[f"h_kalman_pull_y_{det}"].Fill(kal.pulls[i, 1])
    # the slope change at an inner hit (and the material up to the next hit): a kink needs a hit on both sides, so the
    # first and the last hits have none
    for a, b in zip(order[1:-1], order[2:]):
        histos[f"h_kalman_kink_x_{dets[a]}"].Fill(1e3 * (kal.states[b, 1] - kal.states[a, 1]))
        histos[f"h_kalman_kink_y_{dets[a]}"].Fill(1e3 * (kal.states[b, 3] - kal.states[a, 3]))


def draw(histos, cfg, path, det_canvas, det_pad):
    """Three pages: chi2/dof, its probability and its difference to the main fit; the pulls per chip (x black, y red,
    with the mean and width of a Gaussian fit in [-3, 3]); the smoothed kinks at the inner chips. The smoothed kink is
    the filter's estimate of the scattering angle, shrunk towards 0 when the hits cannot resolve it (its RMS is then
    well below theta0)."""
    path = str(path)
    cnv = ROOT.TCanvas("cnv_kalman_chi2", "", 1500, 500)
    cnv.Divide(3, 1)
    for i, name in enumerate(("h_kalman_chi2dof", "h_kalman_prob", "h_kalman_dchi2dof")):
        cnv.cd(i + 1)
        ROOT.gPad.SetTicks(1, 1)
        histos[name].SetMinimum(0)
        histos[name].SetLineColor(ROOT.kBlack)
        histos[name].Draw("hist")
    cnv.SaveAs(path + "(")
    keep = []
    for kind in ("pull", "kink"):
        cnv = det_canvas(f"cnv_kalman_{kind}", 3, 2, 1500, 1000)
        for idet, det in enumerate(cfg["detectors"]):
            cnv.cd(det_pad(idet, det))
            ROOT.gPad.SetTicks(1, 1)
            hx, hy = histos[f"h_kalman_{kind}_x_{det}"], histos[f"h_kalman_{kind}_y_{det}"]
            hx.SetMaximum(1.3 * max(hx.GetMaximum(), hy.GetMaximum(), 1))
            hx.SetMinimum(0)
            hx.SetLineColor(ROOT.kBlack)
            hy.SetLineColor(ROOT.kRed)
            hx.Draw("hist")
            hy.Draw("hist same")
            text = ROOT.TLatex()
            text.SetNDC()
            text.SetTextSize(0.045)
            for j, (h, col) in enumerate(((hx, ROOT.kBlack), (hy, ROOT.kRed))):
                if h.GetEntries() < 20:
                    continue
                label = "x" if j == 0 else "y"
                if kind == "pull":
                    f = ROOT.TF1(f"fk_{label}_{det}", "gaus", -3, 3)
                    f.SetLineColor(col)
                    h.Fit(f, "QR0")
                    s = f"{label}: #mu={f.GetParameter(1):.2f}, #sigma={f.GetParameter(2):.2f}"
                    keep.append(f)
                else:
                    s = f"{label}: RMS={h.GetRMS():.2f} mrad"
                text.SetTextColor(col)
                text.DrawLatex(0.15, 0.85 - 0.06 * j, s)
            keep.append(text)
        cnv.Update()
        cnv.SaveAs(path + (")" if kind == "kink" else ""))
