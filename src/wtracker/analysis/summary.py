# WTracker - written by Noam Tal Hod (noam.hod@weizmann.ac.il)
"""A quick look at the reconstruction histograms of one run (``wtracker summary``; port of
scripts/postproc_analyzer.py): the cut flow, the seed/track multiplicities, chi2/dof, the per-chip responses, errors,
occupancies, cluster sizes and residuals, into <stem>_multiprocess_histograms_postprocessplots.pdf/.root.

The old script drew the per-chip pages on 2x2 canvases, so only the first four chips were shown; here every chip has a
pad (ELI: 5x2, the pad fixed by the chip number). The histograms in the ROOT file are the same."""
from __future__ import annotations

import math

from ..errors import WTrackerError
from ..geometry import Geometry
from ..io.paths import RunPaths, find_raw_file
from ..io.rootenv import import_root

ROOT = import_root()
mm2um = 1000

GLOBAL = ["h_cutflow", "h_nSeeds", "h_nSeeds_log", "h_nSeeds_mid", "h_nTracks", "h_nTracks_log", "h_nTracks_mid",
          "h_nTracks_success", "h_nTracks_success_log", "h_nTracks_success_mid", "h_nTracks_goodchi2",
          "h_nTracks_goodchi2_log", "h_nTracks_goodchi2_mid", "h_nTracks_selected", "h_nTracks_selected_log",
          "h_nTracks_selected_mid", "h_3Dchi2err_full", "h_3Dchi2err_all", "h_3Dchi2err", "h_3Dchi2err_zoom",
          "h_3Dchi2err_0to1"]


def per_chip_names(cfg):
    msk = "_masked" if not cfg["skipmasking"] else ""  # the masked histograms are not booked with skipmasking
    names = ["h_errors", "h_pix_occ_1D", "h_pix_occ_1D" + msk, "h_pix_occ_2D", "h_pix_occ_2D" + msk, "h_cls_occ_2D",
             "h_cls_occ_2D" + msk, "h_trk_occ_2D", "h_cls_size", "h_cls_size_zoom", "h_Chi2fit_res_trk2cls_pass_x",
             "h_Chi2fit_res_trk2cls_pass_y", "h_response_x", "h_response_y", "h_response_x_vs_csize",
             "h_response_y_vs_csize"]
    return list(dict.fromkeys(names))


def gethmax(h, norm=True):
    hmax, hint = 0, h.Integral()
    for b in range(h.GetNbinsX() + 1):
        y = h.GetBinContent(b) if not norm else h.GetBinContent(b) / hint
        hmax = y if y > hmax else hmax
    return hmax


def fit1(h, col, xmin, xmax):
    g1 = ROOT.TF1("g1", "gaus", xmin, xmax)
    g1.SetLineColor(col)
    h.Fit(g1, "EMRS")
    return g1


class Summary:
    def __init__(self, cfg, paths: RunPaths, log=print):
        self.cfg, self.paths, self.log = cfg, paths, log
        self.geo = Geometry(cfg)
        self.dets = cfg["detectors"]
        self.histos = {}
        self.input = paths.histograms
        self.root_path = self.input.with_name(self.input.stem + "_postprocessplots.root")
        self.pdf_path = self.root_path.with_suffix(".pdf")

    # ------------------------------------------------------------------------------------------------ reading
    def read(self):
        if not self.input.exists():
            raise WTrackerError(f"no reconstruction histograms {self.input}: run `wtracker reco` first")
        tfi = ROOT.TFile(str(self.input), "READ")
        for name in GLOBAL:
            o = tfi.Get(name)
            if not o:
                raise WTrackerError(f"{self.input} has no {name}")
            self.histos[name] = o.Clone(name)
            self.histos[name].SetDirectory(0)
        for prefx in per_chip_names(self.cfg):
            for det in self.dets:
                name = f"{prefx}_{det}"
                o = tfi.Get(f"{det}/{name}")
                if not o:
                    raise WTrackerError(f"{self.input} has no {det}/{name}")
                h = self.histos[name] = o.Clone(name)
                if det in h.GetTitle():
                    h.SetTitle(det)
                h.SetDirectory(0)
        tfi.Close()

    # ------------------------------------------------------------------------------------------------ canvases
    def chip_canvas(self):
        n = len(self.dets)
        if self.cfg["chip_pads"] == "number":
            nx, ny = self.cfg["chip_grid"]
            w, h = 500 * nx, 500 * ny
        else:
            nx = 2 if n <= 4 else 3
            ny = math.ceil(n / nx)
            w, h = 1200, 1000  # the old 2x2 size
        cnv = ROOT.TCanvas("cnv", "", w, h)
        cnv.Divide(nx, ny)
        return cnv

    def pad(self, cnv, idet, det):
        return cnv.cd(int(det.split("_")[-1]) + 1 if self.cfg["chip_pads"] == "number" else idet + 1)

    # ------------------------------------------------------------------------------------------------ pages
    def plot_chips_fit(self, pdf, prefix, xfitmin, xfitmax):
        for det in self.dets:
            h = self.histos[f"{prefix}_{det}"]
            h.SetLineColor(ROOT.kBlack)
            h.SetMarkerColor(ROOT.kBlack)
            h.SetMarkerSize(1)
            h.SetMarkerStyle(20)
            integral = h.Integral()
            if integral > 0:
                h.Scale(1. / integral)
            h.SetTitle(det)
            h.GetYaxis().SetTitle("Normalized")
        cnv = self.chip_canvas()
        keep = []
        for idet, det in enumerate(self.dets):
            p = self.pad(cnv, idet, det)
            p.SetTicks(1, 1)
            h = self.histos[f"{prefix}_{det}"]
            h.Draw("e1p")
            func = fit1(h, ROOT.kRed, xfitmin, xfitmax)
            s = ROOT.TLatex()
            s.SetNDC(1)
            s.SetTextAlign(13)
            s.SetTextColor(ROOT.kBlack)
            s.SetTextFont(22)
            s.SetTextSize(0.045)
            if "h_Chi2fit_res_trk2cls" in prefix:
                s.DrawLatex(0.17, 0.85, "Mean: %.2f #mum" % (mm2um * func.GetParameter(1)))
                s.DrawLatex(0.17, 0.78, "Sigma: %.2f #mum" % (mm2um * func.GetParameter(2)))
            if "h_response" in prefix:
                s.DrawLatex(0.17, 0.85, "Mean: %.2f" % func.GetParameter(1))
                s.DrawLatex(0.17, 0.78, "Sigma: %.2f" % func.GetParameter(2))
            if func.GetNDF() > 0:
                s.DrawLatex(0.2, 0.71, "#chi^{2}/N_{DOF}: %.2f" % (func.GetChisquare() / func.GetNDF()))
            p.RedrawAxis()
            keep.append((func, s))
        cnv.Update()
        cnv.SaveAs(pdf)

    def plot_1d(self, pdf, hname, logy, cnvx=500, cnvy=500, drawopt="hist", rebin=-1, addtotitle=""):
        cnv = ROOT.TCanvas("cnv", "", cnvx, cnvy)
        cnv.SetTicks(1, 1)
        if logy:
            cnv.SetLogy()
        h = self.histos[hname]
        if addtotitle != "":
            h.SetTitle(addtotitle)
        if rebin > 0:
            h.Rebin(rebin)
        h.Draw(drawopt)
        cnv.RedrawAxis()
        cnv.Update()
        cnv.SaveAs(pdf)

    def overlay_1d(self, pdf, hnames, legnd, cols, logy, cnvx=500, cnvy=500, drawopt="hist", rebin=-1, titles=""):
        cnv = ROOT.TCanvas("cnv", "", cnvx, cnvy)
        cnv.SetTicks(1, 1)
        if logy:
            cnv.SetLogy()
        if "_log" in hnames[0]:
            cnv.SetLogx()
        leg = ROOT.TLegend(0.5, 0.6, 0.8, 0.8)
        leg.SetFillStyle(4000)
        leg.SetFillColor(0)
        leg.SetTextFont(42)
        leg.SetBorderSize(0)
        hmax = -1
        for hname in hnames:
            if titles != "":
                self.histos[hname].SetTitle(titles)
            if rebin > 0:
                self.histos[hname].Rebin(rebin)
            y = gethmax(self.histos[hname], False)
            if y > hmax:
                hmax = y
        for ih, hname in enumerate(hnames):
            h = self.histos[hname]
            h.SetMaximum(hmax * 2)
            h.SetLineColor(cols[ih])
            h.SetFillColorAlpha(cols[ih], 0.4)
            h.Draw(drawopt if ih == 0 else drawopt + " same")
            if len(legnd):
                leg.AddEntry(h, legnd[ih], "f")
        if len(legnd):
            leg.Draw("same")
        cnv.RedrawAxis()
        cnv.SaveAs(pdf)

    def plot_chips_1d(self, pdf, prefix, logy, drawopt="hist", addtotitle=""):
        for det in self.dets:
            h = self.histos[f"{prefix}_{det}"]
            h.SetLineColor(ROOT.kBlack)
            if drawopt == "e1p":
                h.SetMarkerColor(ROOT.kBlack)
                h.SetMarkerSize(1)
                h.SetMarkerStyle(20)
            h.SetTitle(det + (" " + addtotitle if addtotitle != "" else ""))
        cnv = self.chip_canvas()
        for idet, det in enumerate(self.dets):
            p = self.pad(cnv, idet, det)
            p.SetTicks(1, 1)
            if logy:
                p.SetLogy()
            self.histos[f"{prefix}_{det}"].Draw(drawopt)
            p.RedrawAxis()
        cnv.Update()
        cnv.SaveAs(pdf)

    def plot_chips_2d(self, pdf, prefix, logz, addtotitle="", chiplines=None):
        for det in self.dets:
            self.histos[f"{prefix}_{det}"].SetTitle(det + (" " + addtotitle if addtotitle != "" else ""))
        cnv = self.chip_canvas()
        for idet, det in enumerate(self.dets):
            p = self.pad(cnv, idet, det)
            p.SetTicks(1, 1)
            if logz:
                p.SetLogz()
            self.histos[f"{prefix}_{det}"].Draw("colz")
            if chiplines is not None:
                chiplines[det].Draw()
            p.RedrawAxis()
        cnv.Update()
        cnv.SaveAs(pdf)

    def chip_lines(self):
        lines = {}
        for det, corners in self.geo.chips_2d().items():
            pl = lines[det] = ROOT.TPolyLine()
            for c in corners:
                pl.SetNextPoint(c[0], c[1])
            pl.SetNextPoint(corners[0][0], corners[0][1])
            pl.SetLineColor(ROOT.kGreen + 2)
        return lines

    def run(self):
        cfg = self.cfg
        self.read()
        tfo = ROOT.TFile(str(self.root_path), "RECREATE")
        pdf = str(self.pdf_path)
        msk = "_masked" if not cfg["skipmasking"] else ""
        self.plot_1d(pdf + "(", "h_cutflow", logy=True, cnvx=800, cnvy=500, drawopt="hist text0")
        self.overlay_1d(pdf, ["h_nSeeds_log", "h_nTracks_goodchi2_log", "h_nTracks_selected_log"],
                        ["Seeds", "Good #chi^{2} tracks", "Selected tracks"], [ROOT.kBlack, ROOT.kBlue, ROOT.kRed],
                        logy=True, titles="Hough transform based seeding & tracking;N per trigger;Triggers")
        for h in ("h_3Dchi2err_all", "h_3Dchi2err_full", "h_3Dchi2err", "h_3Dchi2err_zoom"):
            self.plot_1d(pdf, h, logy=True)
        self.plot_chips_fit(pdf, "h_response_x", -2., +2.)
        self.plot_chips_fit(pdf, "h_response_y", -2., +2.)
        self.plot_chips_2d(pdf, "h_response_x_vs_csize", logz=False)
        self.plot_chips_2d(pdf, "h_response_y_vs_csize", logz=False)
        self.plot_chips_1d(pdf, "h_errors", logy=False, drawopt="hist")
        self.plot_chips_1d(pdf, "h_pix_occ_1D" + msk, logy=True, drawopt="hist", addtotitle="Pixels")
        self.plot_chips_2d(pdf, "h_pix_occ_2D" + msk, logz=False, addtotitle="Pixels")
        self.plot_chips_2d(pdf, "h_cls_occ_2D" + msk, logz=False, addtotitle="Clusters")
        self.plot_chips_2d(pdf, "h_trk_occ_2D", logz=False, addtotitle="Tracks", chiplines=self.chip_lines())
        self.plot_chips_1d(pdf, "h_cls_size", logy=True, drawopt="e1p")
        self.plot_chips_1d(pdf, "h_cls_size_zoom", logy=False, drawopt="e1p")
        self.plot_chips_fit(pdf, "h_Chi2fit_res_trk2cls_pass_x", -0.012, +0.012)
        self.plot_chips_fit(pdf + ")", "h_Chi2fit_res_trk2cls_pass_y", -0.012, +0.012)
        tfo.cd()
        for h in self.histos.values():
            h.Write()
        tfo.Write()
        tfo.Close()
        self.log(f"output: {self.pdf_path}")
        return self.pdf_path


def summarize(cfg, output_root, log=print):
    if cfg.job is None or cfg.run is None:
        raise WTrackerError("summary needs a job and a run")
    from ..plotting import set_style
    set_style()
    raw = find_raw_file(cfg["inputfile"], cfg["is_file_per_shot"])
    paths = RunPaths(output_root, cfg.job.name, cfg.run, raw, cfg["run_digits"], cfg["hfilesufx"])
    return Summary(cfg, paths, log).run()
