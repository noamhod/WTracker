# WTracker - written by Noam Tal Hod (noam.hod@weizmann.ac.il)
"""The histograms of the reconstruction step (port of tracker_lib/hists.py).

The names, titles, binnings and the booking order are those of the old code, so the output file
(<run>_multiprocess_histograms.root, one directory per chip) can be read by the old downstream scripts and compared
bin by bin. With RUN.hists_light the large maps are single precision and without Sumw2.
"""
from __future__ import annotations

import array
import math

import numpy as np

from .. import geometry as G
from ..io.rootenv import import_root
from .pixels import DAQ_ERRORS

LIGHT_MIN_CELLS = 100000
COUNTERS = ["Pixels/layer", "Clusters/layer", "Track Seeds", "Good Tracks", "Selected Tracks"]
MULTIPLICITY_FAMILY = [("", 250, 0, 250), ("_log", None, None, None), ("_full", 2000, 0, 20000), ("_mid", 100, 0, 100),
                       ("_zoom", 40, 0, 40)]


def log_binning(nbins, xmin, xmax):
    ROOT = import_root()
    logmin, logmax = math.log10(xmin), math.log10(xmax)
    w = (logmax - logmin) / nbins
    return array.array("d", [xmin] + [ROOT.TMath.Power(10, (logmin + i * w)) for i in range(1, nbins + 1)])


class RecoHistograms(dict):
    """{name: ROOT histogram}."""

    def __init__(self, cfg, geo):
        super().__init__()
        self.cfg = cfg
        self.geo = geo
        self.ROOT = ROOT = import_root()
        ROOT.TH1.AddDirectory(ROOT.kFALSE)
        self._book()

    # ------------------------------------------------------------------------------------------------ booking
    def _h1(self, name, *args):
        self[name] = self.ROOT.TH1D(name, *args)
        return self[name]

    def _h1c(self, name, *args):
        self[name] = (self.ROOT.TH1F if self.cfg["hists_light"] else self.ROOT.TH1D)(name, *args)

    def _h2(self, name, *args):
        self[name] = self.ROOT.TH2D(name, *args)

    def _h2c(self, name, *args):
        self[name] = (self.ROOT.TH2F if self.cfg["hists_light"] else self.ROOT.TH2D)(name, *args)

    def _family(self, base, title, arr):
        for sfx, n, lo, hi in MULTIPLICITY_FAMILY:
            if sfx == "_log":
                self._h1(base + sfx, title, len(arr) - 1, arr)
            else:
                self._h1(base + sfx, title, n, lo, hi)

    def _book(self):
        cfg, ROOT = self.cfg, self.ROOT
        domask = not cfg["skipmasking"]
        pxn, pxlo, pxhi = cfg["npix_x"] + 1, -0.5, cfg["npix_x"] + 0.5
        pyn, pylo, pyhi = cfg["npix_y"] + 1, -0.5, cfg["npix_y"] + 0.5
        absRes, absChi2 = 0.05, 20
        if cfg["runtype"] == "source":
            absRes *= 20
            absChi2 *= 20
        nResBins = int(absRes * 600)
        chipXmin = -(cfg["chipXlab"] * (1. + cfg["lut_scaleX"])) / 2.
        chipXmax = +(cfg["chipXlab"] * (1. + cfg["lut_scaleX"])) / 2.
        chipYmin = -(cfg["chipYlab"] * (1. + cfg["lut_scaleY"])) / 2.
        chipYmax = +(cfg["chipYlab"] * (1. + cfg["lut_scaleY"])) / 2.
        nXchip = 600
        trkarr = log_binning(75, 0.5, 3000)
        theta2arr = log_binning(100, 1e-8, 1e-3)
        lab = self.geo.chips_2d()  # each chip's own lab-frame box: [0] = (xmin, ymin), [2] = (xmax, ymax)
        pxlabn, pylabn = pyn, pxn

        h = self._h1("h_events", ";;Events", 1, 0, 1)
        h.GetXaxis().SetBinLabel(1, "")
        h = self._h1("h_errors", ";;Events", len(DAQ_ERRORS), 0, len(DAQ_ERRORS))
        for b in range(1, len(DAQ_ERRORS) + 1):
            h.GetXaxis().SetBinLabel(b, DAQ_ERRORS[b - 1])
        h = self._h1("h_counters", ";;Frequency", len(COUNTERS), 0, len(COUNTERS))
        for b in range(1, len(COUNTERS) + 1):
            h.GetXaxis().SetBinLabel(b, COUNTERS[b - 1])
        h = self._h1("h_cutflow", ";;Events", 15, 0, 15)
        for b in range(1, len(cfg["cuts"]) + 1):
            cutname = cfg["cuts"][b - 1]
            if cutname == "#chi^{2}/N_{DoF}#leqX":  # the chi2/dof cut is a window
                cutname = f'{cfg["cut_chi2dof_min"]}#leq#chi^{{2}}/N_{{DoF}}#leq{cfg["cut_chi2dof_max"]}'
            h.GetXaxis().SetBinLabel(b, cutname)
        t = ";#chi^{2}/N_{dof};Tracks"
        self._h1("h_3Dchi2err", t, 200, 0, absChi2)
        self._h1("h_3Dchi2err_all", t, 500, 0, absChi2 * 200)
        self._h1("h_3Dchi2err_full", t, 200, 0, absChi2 * 10)
        self._h1("h_3Dchi2err_zoom", t, 200, 0, absChi2 / 5.)
        self._h1("h_3Dchi2err_0to1", t, 200, 0, 1.)
        self._h1("h_npix", ";N_{pixels}/detector;Events", 30, 0, 30)
        self._h1("h_Chi2fit_res_trk2vtx_x", ";x_{trk}-x_{vtx} [mm];Events", nResBins, -absRes, +absRes)
        self._h1("h_Chi2fit_res_trk2vtx_y", ";y_{trk}-y_{vtx} [mm];Events", nResBins, -absRes, +absRes)
        tp, tc = ";N_{pixels}/layer;Events", ";N_{clusters}/layer;Events"
        self._h1("h_nPixels_all_even", tp, 200, 0, 200)
        self._h1("h_nPixels_all_odd", tp, 200, 0, 200)
        self._h1("h_nPixels_all_btrfly_even", tp, 50, 0, 50)
        self._h1("h_nPixels_all_btrfly_odd", tp, 50, 0, 50)
        self._h1("h_nPixels_all_shuttered", tp, 200, 0, 200)
        self._h1("h_nPixels_all_btrfly_shuttered", tp, 50, 0, 50)
        self._h1("h_nPixels_hitperlyr_even", tp, 200, 0, 200)
        self._h1("h_nPixels_hitperlyr_odd", tp, 200, 0, 200)
        self._h1("h_nClusters_hitperlyr_even", tc, 100, 0, 100)
        self._h1("h_nClusters_hitperlyr_odd", tc, 100, 0, 100)
        self._h1("h_nPixels_hitperlyr_btrfly_even", tp, 50, 0, 50)
        self._h1("h_nPixels_hitperlyr_btrfly_odd", tp, 50, 0, 50)
        self._h1("h_nClusters_hitperlyr_btrfly_even", tc, 20, 0, 20)
        self._h1("h_nClusters_hitperlyr_btrfly_odd", tc, 20, 0, 20)
        self._h1("h_nPixels_hitperlyr_shuttered", tp, 200, 0, 200)
        self._h1("h_nPixels_hitperlyr_btrfly_shuttered", tp, 50, 0, 50)
        self._h1("h_nClusters_hitperlyr_shuttered", tc, 100, 0, 100)
        self._h1("h_nClusters_hitperlyr_btrfly_shuttered", tc, 20, 0, 20)
        for k in ("even", "odd", "shuttered"):
            self._h1(f"h_nTracks_{k}", ";N_{tracks};Events", 15, 0, 15)
        self._h1("h_nStaves", ";N_{staves}/Event;Events", len(cfg["staves"]), +0.5, len(cfg["staves"]) + 0.5)
        self._h1("h_nDetectors", ";N_{detectors}/Event;Events", len(cfg["detectors"]), 0.5, len(cfg["detectors"]) + 0.5)
        self._h1("h_nTandemLayers", ";N_{layers}/Event;Events", cfg["layers"], 0.5, cfg["layers"] + 0.5)
        self._h1("h_npairs_in_cell_all", ";N_{layer-pairs} in cell;Cells", 12, -0.5, 11.5)
        self._h1("h_npairs_in_cell_pivot", ";N_{layer-pairs} in accepted cell;Cells", 12, -0.5, 11.5)
        self._h1("h_npairs_in_cell_trk", ";N_{layer-pairs} in track's cell;Tracks", 12, -0.5, 11.5)
        self._family("h_nTunnels", ";N_{tunnels}/Event;Events", trkarr)
        self._family("h_nSeeds", ";N_{seeds}/Event;Events", trkarr)
        for k in ("", "_success", "_goodchi2", "_selected", "_butterfly"):
            self._family("h_nTracks" + k, ";N_{tracks}/Event;Events", trkarr)
        self._h1("h_MLE_theta2", ";MLE #theta^{2};Tracks", len(theta2arr) - 1, theta2arr)
        self._h1("h_Chi2_phi", ";Chi2 fit: #phi;Tracks", 100, -np.pi, +np.pi)
        self._h1("h_Chi2_theta", ";Chi2 fit: #theta;Tracks", 100, 0, np.pi)
        self._h1("h_Chi2_theta_weighted", ";Chi2 fit: #theta weighted;Tracks", 100, 0, np.pi)
        t3 = ";x [mm] w/alignment;y [mm] w/alignment;z [mm]"
        for k in ("tru", "cls", "trk"):
            self[f"h_{k}_3D"] = ROOT.TH3D(f"h_{k}_3D", t3, 100, chipXmin, chipXmax, 50, chipYmin, chipYmax, 50, -5, 95)
        tb = (80, 0., 2. * cfg["pix_x"], 80, 0., 2. * cfg["pix_y"])
        self._h2("h_csize_vs_trupos", ";x_{tru} [mm]; y_{tru} [mm];Mean cluster size", *tb)
        self._h2("h_ntrks_vs_trupos", ";x_{tru} [mm]; y_{tru} [mm];Mean cluster size", *tb)
        for j, lbl in (("1", "=1"), ("2", "=2"), ("3", "=3"), ("4", "=4"), ("n", ">4")):
            self._h2(f"h_csize_{j}_vs_trupos", f";x_{{tru}} [mm]; y_{{tru}} [mm];Cluster size{lbl}", *tb)
            self._h2(f"h_ntrks_{j}_vs_trupos", f";x_{{tru}} [mm]; y_{{tru}} [mm];Cluster size{lbl}", *tb)

        for det in cfg["detectors"]:
            h = self._h1("h_errors_" + det, ";;Events", len(DAQ_ERRORS), 0, len(DAQ_ERRORS))
            for b in range(1, len(DAQ_ERRORS) + 1):
                h.GetXaxis().SetBinLabel(b, DAQ_ERRORS[b - 1])
            self._h1("h_nPixels_even_" + det, ";N_{pixels};Events", 200, 0, 200)
            self._h1("h_nPixels_odd_" + det, ";N_{pixels};Events", 200, 0, 200)
            self._h1("h_nPixels_btrfly_even_" + det, ";N_{pixels}/detector;Events", 50, 0, 50)
            self._h1("h_nPixels_btrfly_odd_" + det, ";N_{pixels}/detector;Events", 50, 0, 50)
            self._h1("h_nClusters_even_" + det, ";N_{clusters};Events", 100, 0, 100)
            self._h1("h_nClusters_odd_" + det, ";N_{clusters};Events", 100, 0, 100)
            self._h1("h_nClusters_btrfly_even_" + det, ";N_{clusters}/detector;Events", 20, 0, 20)
            self._h1("h_nClusters_btrfly_odd_" + det, ";N_{clusters}/detector;Events", 20, 0, 20)
            npix = cfg["npix_x"] * cfg["npix_y"]
            self._h1c("h_pix_occ_1D_" + det, ";Pixel;Hits", npix, 1, npix + 1)
            if domask:
                self._h1c("h_pix_occ_1D_masked_" + det, ";Pixel;Hits", npix, 1, npix + 1)
            self._h2c("h_pix_occ_2D_" + det, ";x;y;Hits", pxn, pxlo, pxhi, pyn, pylo, pyhi)
            if domask:
                self._h2c("h_pix_occ_2D_masked_" + det, ";x;y;Hits", pxn, pxlo, pxhi, pyn, pylo, pyhi)
            xlabmin, ylabmin = lab[det][0]
            xlabmax, ylabmax = lab[det][2]
            labb = (pxlabn, xlabmin, xlabmax, pylabn, ylabmin, ylabmax)
            self._h2c("h_pix_occ_2D_labframe_" + det, ";x;y;Hits", *labb)
            if domask:
                self._h2c("h_pix_occ_2D_labframe_masked_" + det, ";x;y;Hits", *labb)
            clsb = (cfg["npix_x"] + 1, -cfg["chipX"] / 2., +cfg["chipX"] / 2., cfg["npix_y"] + 1, -cfg["chipY"] / 2., +cfg["chipY"] / 2.)
            self._h2c("h_cls_occ_2D_" + det, ";x [mm];y [mm];Clusters", *clsb)
            if domask:
                self._h2c("h_cls_occ_2D_masked_" + det, ";x [mm];y [mm];Clusters", *clsb)
            self._h2c("h_cls_occ_2D_labframe_" + det, ";x [mm];y [mm];Clusters", *labb)
            if domask:
                self._h2c("h_cls_occ_2D_labframe_masked_" + det, ";x [mm];y [mm];Clusters", *labb)
            self._h2c("h_pix_occ_2D_labframe_btrfly_" + det, ";x;y;Hits", *labb)
            self._h2c("h_cls_occ_2D_labframe_btrfly_" + det, ";x [mm];y [mm];Clusters", *labb)
            # the fitted track is in the full lab frame: centre the box on this chip's lab box, with the lut margin
            occxc, occyc = (xlabmin + xlabmax) / 2., (ylabmin + ylabmax) / 2.
            occxh = (xlabmax - xlabmin) * (1. + cfg["lut_scaleX"]) / 2.
            occyh = (ylabmax - ylabmin) * (1. + cfg["lut_scaleY"]) / 2.
            occb = (nXchip, occxc - occxh, occxc + occxh, nXchip, occyc - occyh, occyc + occyh)
            self._h2c("h_trk_occ_2D_" + det, ";x [mm] w/alignment;y [mm] w/alignment;Tracks", *occb)
            self._h2c("h_tru_occ_2D_" + det, ";x [mm];y [mm];Tracks", *occb)
            self._h1("h_ncls_" + det, ";Number of clusters;Events", 1, 0, 1)
            if domask:
                self._h1("h_ncls_masked_" + det, ";Number of clusters;Events", 1, 0, 1)
            self._h1("h_cls_size_" + det, ";Cluster size;Events", 100, 0.5, 100.5)
            if domask:
                self._h1("h_cls_size_masked_" + det, ";Cluster size;Events", 100, 0.5, 100.5)
            self._h1("h_cls_size_zoom_" + det, ";Cluster size;Events", 11, 0.5, 11.5)
            if domask:
                self._h1("h_cls_size_zoom_masked_" + det, ";Cluster size;Events", 11, 0.5, 11.5)
            self._h1("h_cls_size_ncol_" + det, ";Cluster size in x;Events", 50, 0.5, 50.5)
            if domask:
                self._h1("h_cls_size_ncol_masked_" + det, ";Cluster size in x;Events", 50, 0.5, 50.5)
            self._h1("h_cls_size_nrow_" + det, ";Cluster size in y;Events", 50, 0.5, 50.5)
            if domask:
                self._h1("h_cls_size_nrow_masked_" + det, ";Cluster size in y;Events", 50, 0.5, 50.5)
            cx = (cfg["npix_x"] + 1, -cfg["chipX"] / 2., +cfg["chipX"] / 2., 100, 0.5, 100.5)
            cy = (cfg["npix_y"] + 1, -cfg["chipY"] / 2., +cfg["chipY"] / 2., 100, 0.5, 100.5)
            self._h2c("h_csize_vs_x_" + det, ";x;Cluster size;Clusters", *cx)
            if domask:
                self._h2c("h_csize_vs_x_masked_" + det, ";x;Cluster size;Clusters", *cx)
            self._h2c("h_csize_vs_y_" + det, ";y;Cluster size;Clusters", *cy)
            if domask:
                self._h2c("h_csize_vs_y_masked_" + det, ";y;Cluster size;Clusters", *cy)
            self._h1("h_response_x_" + det, ";#frac{x_{trk}-x_{cls}}{#sigma(x_{cls})};Tracks", 100, -12.5, +12.5)
            self._h1("h_response_y_" + det, ";#frac{y_{trk}-y_{cls}}{#sigma(y_{cls})};Tracks", 100, -12.5, +12.5)
            self._h2("h_response_x_vs_csize_" + det, ";Cluster size in x;#frac{x_{trk}-x_{cls}}{#sigma(x_{cls})};Tracks", 10, 1, 11, 50, -12.5, +12.5)
            self._h2("h_response_y_vs_csize_" + det, ";Cluster size in y;#frac{y_{trk}-y_{cls}}{#sigma(y_{cls})};Tracks", 10, 1, 11, 50, -12.5, +12.5)
            for kind in ("", "pass_"):
                for ax in ("x", "y"):
                    self._h1(f"h_Chi2fit_res_trk2cls_{kind}{ax}_{det}", f";{det} {ax}_{{trk}}-{ax}_{{cls}} [mm];Events", nResBins, -absRes, +absRes)
            for rng, mul in (("mid", 5), ("full", 50)):
                for kind in ("", "pass_"):
                    for ax in ("x", "y"):
                        self._h1(f"h_Chi2fit_res_trk2cls_{kind}{ax}_{rng}_{det}", f";{det} {ax}_{{trk}}-{ax}_{{cls}} [mm];Events",
                                 nResBins * 2, -absRes * mul, +absRes * mul)
            self._h2("h_csize_vs_trupos_" + det, ";x_{tru} [mm]; y_{tru} [mm];Mean cluster size", *tb)
            self._h2("h_ntrks_vs_trupos_" + det, ";x_{tru} [mm]; y_{tru} [mm];Mean cluster size", *tb)
            for j, lbl in (("1", "=1"), ("2", "=2"), ("3", "=3"), ("4", "=4"), ("n", ">4")):
                self._h2(f"h_csize_{j}_vs_trupos_{det}", f";x_{{tru}} [mm]; y_{{tru}} [mm];Cluster size{lbl}", *tb)
                self._h2(f"h_ntrks_{j}_vs_trupos_{det}", f";x_{{tru}} [mm]; y_{{tru}} [mm];Cluster size{lbl}", *tb)
            self._h2c("h_big_cls_2D_" + det, ";Fit x; Fit y", pxn, pxlo, pxhi, pyn, pylo, pyhi)
            for ax in ("x", "y"):
                self._h1(f"h_Chi2fit_res_trk2tru_{ax}_{det}", f";{det} {ax}_{{trk}}-{ax}_{{tru}} [mm];Events", nResBins, -absRes, +absRes)
            for rng, mul in (("mid", 5), ("full", 50)):
                for ax in ("x", "y"):
                    self._h1(f"h_Chi2fit_res_trk2tru_{ax}_{rng}_{det}", f";{det} {ax}_{{trk}}-{ax}_{{tru}} [mm];Events",
                             nResBins * 2, -absRes * mul, +absRes * mul)
        if cfg["isMC"] and cfg["isFakeMC"]:
            self._book_mctruth()
        for hist in self.values():
            hist.SetLineColor(ROOT.kBlack)
            if cfg["hists_light"] and hist.GetNcells() > LIGHT_MIN_CELLS:
                continue  # the big maps are filled with weight 1: ROOT gives sqrt(N) without Sumw2
            hist.Sumw2()

    def _book_mctruth(self):
        self.update(book_mctruth_production(self.cfg))
        self.update(book_mctruth_occupancy(self.cfg))

    # ------------------------------------------------------------------------------------------------ filling
    def fill_pixels(self, det, pixels, masked, sel):
        cfg = self.cfg
        h2 = self["h_pix_occ_2D_" + det]
        for pix in pixels:
            i = h2.FindBin(pix.x, pix.y)
            self["h_pix_occ_1D_" + det].AddBinContent(i, 1)
            h2.Fill(pix.x, pix.y)
            self["h_pix_occ_2D_labframe_" + det].Fill(pix.xTmm, pix.yTmm)
            if cfg["cut_RoI_btrfly"] and sel.butterfly_xy(pix.x, pix.y, det):
                self["h_pix_occ_2D_labframe_btrfly_" + det].Fill(pix.xTmm, pix.yTmm)
            if not cfg["skipmasking"] and i not in masked:
                self["h_pix_occ_1D_masked_" + det].AddBinContent(i, 1)
                self["h_pix_occ_2D_masked_" + det].Fill(pix.x, pix.y)
                self["h_pix_occ_2D_labframe_masked_" + det].Fill(pix.xTmm, pix.yTmm)

    def fill_clusters(self, det, clusters, masked, sel):
        cfg = self.cfg
        for c in clusters:
            noisy = False
            if not cfg["skipmasking"]:
                for pix in c.pixels:
                    if self["h_pix_occ_2D_" + det].FindBin(pix.x, pix.y) in masked:
                        noisy = True
                        break
            self["h_cls_3D"].Fill(c.xTnoGmm, c.yTnoGmm, c.zTnoGmm)
            self["h_ncls_" + det].Fill(0.5, len(clusters))
            self["h_cls_occ_2D_" + det].Fill(c.xmm, c.ymm)
            self["h_cls_occ_2D_labframe_" + det].Fill(c.xTmm, c.yTmm)
            if cfg["cut_RoI_btrfly"] and sel.butterfly_xy(c.x, c.y, det):
                self["h_cls_occ_2D_labframe_btrfly_" + det].Fill(c.xTmm, c.yTmm)
            self["h_cls_size_" + det].Fill(c.n)
            self["h_cls_size_zoom_" + det].Fill(c.n)
            self["h_cls_size_ncol_" + det].Fill(c.nx)
            self["h_cls_size_nrow_" + det].Fill(c.ny)
            self["h_csize_vs_x_" + det].Fill(c.xmm, c.n)
            self["h_csize_vs_y_" + det].Fill(c.ymm, c.n)
            if not cfg["skipmasking"] and not noisy:
                self["h_ncls_masked_" + det].Fill(0.5, len(clusters))
                self["h_cls_occ_2D_masked_" + det].Fill(c.xmm, c.ymm)
                self["h_cls_occ_2D_labframe_masked_" + det].Fill(c.xTmm, c.yTmm)
                self["h_cls_size_masked_" + det].Fill(c.n)
                self["h_cls_size_zoom_masked_" + det].Fill(c.n)
                self["h_cls_size_ncol_masked_" + det].Fill(c.nx)
                self["h_cls_size_nrow_masked_" + det].Fill(c.ny)
                self["h_csize_vs_x_masked_" + det].Fill(c.xmm, c.n)
                self["h_csize_vs_y_masked_" + det].Fill(c.ymm, c.n)

    def fill_mctruth_occupancy(self, pixels, clusters):
        cfg = self.cfg
        if not (cfg["isMC"] and cfg["isFakeMC"]) or "h_mctruth_pix_sig_" + cfg["detectors"][0] not in self:
            return
        for det in cfg["detectors"]:
            for p in pixels.get(det, []):
                tr = getattr(p, "truth", None)
                if tr is not None:
                    self[f"h_mctruth_pix_{'sig' if tr['pid'] >= 0 else 'bkg'}_{det}"].Fill(p.x, p.y)
            for c in clusters.get(det, []):
                tr = getattr(c, "truth", None)
                if tr is not None:
                    self[f"h_mctruth_cls_{'sig' if tr['pid'] >= 0 else 'bkg'}_{det}"].Fill(c.x, c.y)

    def fill_mctruth_production(self, tr):
        fill_mctruth_production(self, tr)

    def fill_mctruth_from_clusters(self, clusters):
        """Once per distinct true particle that left a cluster."""
        cfg = self.cfg
        if not (cfg["isMC"] and cfg["isFakeMC"]):
            return
        seen = {}
        for det, cls in clusters.items():
            for c in cls:
                tr = getattr(c, "truth", None)
                if tr is not None and tr["pid"] >= 0 and tr["pid"] not in seen:
                    seen[tr["pid"]] = tr
        for tr in seen.values():
            self.fill_mctruth_production(tr)

    def fill_fit_occupancy(self, detectors, params):
        for det in detectors:
            x, y, z = G.line(self.cfg["rdetectors"][det][2], params)
            self["h_trk_occ_2D_" + det].Fill(x, y)
            self["h_trk_3D"].Fill(x, y, z)

    def fill_response(self, detectors, points, errors, direction, centroid, nxs, nys, chi2ndof, chi2threshold=100.):
        """The pulls (track - cluster) / error per chip. Note: nxs, nys are in the order of the track's clusters
        dictionary, as the old code had them."""
        vtx = self.cfg["doVtx"]
        for idet, det in enumerate(detectors):
            if chi2ndof > chi2threshold:
                continue
            resx, resy = G.residual_track_to_cluster(det, detectors, points, direction, centroid, vertex_first=vtx, errors=errors)
            self["h_response_x_" + det].Fill(resx)
            self["h_response_y_" + det].Fill(resy)
            self["h_response_x_vs_csize_" + det].Fill(nxs[idet], resx)
            self["h_response_y_vs_csize_" + det].Fill(nys[idet], resy)

    def fill_residuals(self, detectors, points, direction, centroid, chi2ndof, hname, chi2threshold=1e10):
        vtx = self.cfg["doVtx"]
        for det in detectors:
            if chi2ndof > chi2threshold:
                continue
            dx, dy = G.residual_track_to_cluster(det, detectors, points, direction, centroid, vertex_first=vtx)
            for sfx in ("", "_mid", "_full"):
                self[f"{hname}_x{sfx}_{det}"].Fill(dx)
                self[f"{hname}_y{sfx}_{det}"].Fill(dy)

    def fill_vertex_residuals(self, vtx, direction, centroid):
        dxv, dyv = G.residual_track_to_vertex(vtx, direction, centroid)
        self["h_Chi2fit_res_trk2vtx_x"].Fill(dxv)
        self["h_Chi2fit_res_trk2vtx_y"].Fill(dyv)

    # ------------------------------------------------------------------------------------------------ the end
    def add(self, other):
        """Add another worker's histograms (same booking)."""
        for name, h in self.items():
            h.Add(other[name])

    def postprocess(self):
        """The mean cluster size vs the true position: csize / ntrks."""
        names = ["h_csize_vs_trupos"] + [f"h_csize_{j}_vs_trupos" for j in ("1", "2", "3", "4", "n")]
        for base in names:
            for name in [base] + [f"{base}_{det}" for det in self.cfg["detectors"]]:
                new = name.replace("csize", "mean")
                self[new] = self[name].Clone(new)
                self[new].Divide(self[name.replace("csize", "ntrks")])

    def write(self, path):
        """One ROOT file, a directory per chip for the per-chip histograms (any name that contains the chip name)."""
        ROOT, cfg = self.ROOT, self.cfg
        f = ROOT.TFile(str(path), "RECREATE")
        for det in cfg["detectors"]:
            f.mkdir(det)
        f.cd()
        for name, h in self.items():
            detdir = ""
            for det in cfg["detectors"]:
                if det in name:
                    detdir = det
            if detdir:
                f.cd(detdir)
                h.Write()
                f.cd()
            else:
                h.Write()
        f.Close()


# ---------------------------------------------------------------------------------------------------- MC truth
def book_mctruth_production(cfg) -> dict:
    """The MC truth at the production point of the particles that left a cluster (fake MC only)."""
    ROOT = import_root()
    h = {}
    h["h_mctruth_vz"] = ROOT.TH1D("h_mctruth_vz", "MC truth: production z;z_{prod} [mm];Particles", 200, -3500, 500)
    h["h_mctruth_vx"] = ROOT.TH1D("h_mctruth_vx", "MC truth: production x;x_{prod} [mm];Particles", 200, -25, 25)
    h["h_mctruth_vy"] = ROOT.TH1D("h_mctruth_vy", "MC truth: production y;y_{prod} [mm];Particles", 200, -25, 50)
    h["h_mctruth_vy_vs_vx"] = ROOT.TH2D("h_mctruth_vy_vs_vx", "MC truth: production y vs x;x_{prod} [mm];y_{prod} [mm]", 150, -25, 25, 150, -25, 50)
    h["h_mctruth_E"] = ROOT.TH1D("h_mctruth_E", "MC truth: production energy;E [GeV];Particles", 200, 0, 12)
    h["h_mctruth_pz"] = ROOT.TH1D("h_mctruth_pz", "MC truth: p_{z};p_{z} [GeV];Particles", 200, 0, 12)
    h["h_mctruth_px"] = ROOT.TH1D("h_mctruth_px", "MC truth: p_{x};p_{x} [GeV];Particles", 200, -0.2, 0.2)
    h["h_mctruth_py"] = ROOT.TH1D("h_mctruth_py", "MC truth: p_{y};p_{y} [GeV];Particles", 200, -0.2, 0.6)
    h["h_mctruth_py_vs_px"] = ROOT.TH2D("h_mctruth_py_vs_px", "MC truth: p_{y} vs p_{x};p_{x} [GeV];p_{y} [GeV]", 150, -0.2, 0.2, 150, -0.2, 0.6)
    h["h_mctruth_theta_yz"] = ROOT.TH1D("h_mctruth_theta_yz", "MC truth: #theta_{yz};#theta_{yz} [rad];Particles", 200, -0.05, 0.10)
    h["h_mctruth_theta_xz"] = ROOT.TH1D("h_mctruth_theta_xz", "MC truth: #theta_{xz};#theta_{xz} [rad];Particles", 200, -0.05, 0.05)
    return h


def book_mctruth_occupancy(cfg) -> dict:
    """Per chip, the truth occupancy in pixel coordinates: from a track (signal, red) or background (blue)."""
    ROOT = import_root()
    TH2 = ROOT.TH2F if cfg["hists_light"] else ROOT.TH2D
    h = {}
    for det in cfg["detectors"]:
        for what in ("pix", "cls"):
            for src in ("sig", "bkg"):
                nm = f"h_mctruth_{what}_{src}_{det}"
                ttl = f"{det} truth {'pixels' if what == 'pix' else 'clusters'} ({'signal' if src == 'sig' else 'background'})"
                h[nm] = TH2(nm, ttl + ";x [pixel];y [pixel]", 256, 0, cfg["npix_x"], 128, 0, cfg["npix_y"])
                h[nm].SetMarkerColor(ROOT.kRed if src == "sig" else ROOT.kBlue)
                h[nm].SetMarkerStyle(20)
                h[nm].SetMarkerSize(0.25)
    return h


def fill_mctruth_production(histos, tr):
    """Once per true particle (dedupe on the pid first); background (pid < 0) has no production point."""
    if tr is None or "h_mctruth_E" not in histos or tr.get("pid", 0) < 0:
        return
    E = tr["E"]
    tx, ty = math.tan(tr["thx"]), math.tan(tr["thy"])
    dz = 1. / math.sqrt(1. + tx * tx + ty * ty)
    px, py, pz = E * tx * dz, E * ty * dz, E * dz  # GeV electrons: p = E to well under a permille
    histos["h_mctruth_vz"].Fill(tr["vz"])
    histos["h_mctruth_vx"].Fill(tr["vx"])
    histos["h_mctruth_vy"].Fill(tr["vy"])
    histos["h_mctruth_vy_vs_vx"].Fill(tr["vx"], tr["vy"])
    histos["h_mctruth_E"].Fill(E)
    histos["h_mctruth_pz"].Fill(pz)
    histos["h_mctruth_px"].Fill(px)
    histos["h_mctruth_py"].Fill(py)
    histos["h_mctruth_py_vs_px"].Fill(px, py)
    histos["h_mctruth_theta_yz"].Fill(tr["thy"])
    histos["h_mctruth_theta_xz"].Fill(tr["thx"])
