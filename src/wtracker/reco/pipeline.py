# WTracker - written by Noam Tal Hod (noam.hod@weizmann.ac.il)
"""The reconstruction of one event: raw entry -> pixels -> clusters -> Hough seeds -> fitted tracks -> selections,
filling the reconstruction histograms (port of the event loop of scripts/multiproc_analyzer.py).

    rec = Reconstruction(cfg, geo, masked, badtriggers)
    for i, evt in raw.entries(first, last):
        event = rec.process(i, evt, meta)      # an objects.Event; written to the event store by the caller
    rec.histos                                 # the RecoHistograms of this range

Every event is returned (and stored), also those that stop at a cut; the cut flow says where each stopped.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np

from ..errors import WTrackerError
from ..fitting.track_fit import TrackFitter
from ..io.raw import event_header, is_preprocessed
from ..objects import Event, TrackSeed
from .clustering import find_clusters
from .histograms import RecoHistograms
from .pixels import DAQ_ERRORS, PixelMatrix, daq_errors, good_pixels, pixels_from_event
from .seeding import HoughSeeder
from .selections import Selections, resolve_shared_clusters


class Reconstruction:
    def __init__(self, cfg, geo, masked, badtriggers=(), log=print, verbose=False, display_page=None):
        self.cfg = cfg
        self.geo = geo
        self.masked = masked
        self.badtriggers = set(int(t) for t in badtriggers)
        self.log = log
        self.verbose = verbose
        self.preprocessed = is_preprocessed(cfg["inputfile"])
        self.histos = RecoHistograms(cfg, geo)
        self.matrix = PixelMatrix.from_config(cfg)
        self.seeder = HoughSeeder(cfg, geo, log=log)
        self.fitter = TrackFitter(cfg, geo)
        self.sel = Selections(cfg, geo)
        self._cutbin = {name: i for i, name in enumerate(cfg["cuts"])}
        self.display_page = display_page  # trigger -> the page of its display (plot_online_evtdisp)
        self._display = None

    def _cut(self, name):
        """Count the event in the cut-flow stage `name`, if CUTS.cuts lists it."""
        if name in self._cutbin:
            self.histos["h_cutflow"].Fill(self._cutbin[name])

    # ------------------------------------------------------------------------------------------------ one event
    def process(self, ievt, evt, meta, runnumber=None) -> Event:
        """The event of tree entry ievt, ready to store: without the clusters' pixel lists unless
        RUN.saveprimitive_pixels (the old code kept them always)."""
        event = self._process(ievt, evt, meta, runnumber)
        if not self.cfg["saveprimitive_pixels"]:
            event.drop_cluster_pixels()
        return event

    def _process(self, ievt, evt, meta, runnumber=None) -> Event:
        cfg, H, sel = self.cfg, self.histos, self.sel
        dets = cfg["detectors"]
        hdr = event_header(evt, cfg)
        event = Event(meta, hdr.trigger, hdr.epics_pulseid, hdr.epics_realpid, hdr.epics_parity, hdr.epics_shutter,
                      hdr.epics_time_s, hdr.epics_time_ns, hdr.epics_run_num, hdr.timestamp_begin, hdr.timestamp_end,
                      hdr.magnets, hdr.acceleratordata, saveprimitive=cfg["saveprimitive_pixels"],
                      saveclusters=cfg["saveprimitive_clusters"], cfg=cfg)
        shutter, parity = hdr.epics_shutter, hdr.epics_parity
        H["h_events"].Fill(0.5)
        self._cut("All")

        # bad triggers (beam quality)
        if cfg["runtype"] == "beam" and cfg["checkbadtriggers"] and int(hdr.trigger) in self.badtriggers:
            self.log(f"Skipping bad trigger: {hdr.trigger}")
            return event
        self._cut("BeamQC")

        # DAQ errors
        if not cfg["isMC"] and not self.preprocessed:
            nerrs, errs = daq_errors(evt, cfg)
            event.set_event_errors(errs)
            if nerrs > 0:
                # (the old code had errs.ERRORS here, an AttributeError that lost the worker's whole range)
                wgt = 1. / float(len(dets))
                for det in dets:
                    for err in errs[det]:
                        b = DAQ_ERRORS.index(err) + 1
                        H["h_errors"].AddBinContent(b, wgt)
                        H["h_errors_" + det].AddBinContent(b)
                return event
        self._cut("0Err")

        # pixels
        n_layers, n_staves, n_chips, pixels = pixels_from_event(evt, self.geo, self.matrix, max_frac=1,
                                                                preprocessed=self.preprocessed, log=self.log)
        npixels = npixels_btrfly = 0
        npixperdet = 0
        H["h_nStaves"].Fill(n_staves)
        H["h_nDetectors"].Fill(n_chips)
        H["h_nTandemLayers"].Fill(n_layers)
        for det in dets:
            nbtrfly = 0
            for pix in pixels[det]:
                if cfg["cut_RoI_btrfly"] and sel.butterfly_xy(pix.x, pix.y, det):
                    nbtrfly += 1
            if shutter != 0:
                eo = "even" if parity == 0 else "odd"
                H[f"h_nPixels_btrfly_{eo}_{det}"].Fill(nbtrfly)
                H[f"h_nPixels_{eo}_{det}"].Fill(len(pixels[det]))
            npixels += len(pixels[det])
            npixperdet += len(pixels[det]) / len(dets)
            npixels_btrfly += nbtrfly
            H.fill_pixels(det, pixels[det], self.masked[det], sel)
        nl = len(cfg["tandemlyrs"])
        tag = ("even" if parity == 0 else "odd") if shutter != 0 else "shuttered"
        H[f"h_nPixels_all_{tag}"].Fill(npixels / nl)
        H[f"h_nPixels_all_btrfly_{tag}"].Fill(npixels_btrfly / nl)

        if cfg["skipclustering"]:
            return event
        if n_chips == 0:
            return event
        self._cut("Non-empty")
        if n_layers < cfg["layers"]:
            return event
        self._cut("N_{hits/lyr}>0")
        self._cut("N_{hits/lyr}^{ROI}>0")

        # the pixels kept in the event: without the masked (noisy) ones
        pixels_save = {}
        for det in dets:
            if cfg["skipmasking"]:
                pixels_save[det] = pixels[det].copy()
            else:
                pixels_save[det] = good_pixels(pixels[det], self.masked[det], self.matrix).copy()
        event.set_event_pixels(pixels_save)

        # clusters. NOTE: as in the old code, the clustering takes ALL the pixels, also the masked ones; the mask
        # only acts on the *_masked histograms and on the pixels stored in the event
        clusters = {}
        nclusters = nclusters_btrfly = 0
        nclsperdet = 0
        for det in dets:
            det_clusters = find_clusters(pixels[det], det, self.geo)
            clusters[det] = det_clusters
            H.fill_clusters(det, det_clusters, self.masked[det], sel)
            nbtrfly = 0
            for cl in det_clusters:
                if cfg["cut_RoI_btrfly"] and sel.butterfly_xy(cl.x, cl.y, det):
                    nbtrfly += 1
            if shutter != 0:
                eo = "even" if parity == 0 else "odd"
                H[f"h_nClusters_btrfly_{eo}_{det}"].Fill(nbtrfly)
                H[f"h_nClusters_{eo}_{det}"].Fill(len(det_clusters))
            nclusters_btrfly += nbtrfly
            nclusters += len(det_clusters)
            nclsperdet += len(det_clusters) / len(dets)
        event.set_event_clusters(clusters)
        H.fill_mctruth_from_clusters(clusters)
        H.fill_mctruth_occupancy(pixels_save, clusters)
        if self.geo.count_active_layers(clusters) < cfg["layers"]:
            return event
        self._cut("N_{cls/lyr}>0")
        H[f"h_nPixels_hitperlyr_{tag}"].Fill(npixels / nl)
        H[f"h_nClusters_hitperlyr_{tag}"].Fill(nclusters / nl)
        H[f"h_nPixels_hitperlyr_btrfly_{tag}"].Fill(npixels_btrfly / nl)
        H[f"h_nClusters_hitperlyr_btrfly_{tag}"].Fill(nclusters_btrfly / nl)

        if cfg["skiptracking"]:
            return event

        # seeding
        s = self.seeder.run(clusters, ievt)
        event.set_ntunnels(s.ntunnels)
        for npairs, ncells in enumerate(s.npairs_all):
            if ncells > 0:
                H["h_npairs_in_cell_all"].Fill(npairs, ncells)
        for npairs, ncells in enumerate(s.npairs_pivot):
            if ncells > 0:
                H["h_npairs_in_cell_pivot"].Fill(npairs, ncells)
        for base, n in (("h_nTunnels", s.ntunnels), ("h_nSeeds", s.nseeds)):
            self._fill_family(base, n)
        if s.nseeds < 1:
            return event
        self._cut("N_{seeds}>0")
        seeds = [TrackSeed(seed, s.tnlid[i], s.coord[i], clusters, s.npair[i]) for i, seed in enumerate(s.seeds)]
        event.set_event_seeds(seeds, s.hough_space)

        # fits
        vtx = [cfg["xVtx"], cfg["yVtx"], cfg["zVtx"]] if cfg["doVtx"] else []
        tracks = []
        n_success = n_goodchi2 = n_selected = n_btrfly = 0
        for seed in seeds:
            track = self.fitter.fit_seed(seed, clusters)
            tracks.append(track)
            if track.theta2 is not None:
                H["h_MLE_theta2"].Fill(track.theta2)
            H["h_npairs_in_cell_trk"].Fill(track.nintersections)
            chi2ndof = track.chisq / track.ndof if track.ndof > 0 else 99999
            pass_fit = track.success and cfg["cut_chi2dof_min"] <= chi2ndof <= cfg["cut_chi2dof_max"]
            pass_selection = pass_fit and sel.geoacc(track, skip_global=True)
            pass_btrfly = (pass_selection and sel.butterfly(track)) if cfg["cut_RoI_btrfly"] else pass_selection
            n_success += bool(track.success)
            n_goodchi2 += bool(pass_fit)
            n_selected += bool(pass_selection)
            n_btrfly += bool(pass_btrfly)
            for sfx in ("", "_all", "_full", "_zoom", "_0to1"):
                H["h_3Dchi2err" + sfx].Fill(chi2ndof)
            H["h_Chi2_phi"].Fill(track.phi)
            H["h_Chi2_theta"].Fill(track.theta)
            if abs(np.sin(track.theta)) > 1e-10:
                H["h_Chi2_theta_weighted"].Fill(track.theta, abs(1 / (2 * np.pi * np.sin(track.theta))))
            H.fill_residuals(seed.detectors, track.points, track.direction, track.centroid, chi2ndof, "h_Chi2fit_res_trk2cls")
            H.fill_residuals(seed.detectors, track.points, track.direction, track.centroid, chi2ndof, "h_Chi2fit_res_trk2cls_pass",
                             chi2threshold=cfg["cut_chi2dof_max"])
            nxs = [c.nx for c in track.trkcls.values()]
            nys = [c.ny for c in track.trkcls.values()]
            H.fill_response(seed.detectors, track.points, track.errors, track.direction, track.centroid, nxs, nys, chi2ndof,
                            chi2threshold=cfg["cut_chi2dof_max"])
            if pass_selection:
                H.fill_fit_occupancy(seed.detectors, track.params)
            if cfg["doVtx"]:
                # (the old code passed one argument too many here and crashed with doVtx)
                H.fill_vertex_residuals(vtx, track.direction, track.centroid)
        event.set_event_tracks(tracks)
        for base, n in (("h_nTracks", len(tracks)), ("h_nTracks_success", n_success), ("h_nTracks_goodchi2", n_goodchi2),
                        ("h_nTracks_selected", n_selected), ("h_nTracks_butterfly", n_btrfly)):
            self._fill_family(base, n)
        if shutter != 0 and n_btrfly > 0:
            H["h_nTracks_even" if parity == 0 else "h_nTracks_odd"].Fill(n_btrfly)
        else:
            H["h_nTracks_shuttered"].Fill(n_btrfly)
        if self.verbose:
            sout = (f"Run={runnumber} Eventid={ievt}: Pix/det={int(npixperdet)}, Cls/det={int(nclsperdet)} -->  "
                    f"Tunnels={s.ntunnels}, Seeds={s.nseeds}, AllTracks={len(tracks)}, Success={n_success}, "
                    f"GoodChi2={n_goodchi2}, Selected={n_selected}")
            self.log(sout + (f", Butterfly={n_btrfly}" if cfg["cut_RoI_btrfly"] else ""))
        if n_success < 1:
            return event
        self._cut("Fitted")
        if n_goodchi2 < 1:
            return event
        self._cut("#chi^{2}/N_{DoF}#leqX")
        if n_selected < 1:
            return event
        self._cut("Geo")
        if n_btrfly < 1:
            return event
        self._cut("Btrfly")
        if cfg["plot_online_evtdisp"] and self.display_page is not None:
            self._draw(event.meta, hdr, clusters, tracks, runnumber)
        return event

    def _draw(self, meta, hdr, clusters, tracks, runnumber):
        """The display of an event that kept a track: all fitted tracks are passed, only those below the chi2/dof
        cut are drawn."""
        cfg = self.cfg
        if self._display is None:
            from ..display.event import EventDisplay  # plotly only when drawing
            self._display = EventDisplay(cfg, self.geo)
        # the window and the beampipe: beam runs of a beam-line facility only (the user, 25 Dec 2026: not for cosmics)
        showwin = cfg["beam_line"] and cfg["runtype"] != "cosmics" and self.geo.has_window
        showpip = cfg["beam_line"] and cfg["runtype"] != "cosmics" and self.geo.has_pipe
        if hdr.epics_shutter != 0:
            shot_type = "EVEN PULSEID" if hdr.epics_parity == 0 else "ODD PULSEID"
        else:
            shot_type = "SHUTTERED"
        if not cfg["beam_line"]:   # no EPICS pulse id (ELI-NP, WLAB): the raw file's name
            shot_type = Path(cfg["inputfile"]).name.replace(".root", "").replace("tree_", "")
            tracks = resolve_shared_clusters(tracks, cfg)
        fname = str(self.display_page(hdr.trigger))
        args = (runnumber, meta.start, meta.dur, hdr.trigger, fname, clusters, tracks)
        kw = dict(chi2threshold=cfg["cut_chi2dof_max"], showtrkcls=True, showallcls=cfg["plot_evtdisp_allcls"],
                  showwindow=showwin, showpipe=showpip, ismultiproc=True, shot_type=shot_type)
        self._display.plot_event_3d(*args, **kw, jsmode=cfg["plot_online_evtdisp_directoryORinline"])

    def _fill_family(self, base, n):
        H = self.histos
        H[base].Fill(n)
        H[base + "_log"].Fill(n if n > 0 else 0.11)
        H[base + "_full"].Fill(n)
        H[base + "_mid"].Fill(n)
        H[base + "_zoom"].Fill(n)


def check_supported(cfg):
    if cfg["fit_method"] not in ("SVD", "CHI2", "MLE"):
        raise WTrackerError(f"fit_method {cfg['fit_method']!r} is not supported")
