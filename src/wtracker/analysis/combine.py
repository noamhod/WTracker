# WTracker - written by Noam Tal Hod (noam.hod@weizmann.ac.il)
"""Combine the selected tracks of several runs and plot them together, ``wtracker combine`` (the drawing part of the
old scripts/alignment_fitter_multirun.py, without the fit).

Reads the selected tracks of the analysis step (<run folder>/<stem>_alltrks.pkl) of each run, keeps those that pass
the cuts below and writes, into <output_root>/<job>/combine/[iter<N>/]<name>/:
    <stem>.root / .pdf      leave-one-out residuals and pulls, cluster sizes, occupancies, chi2/dof, track types
    <stem>_tracks.pkl       the tracks that passed ({"run", "itrk", "track"} records)
    <stem>_summary.json     the runs, the cut values and how many tracks each cut removed
The alignment fits use the same cuts, and `wtracker align chips` draws the same pages of its input tracks.

The cuts (CUTS, since 24 Dec 2026 there is no [COMBINE] section), applied again to the tracks the analysis kept, with
the values of this step's configuration (so a --set CUTS.key=value narrows them here without a new analysis):
    the stored chi2/dof inside CUTS.cut_chi2dof
    no cluster larger than CUTS.cut_maxcls pixels
    the geometric acceptance of the analysis (Selections.geoacc: apertures, strip and spot at the dipole exit,
        cut_dk_algn / cut_antidk_algn, ...)
    CUTS.combine_stave_tracks / combine_stave_id (ELI: the tracks on one stave, or across both; combine only)
    CUTS.combine_butterfly (per run, in the catalog's run overrides; E320; combine only)
A cut cannot be widened here (the tracks are not in the file): loosened_cuts() against the analysis record refuses it.
In the configuration map the window and the stave split keep their old names: chi2dofalgnrange, alignment_stave_tracks,
alignment_stave.
"""
from __future__ import annotations

import collections
import json
import math
import pickle
import time
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from .. import geometry as G
from ..errors import WTrackerError
from ..fitting.track_fit import TrackFitter
from ..geometry import Geometry
from ..io import eventstore
from ..io.paths import RunPaths, cuts_vs_analysis, find_raw_file, iter_dir, stale_alignment
from ..io.rootenv import import_root
from ..plotting import set_style
from ..reco.selections import Selections
from . import hough_plots
from .helpers import fill_track_type, zELIwall

ROOT = import_root()

# the cuts in the order they are applied (the names of the cut flow)
CUT_NAMES = ("fit failed", "chi2/dof", "max cluster", "acceptance", "staves", "butterfly")
# the CUTS keys this step applies (written into the summary, with those changed for the step by --set)
APPLIED_CUTS = ("cut_chi2dof", "cut_maxcls", "combine_stave_tracks", "combine_stave_id", "cut_allow_negative_yz_slope",
                "cut_windowaprtr", "cut_flangeaprtr", "cut_dipoleaprtr", "cut_theta2", "cut_theta2_max", "cut_strip",
                "cut_strip_xcenter", "cut_strip_ycenter", "cut_strip_xwidth", "cut_strip_ywidth", "cut_spot",
                "cut_spot_xcenter", "cut_spot_ycenter", "cut_spot_radius_x", "cut_spot_radius_y", "cut_RoI_spot",
                "cut_dk_algn", "cut_antidk_algn")


def step_cuts(cfg) -> list[str]:
    """The CUTS keys given to this step alone (--set; the job's own values are those of the analysis)."""
    return [k for k in APPLIED_CUTS if cfg.sources.get(f"CUTS.{k}") == "--set"]


def step_cuts_text(cfg) -> str:
    """The log's note on the cuts given to this step alone (by key name: some go into the map under old names)."""
    keys = step_cuts(cfg)
    return f"  (changed for this step: {', '.join(f'{k} = {cfg.values.get(k)}' for k in keys)})" if keys else ""


# ------------------------------------------------------------------------------------------------ the cuts
def butterfly_cut(track, cfg):
    """CUTS.combine_butterfly: every cluster inside the tilted hyperbola around the per-chip centre (pixels)."""
    p, centre = cfg["combine_butterfly"], cfg["combine_butterfly_center"]
    if p is None:
        return True
    b, c, t = p["b"], p["c"], p["t_deg"] * (np.pi / 180.)
    if b < 0 or c < 0:
        return True
    for det, cluster in track.trkcls.items():
        dx = cluster.x - centre[det][0]
        dy = cluster.y - centre[det][1]
        x_prime = dx * math.cos(t) + dy * math.sin(t)
        y_prime = -dx * math.sin(t) + dy * math.cos(t)
        if abs(y_prime) > b * math.sqrt(1 + (x_prime / c) ** 2):
            return False
    return True


def failed_cut(track, cfg, sel, cerr, stave_split=True):
    """The name of the first of the run-independent cuts that the track fails, None if it passes them all.
    stave_split = False: without CUTS.combine_stave_tracks (the stave alignment's single-stave reference)."""
    cerr.check_track(track)  # the stored chi2/dof cut on here must come from the hit errors of this config
    if not track.success:
        return "fit failed"
    if track.chi2ndof < cfg["chi2dofalgn_min"] or track.chi2ndof > cfg["chi2dofalgn_max"]:
        return "chi2/dof"
    if track.maxcls > cfg["cut_maxcls"]:
        return "max cluster"
    if not sel.geoacc(track):  # includes cut_dk_algn / cut_antidk_algn
        return "acceptance"
    if stave_split and not sel.stave_tracks(track):
        return "staves"
    return None


def pass_alignment_selections(track, cfg, sel, cerr, stave_split=True):
    """The run-independent cuts of combine (the name of the old alignment script)."""
    return failed_cut(track, cfg, sel, cerr, stave_split) is None


def failed_run_cut(track, rcfg, geo):
    """The per-run cut (rcfg: the configuration of the track's run) that the track fails, or None."""
    if not butterfly_cut(track, rcfg):
        return "butterfly"
    return None


def stave_suffix(cfg):
    """_singlestave0, _crossstave, ... from the stave cuts; empty without them."""
    sfx = ""
    if cfg["alignment_stave_tracks"] != "all":
        sfx += f'_{cfg["alignment_stave_tracks"]}stave'
    if cfg["alignment_stave"] != -1:
        sfx += f'{cfg["alignment_stave"]}'
    return sfx


# ------------------------------------------------------------------------------------------------ histograms
def fill_track_histos(histos, cfg, geo, cerr, track, det, loo):
    """The leave-one-out residuals and pulls of one hit: the track predicted from the OTHER planes minus the
    cluster; the pull divides by sqrt(sigma_hit^2 + variance of the prediction)."""
    xTnoG, yTnoG, zTnoG = geo.track_at_det_noG(det, track.params)
    dx, dy, lvx, lvy = loo[det]
    r0, rN, rW, rF, rD = geo.track_at_extremes(track.params)
    cls = track.trkcls[det]
    errx, erry = cerr.x(cls), cerr.y(cls)
    px, py = dx / np.sqrt(errx ** 2 + lvx), dy / np.sqrt(erry ** 2 + lvy)

    histos[f"h_cls_size_{det}"].Fill(cls.nx + cls.ny)
    histos[f"h_cls_size_x_{det}"].Fill(cls.ny)  # swapped on purpose: the tracking-frame x is the chip y
    histos[f"h_cls_size_y_{det}"].Fill(cls.nx)
    histos[f"h_residual_xy_{det}"].Fill(dx, dy)
    histos[f"h_residual_xy_mid_{det}"].Fill(dx, dy)
    histos[f"h_residual_x_{det}"].Fill(dx)
    histos[f"h_residual_y_{det}"].Fill(dy)
    histos[f"h_residual_x_mid_{det}"].Fill(dx)
    histos[f"h_residual_y_mid_{det}"].Fill(dy)
    histos[f"h_response_x_{det}"].Fill(px)
    histos[f"h_response_y_{det}"].Fill(py)
    # split by the cluster extent that sets each error (swapped on purpose, as above); sizes 1, 2, 3 and >=4
    nfor_x, nfor_y = cls.ny, cls.nx
    sfxx = f"_n{nfor_x}" if nfor_x < 4 else "_n4up"
    sfxy = f"_n{nfor_y}" if nfor_y < 4 else "_n4up"
    if nfor_x >= 1:
        histos[f"h_residual_x_{det}{sfxx}"].Fill(dx)
        if errx > 0:
            histos[f"h_response_x_{det}{sfxx}"].Fill(dx / np.sqrt(errx ** 2 + lvx))
    if nfor_y >= 1:
        histos[f"h_residual_y_{det}{sfxy}"].Fill(dy)
        if erry > 0:
            histos[f"h_response_y_{det}{sfxy}"].Fill(dy / np.sqrt(erry ** 2 + lvy))
    histos[f"h_y_vs_x_{det}"].Fill(xTnoG, yTnoG)
    for zoom in ("", "_zoom"):
        histos[f"h_dx_vs_x{zoom}_{det}"].Fill(xTnoG, dx)
        histos[f"h_dx_vs_y{zoom}_{det}"].Fill(yTnoG, dx)
        histos[f"h_dy_vs_x{zoom}_{det}"].Fill(xTnoG, dy)
        histos[f"h_dy_vs_y{zoom}_{det}"].Fill(yTnoG, dy)
    mx, my = track.params[1], track.params[3]  # the slopes, in the frame of the residuals
    for sl, m in (("mx", mx), ("my", my)):
        histos[f"h_dx_vs_{sl}_{det}"].Fill(m, dx)
        histos[f"h_dy_vs_{sl}_{det}"].Fill(m, dy)
        histos[f"h_dx_vs_{sl}_zoom_{det}"].Fill(m, dx)
        histos[f"h_dy_vs_{sl}_zoom_{det}"].Fill(m, dy)
    histos[f"h_residual_zeroshrcls_xy_{det}"].Fill(dx, dy)
    histos[f"h_residual_zeroshrcls_xy_mid_{det}"].Fill(dx, dy)
    if rD is not None:   # no dipole: nothing
        histos["hDipole"].Fill(rD[0], rD[1])
        histos["hFlange"].Fill(rF[0], rF[1])
    if rW is not None:   # no window: nothing
        histos["hWindow"].Fill(rW[0], rW[1])
    for w in ("sml", "mid", "ful"):
        histos[f"h_residual_x_{w}_inc"].Fill(dx)
        histos[f"h_residual_y_{w}_inc"].Fill(dy)
    for w in ("sml", "ful"):
        histos[f"h_response_x_{w}_inc"].Fill(px)
        histos[f"h_response_y_{w}_inc"].Fill(py)
    for w in ("sml", "mid", "ful"):
        histos[f"h_residual_x_{w}_{det}"].Fill(dx)
        histos[f"h_residual_y_{w}_{det}"].Fill(dy)
    for w in ("sml", "ful"):
        histos[f"h_response_x_{w}_{det}"].Fill(px)
        histos[f"h_response_y_{w}_{det}"].Fill(py)


# ------------------------------------------------------------------------------------------------ the step
@dataclass
class CombineResult:
    outdir: Path
    pdf: Path
    n_read: int  # tracks in the run files
    n_passed: int  # passing the cuts
    n_tracks: int  # taken (all those that passed, or the random sample of --tracks-per-run)
    n_selected: int  # refitted with success and drawn
    cutflow: dict = field(default_factory=dict)
    goodtracks: list = field(default_factory=list, repr=False)
    chisqtot0: float = 0.
    nll0: float = 0.
    seconds: float = 0.


class Combination:
    """cfgs: {run: Config} (the first one's configuration sets the cuts, the hit errors and the plots; the per-run
    cuts come from each run's own configuration).
    outdir / stem: where the files go (default <output_root>/<job>/combine/[iter<N>/]<name>/<name>[_stave...]_<sample>,
    iter<N> for a job at alignment iteration N >= 1);
    geo / fitter / chipfit: shared with the alignment fit that uses this step for its input."""

    def __init__(self, cfgs, output_root, name, tracks_per_run=-1, outdir=None, stem=None, geo=None, fitter=None,
                 chipfit=None, log=print, strict=False):
        if not cfgs:
            raise WTrackerError("needs at least one run")
        self.cfgs = cfgs
        self.cfg = cfg = next(iter(cfgs.values()))
        self.output_root = Path(output_root)
        self.name = name
        self.tracks_per_run = tracks_per_run
        self.log = log
        self.strict = strict    # outputs made with another alignment (stale_alignment): an error, else a warning
        self.wall_page = cfg["wall_page"]
        self.beam_line = cfg["beam_line"]   # alignment/chips_pages.draw_pages: the beam-line (dipole) page
        self.geo = geo or Geometry(cfg)
        self.fitter = fitter or TrackFitter(cfg, self.geo)
        self.cerr = self.fitter.errors
        self.sel = Selections(cfg, self.geo)
        if chipfit is None:  # the tracks are refitted with the job's constants (no increments): no chip is special
            from ..alignment.chips_fit import ChipFit
            chipfit = ChipFit(cfg, self.geo, self.fitter, (), (), log)
        self.chipfit = chipfit
        job = cfg.job.name if cfg.job else "nojob"
        sample = f"{tracks_per_run}rndtrksprun" if tracks_per_run > 0 else "alltrks"
        self.outdir = Path(outdir) if outdir else iter_dir(self.output_root / job / "combine", cfg.job) / name
        self.stem = stem or f"{name}{stave_suffix(cfg)}_{sample}"
        self.root_path = self.outdir / f"{self.stem}.root"
        self.pdf_path = self.outdir / f"{self.stem}.pdf"
        self.tracks_path = self.outdir / f"{self.stem}_tracks.pkl"
        self.summary_path = self.outdir / f"{self.stem}_summary.json"

    # -------------------------------------------------------------------------------- the tracks
    def track_files(self):
        out, loosened = [], []
        for run, cfg in self.cfgs.items():
            raw = find_raw_file(cfg["inputfile"], cfg["is_file_per_shot"])
            paths = RunPaths(self.output_root, cfg.job.name, run, raw, cfg["run_digits"], cfg["hfilesufx"])
            f = paths.dir / f"{paths.stem}_alltrks.pkl"
            if not f.exists():
                raise WTrackerError(f"no {f.name} in {paths.dir}: run `wtracker analyze` on run {run} first")
            stale = stale_alignment(cfg, paths)
            if stale:
                why = f"run {run}: {'; '.join(stale)} - rerun `wtracker reco` and `wtracker analyze` on it"
                if self.strict:
                    raise WTrackerError(why + " first (a fit on these tracks would add its result to the wrong constants)")
                self.log(f"WARNING: {why}: these pages are not those of the job's alignment")
            loose, record = cuts_vs_analysis(cfg, paths)
            if loose and record == "analysis":
                loosened.append(f"run {run}: {'; '.join(loose)}")
            elif loose:
                self.log(f"WARNING: run {run}: its analysis left no record of its cuts; against those of its "
                         f"reconstruction: {'; '.join(loose)}")
            out.append((run, cfg, f))
        if loosened:
            raise WTrackerError("the cuts here can only narrow those of the analysis, whose tracks they read (the others "
                                "are not in the track file): " + " | ".join(loosened) + ". Narrow them again, or rerun "
                                "`wtracker analyze` with the wider cuts")
        return out

    def collect(self):
        """The tracks of all runs that pass the cuts; with tracks_per_run > 0 that many drawn at random (with
        replacement, TRandom seed 1234) per run."""
        rnd = ROOT.TRandom()
        rnd.SetSeed(1234)
        tracks, n_read, n_all = [], 0, 0
        flow = collections.OrderedDict((c, 0) for c in CUT_NAMES)
        self.perrun = {}
        self.kept_per_event = collections.Counter()   # (run, trigger): the tracks that pass, for the multiplicity page
        self.allplots = []
        self.hough_spaces = []   # per track taken, its event's Hough axes (the tunnel widths); not in the tracks pickle
        self.runs_without_hough = []
        for run, rcfg, path in self.track_files():
            self.allplots.append(path.with_name(path.name.replace("_alltrks.pkl", "_allplots.root")))
            selected, nrun = [], 0
            with open(path, "rb") as handle:
                for entry in eventstore.read_stream(handle):
                    track = entry["track"]
                    nrun += 1
                    fill_track_type(self.cfg, self.histos["hTrkTypes_all"], track)
                    failed = failed_cut(track, self.cfg, self.sel, self.cerr) or failed_run_cut(track, rcfg, self.geo)
                    if failed is not None:
                        flow[failed] += 1
                        continue
                    selected.append(entry)
                    self.kept_per_event[(run, entry["eudaq_trigger"])] += 1
                    n_all += 1
            n_read += nrun
            n = len(selected)
            self.perrun[run] = {"read": nrun, "passed": n}
            if n == 0:
                self.log(f"WARNING: no tracks pass the cuts in {path}, skipping it")
                continue
            if self.tracks_per_run > 0:
                pick = [min(int(rnd.Uniform(0, n)), n - 1) for i in range(self.tracks_per_run)]
            else:
                pick = range(n)
            tracks += [{"run": selected[i]["eudaq_run_num"], "itrk": i, "track": selected[i]["track"]} for i in pick]
            self.hough_spaces += [selected[i].get("hough_space") for i in pick]
            if "hough_space" not in selected[0]:
                self.runs_without_hough.append(run)
        self.outdir.mkdir(parents=True, exist_ok=True)
        with open(self.tracks_path, "wb") as f:
            pickle.dump(tracks, f, protocol=pickle.HIGHEST_PROTOCOL)
        self.log(f"Done collecting {len(tracks)} tracks out of total {n_all} tracks in the sample, with "
                 f"{self.tracks_per_run} tracks per run from {len(self.cfgs)} runs")
        return tracks, n_read, n_all, flow

    # -------------------------------------------------------------------------------- run
    def run(self) -> CombineResult:
        t0 = time.time()
        cfg, log = self.cfg, self.log
        set_style()
        from ..alignment.chips_booking import book_histos
        from ..alignment.chips_pages import draw_pages
        self.histos, self.shapes, self.windows = book_histos(cfg, cfg["alignment_stave_tracks"] == "cross")
        histos = self.histos
        rnd_tracks, n_read, n_all, flow = self.collect()
        ndet = len(self.chipfit.aligned)
        zeros = [np.zeros(ndet)] * 4
        refit0 = self.chipfit.refit_tracks([self.chipfit.fit_data(t["track"]) for t in rnd_tracks], *zeros) if rnd_tracks else []
        goodtracks, chisqtot0, nll0 = [], 0., 0.
        for rt, hspace, (chisq, ndof, nll, success) in zip(rnd_tracks, self.hough_spaces, refit0):
            track = rt["track"]
            for h in ("hChi2DoF", "hChi2DoF_full", "hChi2DoF_mid", "hChi2DoF_small", "hChi2DoF_zoom", "hChi2DoF_tiny"):
                histos[h].Fill(track.chi2ndof)
            histos["h_nIntersectionsPerTrack"].Fill(getattr(track, "nintersections", -1))   # as the analysis
            if not success:
                continue
            fill_track_type(cfg, histos["hTrkTypes_sel"], track)
            loo = self.fitter.loo_track(track)
            for det in track.detectors:
                fill_track_histos(histos, cfg, self.geo, self.cerr, track, det, loo)
                hough_plots.fill_waves(histos, track, det)
            hough_plots.fill_intersections(histos, track)
            if hspace is not None:
                hough_plots.fill_tunnel_widths(histos, cfg, track, hspace)
            if self.wall_page:
                rWall = self.geo.global_alignment_to_point(list(G.line(zELIwall, track.params)))
                histos["hD_ELI_wall"].Fill(rWall[0], rWall[1])
            nll0 += nll if (nll is not None and cfg["fit_method"] == "MLE") else 0
            chisqtot0 += chisq
            goodtracks.append(track)
        ngood = len(goodtracks)
        if self.runs_without_hough:
            log(f"the tunnel-width page is empty for runs {', '.join(map(str, self.runs_without_hough))}: their track "
                f"records come from an analysis before 29 Dec 2026, without the Hough axes (rerun `wtracker analyze`)")
        removed = ", ".join(f"{c} {v}" for c, v in flow.items() if v) or "none"
        log(f"the cuts: {n_read} tracks of the analysis, removed by: {removed}  ->  {n_all} pass" + step_cuts_text(cfg))
        if ngood == 0:
            raise WTrackerError(f'no tracks passed the cuts (cut_chi2dof={cfg["cut_chi2dof"]}, cut_maxcls={cfg["cut_maxcls"]}, '
                                f'combine_stave_tracks={cfg["alignment_stave_tracks"]}, combine_stave_id={cfg["alignment_stave"]})')
        nll0 /= ngood
        log(f"Done collecting {ngood} tracks (out of total {n_all} tracks in the sample) with chisqtot0={chisqtot0} and nll0={nll0}")
        self.mult = self.multiplicities()
        draw_pages(self)
        fOut = ROOT.TFile(str(self.root_path), "RECREATE")
        fOut.cd()
        for h in histos.values():
            h.Write()
        for entries in (self.mult or {}).values():   # the histograms of the multiplicity page (h_mult_*)
            for _, h in entries:
                h.Write()
        fOut.Write()
        fOut.Close()
        self.write_summary(n_read, n_all, len(rnd_tracks), ngood, flow)
        log(f"output: {self.pdf_path}\n        {self.root_path}\n        {self.tracks_path}")
        return CombineResult(self.outdir, self.pdf_path, n_read, n_all, len(rnd_tracks), ngood, dict(flow), goodtracks,
                             chisqtot0, nll0, time.time() - t0)

    # -------------------------------------------------------------------------------- the multiplicity page
    def multiplicities(self):
        """The pads of the multiplicity page (analysis/multiplicity.py): the analysis histograms of the runs summed,
        except the tracks, which are those that pass the cuts here, per event (the events the analysis counted with
        none of them go to 0). None if a run has no <stem>_allplots.root."""
        from . import multiplicity as M
        summed = M.summed_histograms(self.allplots, self.log)
        if summed is None:
            return None
        pads = M.page_histograms(self.cfg, summed.get)
        template = M.pick(summed.get, M.PER_EVENT["Tracks"], [None])[None]
        full = summed.get("h_nTracks_full")
        if template is not None and full is not None:
            pads["tracks"] = [(None, M.tracks_of_step(template, int(full.GetEntries()), list(self.kept_per_event.values())))]
        return pads

    def multiplicity_page(self, pdfname):
        """Drawn by alignment/chips_pages.draw_pages, after the page of the layer-pair intersections."""
        if not getattr(self, "mult", None):
            return
        from ..config.runspec import compact
        from . import multiplicity as M
        tracks = ["the tracks that pass the cuts of this step"]
        if self.tracks_per_run > 0:
            tracks.append(f"(all, not only the {self.tracks_per_run} drawn per run)")
        M.draw_page(pdfname, self.cfg, self.mult, f"runs {compact(self.cfgs)}: multiplicities per event (summed)",
                    M.notes(self.cfg, tracks), M.beam_states(self.cfg))

    def write_summary(self, n_read, n_all, n_taken, ngood, flow):
        cfg = self.cfg
        per_run_cuts = {run: {k: rcfg[k] for k in ("combine_butterfly", "combine_butterfly_center") if rcfg[k] is not None}
                        for run, rcfg in self.cfgs.items()}
        cuts = {k: cfg.values.get(k) for k in APPLIED_CUTS if cfg.values.get(k) is not None}
        with open(self.summary_path, "w") as f:
            json.dump({"job": cfg.job.name if cfg.job else None, "runs": list(self.cfgs), "tracks_per_run": self.tracks_per_run,
                       "cuts": {**cuts, "changed_for_this_step": step_cuts(cfg),
                                "per_run": {str(r): c for r, c in per_run_cuts.items() if c}},
                       "tracks": {"read": n_read, "removed_by": {c: v for c, v in flow.items()}, "passed": n_all,
                                  "taken": n_taken, "drawn": ngood},
                       "per_run": {str(r): v for r, v in self.perrun.items()}}, f, indent=1)


def combine(cfgs, output_root, name, tracks_per_run=-1, log=print) -> CombineResult:
    return Combination(cfgs, output_root, name, tracks_per_run, log=log).run()
