# WTracker - written by Noam Tal Hod (noam.hod@weizmann.ac.il)
"""The analysis step of one run (``wtracker analyze``; port of scripts/pickle_analyzer.py).

Reads the event store and the histograms of the reconstruction, selects the tracks and writes, into the run folder:
    <stem>_allplots.pdf / .root               all the analysis distributions
    <stem>_alltrks.pkl                        one record per selected track (a stream of dicts)
    config_used/<stem>_analysis.json          the configuration of this analysis (the cuts of the track file)
    <stem>_multiplicities_vs_triggers.pdf/.png
    event_displays/<stem>_offline_<trg>.html        (plot_offline_evtdisp; index.html lists them)
    <stem>_toys.root                          (--toys)
    tree_with_HT_selected_tracks_only_Run<N>.root   (--eudaq; the pixels of the selected tracks in the raw format)
"""
from __future__ import annotations

import math
import time
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from ..errors import WTrackerError
from ..fitting.track_fit import ClusterErrors, TrackFitter
from ..geometry import Geometry
from ..io import eventstore
from ..io.paths import RunPaths, find_raw_file, write_analysis_record
from ..io.rootenv import import_root
from ..io.runs import facility_of, run_from_file
from ..reco.selections import Selections
from .booking import book_histos, book_shapes
from .counters import TriggerCounters
from .events import EventLoop
from . import kalman
from .pages import draw_pages

ROOT = import_root()

OCCUPANCY_FROM_RECO = ("h_pix_occ_2D", "h_pix_occ_2D_labframe", "h_pix_occ_2D_labframe_btrfly",
                       "h_cls_occ_2D", "h_cls_occ_2D_labframe", "h_cls_occ_2D_labframe_btrfly")


@dataclass
class AnalysisResult:
    paths: RunPaths
    n_events: int
    counts: dict
    seconds: float


class EventAnalysis(EventLoop):
    def __init__(self, cfg, paths: RunPaths, waves=False, eudaq=False, toys=False, log=print, output_root=None):
        self.cfg, self.paths, self.log = cfg, paths, log
        self.geo = Geometry(cfg)
        self.cerr = ClusterErrors(cfg)
        self.sel = Selections(cfg, self.geo)
        self.fitter = TrackFitter(cfg, self.geo)
        self.iswavehst, self.weudaqout, self.dotoyhsit = waves, eudaq, toys
        self.isE320, self.isELI = cfg["isE320"], cfg["isELI"]
        self.B = cfg["fDipoleTesla"] if "fDipoleTesla" in cfg else 0.          # no dipole ([DIPOLE] left out): 0, as the old
        self.LB = cfg["zDipoleLenghMeters"] if "zDipoleLenghMeters" in cfg else 0.   # ELI configs had it
        self.hasdipole = cfg["runtype"] != "cosmics" and self.LB > 0  # ELI beam data is runtype=beam with LB=0
        self.runnum = run_from_file(cfg["inputfile"], cfg["is_file_per_shot"])
        self.ispreproc = "preprocessed" in cfg["inputfile"]
        self.rnd = ROOT.TRandom()
        self.rnd.SetSeed()  # the toys are not reproducible (as before)
        self.Ndet = len(cfg["detectors"])
        self.badtriggers = self._bad_triggers()
        self.bdt = None   # CUTS.cut_bdt: the dark-current BDT, after the shared-cluster removal, before the butterfly
        if cfg["cut_bdt"]:
            from ..bdt.cut import BDTCut
            self.bdt = BDTCut(cfg, output_root, log=log)
        self.nbdttrk = 0
        self.counters = TriggerCounters()
        self.histos = book_histos(cfg, self.geo)
        if cfg["fit_kalman"]:
            self.histos.update(kalman.book(cfg))
        self.dipole, self.flange, self.window = book_shapes(cfg)
        log("Done booking histos")
        self.trkpertrg = {"Good": [], "Acceptance": [], "Selected": [], "Butterfly": []}
        self.nweudaqtrks = 0
        self.eudaq_event = self.tEUDAQout = None
        if eudaq:
            self._book_eudaq()
        self.histos0 = self._reco_histograms()
        self.nevents = self.nalltrk = self.nacctrk = self.ngodtrk = self.nseltrk = self.nbtrtrk = 0
        self.nbadtrigs_actual = self.ntrigs_actual = 0
        zero = lambda: {"trgs": {"all": 0, "good": 0}, "pix": {"all": 0, "good": 0}, "cls": {"all": 0, "good": 0},
                        "trks": 0, "btrfly": 0}
        self.tracks_triggers_dict = {"all": zero(), "even": zero(), "odd": zero()}
        self.arr_theta_xz, self.arr_theta_yz, self.arr_theta_yz_pass = [], [], []
        self.stop = False
        self.warned_allcls = False
        self._display = None

    # -------------------------------------------------------------------------------------------- inputs
    def _bad_triggers(self):
        cfg = self.cfg
        if not (cfg["runtype"] == "beam" and cfg["checkbadtriggers"]):
            self.log("Not removing any triggers!")
            return []
        f = self.paths.find_input(self.paths.bad_triggers, f"beam_quality/{self.paths.stem}_BadTriggers.pkl")
        if f is None:
            raise WTrackerError(f"checkbadtriggers is on but there is no bad-trigger list ({self.paths.bad_triggers})")
        bad = eventstore.load(f)
        self.log(f"Found {len(bad)} bad triggers")
        return bad

    def _reco_histograms(self):
        """The occupancy maps of the reconstruction (all pixels and clusters; the event store holds only those on
        tracks), and its MC truth maps."""
        cfg, path = self.cfg, self.paths.histograms
        if not path.exists():
            raise WTrackerError(f"no reconstruction histograms {path}: run `wtracker reco` first")
        f = ROOT.TFile(str(path), "READ")
        h0 = {}
        for det in cfg["detectors"]:
            for base in OCCUPANCY_FROM_RECO:
                o = f.Get(f"{det}/{base}_{det}")
                if not o:
                    raise WTrackerError(f"{path} has no {det}/{base}_{det}")
                h0[f"{base}_{det}"] = o.Clone(f"{base}_{det}_clone")
            if cfg["isMC"] and cfg["isFakeMC"]:
                for what in ("pix", "cls"):
                    for src in ("sig", "bkg"):
                        nm = f"h_mctruth_{what}_{src}_{det}"
                        o = f.Get(f"{det}/{nm}")
                        if o:
                            h0[nm] = o.Clone(nm + "_clone")
        for h in h0.values():
            h.SetDirectory(0)
        f.Close()
        return h0

    def _book_eudaq(self):
        for decl in ("struct pixel  { Int_t ix; Int_t iy; };",
                     "struct chip   { Int_t chip_id; std::vector<pixel> hits; };",
                     "struct stave  { Int_t stave_id; std::vector<chip> ch_ev_buffer; };",
                     "struct event  { Int_t trg_n; Double_t ts_begin; Double_t ts_end; std::vector<stave> st_ev_buffer; };",
                     "struct run_meta_data  { Int_t run_number; Double_t run_start; Double_t run_end; };"):
            name = decl.split()[1]
            if not hasattr(ROOT, name):
                ROOT.gROOT.ProcessLine(decl)
        self.eudaq_path = self.paths.dir / f"tree_with_HT_selected_tracks_only_Run{self.runnum}.root"
        self.fEUDAQout = ROOT.TFile.Open(str(self.eudaq_path), "RECREATE")
        self.tEUDAQout = ROOT.TTree("MyTree", "")
        self.eudaq_event = ROOT.event()
        self.tEUDAQout.Branch("event", self.eudaq_event)
        self.tEUDAQoutMeta = ROOT.TTree("MyTreeMeta", "")
        self.run_meta_data = ROOT.run_meta_data()
        self.tEUDAQoutMeta.Branch("run_meta_data", self.run_meta_data)
        self.run_meta_data.run_number = self.runnum  # dummy
        self.run_meta_data.run_start = -1.
        self.run_meta_data.run_end = -1.
        self.tEUDAQoutMeta.Fill()
        self.log("Done booking tEUDAQ")

    @property
    def display(self):
        if self._display is None:
            from ..display.event import EventDisplay
            self._display = EventDisplay(self.cfg, self.geo)
        return self._display

    # -------------------------------------------------------------------------------------------- canvases
    def det_canvas(self, name, nx, ny, w, h):
        """Per-chip canvases: E320 keeps the nx x ny grid in config order; ELI is always 5x2 with the pad fixed by
        the chip number (ALPIDE_n -> pad n+1), so a run with disabled chips leaves their pads empty (and labelled)."""
        if self.isELI:
            nx, ny, w, h = 5, 2, 2500, 1000
        cnv = ROOT.TCanvas(name, "", w, h)
        cnv.Divide(nx, ny)
        if self.isELI:
            for ichip in range(10):
                if f"ALPIDE_{ichip}" in self.cfg["detectors"]:
                    continue
                cnv.cd(ichip + 1)
                t = ROOT.TLatex()
                t.SetNDC()
                t.SetTextAlign(22)
                t.SetTextSize(0.07)
                t.SetTextColor(ROOT.kGray + 1)
                t.DrawLatex(0.5, 0.5, f"ALPIDE_{ichip} not in config")
        return cnv

    def det_pad(self, idet, det):
        return int(det.split("_")[-1]) + 1 if self.isELI else idet + 1

    # -------------------------------------------------------------------------------------------- outputs
    @property
    def pdf_path(self) -> Path:
        return self.paths.dir / f"{self.paths.stem}_allplots.pdf"

    @property
    def root_path(self) -> Path:
        return self.paths.dir / f"{self.paths.stem}_allplots.root"

    @property
    def tracks_path(self) -> Path:
        return self.paths.dir / f"{self.paths.stem}_alltrks.pkl"

    def run(self, files):
        cfg, log = self.cfg, self.log
        with open(self.tracks_path, "wb") as self.fpkltrks:
            for fpkl in files:
                if self.stop:
                    break
                with open(fpkl, "rb") as handle:
                    for ievt, pkl_event in enumerate(eventstore.read_stream(handle)):
                        self.process(pkl_event, ievt)
                        if self.stop:
                            break
        log(f"All tracks: {self.nalltrk}, Good tracks:{self.ngodtrk}, Accepted tracks:{self.nacctrk}, Selected "
            f"tracks:{self.nseltrk}, " + (f"BDT tracks:{self.nbdttrk}, " if self.bdt else "") +
            f"Butterfly tracks:{self.nbtrtrk}  with GoodTriggers:"
            f"{self.nevents - self.nbadtrigs_actual}, Actual triggers: {self.ntrigs_actual} (with AllTriggers:"
            f"{self.nevents} and BadTriggers in the range: {self.nbadtrigs_actual} (or {len(self.badtriggers)} in the "
            f"full run))")
        if self.weudaqout:
            log(f"nweudaqtrks={self.nweudaqtrks}")
        cx = self.counters.counters_x_trg
        if len(cx) > 0:
            cx[0] = cx[0] if (cx[0] != 0 and cfg["first2process"] != 0) else 0
            self.counters.plot_counters(str(self.paths.dir / f"{self.paths.stem}_multiplicities_vs_triggers.pdf"),
                                        self.runnum)
        else:
            log("no events: no multiplicity plot")
        grxz, gryz, grpz = draw_pages(self)
        if cfg["fit_kalman"]:
            kalman.draw(self.histos, cfg, self.paths.dir / f"{self.paths.stem}_kalman.pdf", self.det_canvas, self.det_pad)
        fout = ROOT.TFile(str(self.root_path), "RECREATE")
        fout.cd()
        for h in self.histos.values():
            h.Write()
        for g in (grxz, gryz, grpz):
            if g is not None:
                g.Write()
        fout.Write()
        fout.Close()
        if self.weudaqout:
            self.fEUDAQout.cd()
            self.tEUDAQout.Write()
            self.tEUDAQoutMeta.Write()
            self.fEUDAQout.Write()
            self.fEUDAQout.Close()
        return self._summary()

    def _summary(self) -> dict:
        d = self.tracks_triggers_dict
        for k in ("all", "even", "odd"):
            for what in ("pix", "cls"):
                for which in ("all", "good"):
                    n = d[k]["trgs"][which]
                    d[k][what][which] /= n if n > 0 else -1
        t = self.trkpertrg
        n = len(t["Good"])
        if n > 1:
            self.log(f"Mean and Stdev per trigger ({n} good triggers):")
            for k in ("Good", "Acceptance", "Selected", "Butterfly"):
                sd = np.std(t[k], ddof=1)
                self.log(f"   {k} tracks: {np.mean(t[k])} +- {sd} --> SE={sd / math.sqrt(n)}")

        def ints(x):
            if isinstance(x, dict):
                return {k: ints(v) for k, v in x.items()}
            return int(x) if isinstance(x, (int, float)) else x
        self.tracks_triggers_dict = ints(d)
        self.log(f"counters: {self.tracks_triggers_dict}")
        out = {"all": self.nalltrk, "good": self.ngodtrk, "acceptance": self.nacctrk, "selected": self.nseltrk,
               "butterfly": self.nbtrtrk, "events": self.nevents, "bad_triggers": self.nbadtrigs_actual,
               "per_trigger": self.tracks_triggers_dict}
        if self.bdt:
            out["bdt"] = self.nbdttrk
        return out


def event_files(paths: RunPaths) -> list[Path]:
    files = [p for p in paths.event_files() if p.stat().st_size > 0]
    if not files:
        raise WTrackerError(f"no event files {paths.stem}_<i>.pkl in {paths.dir}: run `wtracker reco` first")
    return files


def analyze(cfg, output_root, waves=False, eudaq=False, toys=False, log=print) -> AnalysisResult:
    t0 = time.time()
    if cfg.job is None or cfg.run is None:
        raise WTrackerError("analyze needs a job and a run")
    from ..plotting import set_style
    set_style()  # after .counters was imported: its plot restores ROOT's default margins, as the old code did
    raw = find_raw_file(cfg["inputfile"], cfg["is_file_per_shot"])
    paths = RunPaths(output_root, cfg.job.name, cfg.run, raw, facility_of(cfg["inputfile"]), cfg["hfilesufx"],
                     cfg.job.inputs_from)
    files = event_files(paths)
    if eudaq and not cfg["saveprimitive_pixels"]:
        raise WTrackerError("--eudaq needs the pixels of the clusters, which the event files keep only with "
                            "RUN.saveprimitive_pixels = true: re-run `wtracker reco` with it")
    paths.displays.mkdir(parents=True, exist_ok=True)
    log(f"input:  {paths.dir}  ({len(files)} event files)")
    a = EventAnalysis(cfg, paths, waves=waves, eudaq=eudaq, toys=toys, log=log, output_root=output_root)
    write_analysis_record(cfg, paths)   # the cuts that make the track file (combine can only narrow them)
    counts = a.run(files)
    if cfg["plot_offline_evtdisp"]:
        from ..display.browser import write_index
        write_index(paths.displays, log=log)
    log(f"output: {a.pdf_path}")
    log(f"        {a.root_path}")
    log(f"        {a.tracks_path}")
    return AnalysisResult(paths, a.nevents, counts, time.time() - t0)

