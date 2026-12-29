# WTracker - written by Noam Tal Hod (noam.hod@weizmann.ac.il)
"""The noise scan of a run (``wtracker noise``; port of scripts/noise_analyzer.py).

Counts the hits of every pixel over the run (entries 0 .. nmax2process; every entry with nmax2process = 0) into
<run dir>/<stem>_noise.root: per chip, h_noisescan_pix_occ_1D_<det> (by global pixel bin) and
h_noisescan_pix_occ_2D_<det>. The reconstruction (with RUN.skipmasking off) masks every pixel with more hits than
mean + nSigma x spread of these counts (the busiest pTrim fraction left out of the mean and spread), see
reco.pixels.load_noise_mask. Events with a DAQ error flag are skipped (data only).

The scan also counts the hits of every (stave, chip) in the file. A chip of the setup with no hit at all while the
file has hits on (stave, chip) ids that the setup does not map is a wrong DETECTOR.det2stvchp (e.g. a setup copied
from E320, whose chips are 8, 6, 4, 2, 0, for the lab files, whose chips are the planes 0-3): the scan stops and
names both, and writes no file. A chip with no hit while every chip of the file is mapped is only reported (it may
be off): nothing is masked on it.

The same file also gets h_noisescan_pix_occ_1D_<det>_masked and _2D_<det>_masked: the same counts after the mask
(the masked pixels emptied), i.e. what the reconstruction keeps (the user, 23 Dec 2026). `wtracker noise
--add-masked` adds them to an existing scan without scanning again (e.g. after a change of [NOISE]).

It is meant for a run taken for the purpose (beam off, or cosmics) or for the cosmics run itself: the tracks of a
beam run would be masked as noise."""
from __future__ import annotations

import time
from dataclasses import dataclass
from pathlib import Path

from ..errors import WTrackerError
from ..geometry import Geometry
from ..io.paths import RunPaths, find_raw_file
from ..io.raw import RawFile, is_preprocessed
from ..io.rootenv import import_root
from .pixels import PixelMatrix, daq_errors, load_noise_mask, pixels_from_event


@dataclass
class NoiseResult:
    path: Path
    n_events: int
    n_skipped: int
    masked: dict  # {det: number of masked pixels}
    seconds: float


def scan(cfg, raw: Path, out: Path, log=print) -> tuple[int, int]:
    """Fill and write the noise histograms; returns (events used, events skipped for DAQ errors)."""
    ROOT = import_root()
    geo = Geometry(cfg)
    matrix = PixelMatrix.from_config(cfg)
    nx, ny = cfg["npix_x"], cfg["npix_y"]
    with RawFile(raw, cfg) as rf:
        n_tree = rf.n_events
        log(f"Events in tree: {n_tree}")
        if cfg["nmax2process"] > 0:
            log(f"Will process only {cfg['nmax2process']} events")
        fout = ROOT.TFile(str(out), "RECREATE")
        fout.cd()
        h1, h2 = {}, {}
        for det in cfg["detectors"]:
            h1[det] = ROOT.TH1D("h_noisescan_pix_occ_1D_" + det, ";Pixel;Hits", nx * ny, 1, nx * ny + 1)
            h2[det] = ROOT.TH2D("h_noisescan_pix_occ_2D_" + det, ";Pixel;Hits", nx + 1, -0.5, nx + 0.5, ny + 1, -0.5, ny + 0.5)
        preproc = is_preprocessed(cfg["inputfile"])
        nproc = nskip = 0
        found: dict = {}                           # (stave, chip) of the file -> hits
        ndet = {det: 0 for det in cfg["detectors"]}
        for i in range(n_tree):
            # (as before: nmax2process + 1 events are used)
            if cfg["nmax2process"] > 0 and nproc > cfg["nmax2process"]:
                break
            evt = rf.entry(i)
            if not cfg["isMC"]:
                nerrs, errs = daq_errors(evt, cfg)
                if nerrs > 0:
                    log(f"Skipping event {i} due to errors: {errs}")
                    nskip += 1
                    continue
            for st in evt.event.st_ev_buffer:
                for ch in st.ch_ev_buffer:
                    k = (int(st.stave_id), int(ch.chip_id))
                    found[k] = found.get(k, 0) + int(ch.hits.size())
            _, _, _, pixels = pixels_from_event(evt, geo, matrix, preprocessed=preproc, log=log)
            for det in cfg["detectors"]:
                ndet[det] += len(pixels[det])
                for pix in pixels[det]:
                    h1[det].AddBinContent(h2[det].FindBin(pix.x, pix.y), 1)
                    h2[det].Fill(pix.x, pix.y)
            if nproc % 10000 == 0 and nproc > 0:
                log(f"event: {nproc}")
            nproc += 1
        problem = chip_map_problem(cfg, found, ndet, nproc, raw.name)
        if problem:
            fout.Close()
            out.unlink(missing_ok=True)
            raise WTrackerError(problem)
        for det in cfg["detectors"]:
            if ndet[det] == 0:
                log(f"Warning: no hit of {det} {_ids(cfg['det2stvchp'][det])} in the {nproc} events: nothing is masked "
                    f"on it")
        fout.Write()
        fout.Close()
    return nproc, nskip


def _ids(sc) -> str:
    return f"(stave {sc[0]}, chip {sc[1]})"


def chip_map_problem(cfg, found: dict, ndet: dict, nevents: int, name: str) -> str | None:
    """The error message when chips of the setup have no hit while the file has hits on (stave, chip) ids the setup
    does not map (found: {(stave, chip): hits} of the file; ndet: {det: hits}); None otherwise."""
    empty = [d for d in cfg["detectors"] if ndet[d] == 0]
    mapped = {tuple(cfg["det2stvchp"][d]) for d in cfg["detectors"]}
    unmapped = {k: n for k, n in found.items() if n > 0 and k not in mapped}
    if not empty or not unmapped:
        return None
    infile = ", ".join(f"{k}: {n}" for k, n in sorted(found.items()))
    setup = ", ".join(f"{d} = {list(cfg['det2stvchp'][d])}" for d in cfg["detectors"])
    nohit = ", ".join(f"{d} {_ids(cfg['det2stvchp'][d])}" for d in empty)
    return (f"no hit of {nohit} in the {nevents} events of {name}, which has hits on (stave, chip) = {infile}; "
            f"{', '.join(str(k) for k in sorted(unmapped))} are not in the setup. DETECTOR.det2stvchp must give the "
            f"(stave, chip) ids of the file; the setup has {setup}. No noise file was written.")


def noise_scan(cfg, output_root, force=False, log=print) -> NoiseResult:
    t0 = time.time()
    if cfg.job is None or cfg.run is None:
        raise WTrackerError("noise needs a job and a run")
    raw = find_raw_file(cfg["inputfile"], cfg["is_file_per_shot"])
    paths = RunPaths(output_root, cfg.job.name, cfg.run, raw, cfg["run_digits"], cfg["hfilesufx"])
    out = paths.noise
    if out.exists() and not force:
        raise WTrackerError(f"{out} exists: give --force to redo the noise scan")
    out.parent.mkdir(parents=True, exist_ok=True)
    log(f"input:  {raw}")
    n, nskip = scan(cfg, raw, out, log)
    log(f"Noise scan histos saved in: {out}")
    masked = load_noise_mask(out, cfg, log)
    add_masked(out, cfg, masked, log)
    return NoiseResult(out, n, nskip, {d: len(m) for d, m in masked.items()}, time.time() - t0)


MASKED = "_masked"


def add_masked(path: Path, cfg, masked: dict, log=print) -> None:
    """Write h_noisescan_pix_occ_1D/2D_<det>_masked into the noise file: the scan's histograms with the masked pixels
    emptied (replacing earlier ones)."""
    ROOT = import_root()
    f = ROOT.TFile(str(path), "UPDATE")
    if not f or f.IsZombie():
        raise WTrackerError(f"cannot open {path}")
    for det in cfg["detectors"]:
        h1, h2 = f.Get("h_noisescan_pix_occ_1D_" + det), f.Get("h_noisescan_pix_occ_2D_" + det)
        if not h1 or not h2:
            raise WTrackerError(f"{path} has no noise histograms of {det}")
        m1, m2 = h1.Clone(h1.GetName() + MASKED), h2.Clone(h2.GetName() + MASKED)
        for x, y in masked[det].values():
            b = h2.FindBin(x, y)   # the 1D histogram counts by this global bin too (see scan)
            m1.SetBinContent(b, 0)
            m2.SetBinContent(b, 0)
        for m in (m1, m2):
            m.SetTitle(m.GetTitle() + " (after the noise mask)" if m.GetTitle() else "after the noise mask")
            m.ResetStats()
            m.SetDirectory(f)
            m.Write("", ROOT.TObject.kOverwrite)
    f.Close()
    log(f"Added the histograms after the mask ({MASKED}) to {path}: "
        + ", ".join(f"{d}: {len(m)} masked" for d, m in masked.items()))


def add_masked_to_scan(cfg, output_root, log=print) -> Path:
    """`wtracker noise --add-masked`: the _masked histograms for the existing noise scan of the run (this job's)."""
    if cfg.job is None or cfg.run is None:
        raise WTrackerError("noise needs a job and a run")
    raw = find_raw_file(cfg["inputfile"], cfg["is_file_per_shot"])
    paths = RunPaths(output_root, cfg.job.name, cfg.run, raw, cfg["run_digits"], cfg["hfilesufx"])
    if not paths.noise.exists():
        raise WTrackerError(f"no noise scan {paths.noise}: run `wtracker noise` first")
    add_masked(paths.noise, cfg, load_noise_mask(paths.noise, cfg, log), log)
    return paths.noise
