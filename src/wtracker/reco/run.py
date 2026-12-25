# WTracker - written by Noam Tal Hod (noam.hod@weizmann.ac.il)
"""`wtracker reco`: reconstruct one run (replaces scripts/multiproc_analyzer.py).

The entries first2process .. first2process+nmax2process-1 (0 = all) are split into RUN.nCPU contiguous ranges, one
worker process per range (fork). Each worker streams its events to <stem>_<i>.pkl and writes its histograms to a
part file; the parent adds the parts in range order, computes the mean-cluster-size maps and writes
<stem>_multiprocess_histograms.root. Nothing is written next to the input.
"""
from __future__ import annotations

import json
import multiprocessing as mp
import pickle
import shutil
import time
from dataclasses import dataclass

import numpy as np

from ..errors import WTrackerError
from ..geometry import Geometry
from ..io import eventstore
from ..io.paths import RunPaths, find_raw_file
from ..io.raw import RawFile
from ..io.rootenv import import_root
from ..io.runs import facility_of
from .pixels import empty_mask, load_noise_mask
from .pipeline import Reconstruction, check_supported


@dataclass
class RecoResult:
    paths: RunPaths
    n_events: int
    ranges: list
    seconds: float


def _jsonable(v):
    if isinstance(v, dict):
        return {str(k): _jsonable(x) for k, x in v.items()}
    if isinstance(v, (list, tuple)):
        return [_jsonable(x) for x in v]
    if isinstance(v, (str, int, float, bool)) or v is None:
        return v
    return str(v)


def entry_ranges(n_in_tree, first, nmax, nworkers):
    """The contiguous entry ranges of the workers (as the old code: numpy.array_split)."""
    n = n_in_tree - first
    if 0 < nmax <= n:
        n = nmax
    full = range(first, first + n)
    if n <= 0:
        return []
    return [[int(i) for i in r] for r in (np.array_split(full, nworkers) if n >= nworkers else [full])]


def bad_triggers_for(cfg, paths: RunPaths, log=print) -> list:
    if not (cfg["runtype"] == "beam" and cfg["checkbadtriggers"] and not cfg["isMC"]):
        log("Not removing any triggers")
        return []
    f = paths.find_input(paths.bad_triggers, f"beam_quality/{paths.stem}_BadTriggers.pkl")
    if f is None:
        raise WTrackerError(f"checkbadtriggers is on but there is no bad-trigger list ({paths.bad_triggers}): run the "
                            "beam-quality step first, or set RUN.checkbadtriggers=false")
    bad = eventstore.load(f)
    log(f"Found {len(bad)} bad triggers in {f}")
    return bad


def noise_mask_for(cfg, paths: RunPaths, log=print) -> dict:
    if cfg["skipmasking"]:
        log("Skipping/ignoring the noise mask")
        return empty_mask(cfg)
    f = paths.find_input(paths.noise, f"{paths.stem}_noise.root")
    if f is None:
        raise WTrackerError(f"the noise mask is on but there is no noise scan ({paths.noise}): run the noise step "
                            "first, or set RUN.skipmasking=true")
    return load_noise_mask(f, cfg, log)


# -------------------------------------------------------------------------------------------- the worker
def run_range(cfg, raw, irange, entries, masked, badtriggers, paths: RunPaths, part_file, log=print, verbose=False):
    """Reconstruct the entries of one range; returns the part file with its histograms."""
    geo = Geometry(cfg)
    rec = Reconstruction(cfg, geo, masked, badtriggers, log=log, verbose=verbose, display_page=paths.display_page)
    writer = None if cfg["skiptracking"] else eventstore.StreamWriter(paths.events(irange))
    n, last_pct = len(entries), 0
    with RawFile(raw, cfg) as rf:
        meta = rf.meta(log=log)
        for k, i in enumerate(entries):
            event = rec.process(i, rf.entry(i), meta, runnumber=meta.run)
            if writer is not None:
                writer.write(event)
            pct = int(100 * (k + 1) / n)
            if pct % 10 == 0 and pct != last_pct:
                last_pct = pct
                log(f"worker {irange}: {pct}%")
    if writer is not None:
        writer.close()
    ROOT = import_root()
    f = ROOT.TFile(str(part_file), "RECREATE")
    for h in rec.histos.values():
        h.Write()
    f.Close()
    return str(part_file)


def _worker(args):
    cfg, raw, irange, entries, masked, badtriggers, paths, part_file, verbose = args
    return run_range(cfg, raw, irange, entries, masked, badtriggers, paths, part_file, verbose=verbose)


# -------------------------------------------------------------------------------------------- one run
def reconstruct(cfg, output_root, workers=None, log=print, verbose=False) -> RecoResult:
    t0 = time.time()
    check_supported(cfg)
    if cfg.job is None or cfg.run is None:
        raise WTrackerError("reco needs a job and a run")
    raw = find_raw_file(cfg["inputfile"], cfg["is_file_per_shot"])
    paths = RunPaths(output_root, cfg.job.name, cfg.run, raw, facility_of(cfg["inputfile"]), cfg["hfilesufx"],
                     cfg.job.inputs_from)
    for d in (paths.dir, paths.config_used.parent, paths.bad_triggers.parent, paths.displays):
        d.mkdir(parents=True, exist_ok=True)
    log(f"input:  {raw}")
    log(f"output: {paths.dir}")
    with open(paths.config_used, "wb") as f:
        pickle.dump(dict(cfg.map), f, protocol=pickle.HIGHEST_PROTOCOL)
    with open(paths.config_used.with_suffix(".json"), "w") as f:
        json.dump({"job": str(cfg.job.path), "run": cfg.run, "warnings": cfg.warnings,
                   "config": _jsonable(cfg.map), "sources": cfg.sources}, f, indent=1)
    badtriggers = bad_triggers_for(cfg, paths, log)
    masked = noise_mask_for(cfg, paths, log)

    with RawFile(raw, cfg) as rf:  # loads the DetectorEvent dictionary in the parent, before the fork
        n_tree = rf.n_events
        meta = rf.meta(log=log)
    log(f"run {meta.run}: start {meta.start}, end {meta.end}, {meta.dur} h; {n_tree} entries")
    nworkers = workers or cfg["nCPU"]
    if nworkers < 1 or nworkers > mp.cpu_count():
        raise WTrackerError(f"workers must be in 1..{mp.cpu_count()} (got {nworkers})")
    ranges = entry_ranges(n_tree, cfg["first2process"], cfg["nmax2process"], nworkers)
    if not ranges:
        raise WTrackerError(f"nothing to process: first2process={cfg['first2process']} with {n_tree} entries")
    for old in paths.event_files():
        old.unlink()  # a previous reconstruction of this run with more workers
    parts_dir = paths.dir / ".parts"
    parts_dir.mkdir(exist_ok=True)
    jobs = [(cfg, raw, i, r, masked, badtriggers, paths, parts_dir / f"part_{i}.root", verbose) for i, r in enumerate(ranges)]
    log(f"{sum(len(r) for r in ranges)} entries in {len(ranges)} range(s): " +
        ", ".join(f"[{r[0]}..{r[-1]}]" for r in ranges))
    if len(jobs) == 1:
        parts = [_worker(jobs[0])]
    else:
        ctx = mp.get_context("fork")
        with ctx.Pool(len(jobs), maxtasksperchild=1) as pool:
            parts = pool.map(_worker, jobs, chunksize=1)

    # merge in range order
    from .histograms import RecoHistograms
    ROOT = import_root()
    total = RecoHistograms(cfg, Geometry(cfg))
    for p in parts:
        f = ROOT.TFile(p, "READ")
        for name, h in total.items():
            part = f.Get(name)
            if not part:
                raise WTrackerError(f"{p} has no {name}")
            h.Add(part)
        f.Close()
    total.postprocess()
    total.write(paths.histograms)
    shutil.rmtree(parts_dir)
    dt = time.time() - t0
    log(f"wrote {paths.histograms.name} and {len(ranges)} event file(s) in {dt:.0f} s")
    if cfg["plot_online_evtdisp"]:
        from ..display.browser import write_index
        write_index(paths.displays, log=log)
    return RecoResult(paths, sum(len(r) for r in ranges), ranges, dt)
