# WTracker - written by Noam Tal Hod (noam.hod@weizmann.ac.il)
"""The tracks a BDT sees: one pass over a run's event files -> one row per base-selected track.

The base selection is the analysis selection with the chi2/dof window and the max cluster size of the spec
([bdt.base]) and without the butterfly: a successful fit, maxcls, chi2/dof, the geometric acceptance, one track per
Hough tunnel (unless the job allows several), the job's shared-cluster rule. The butterfly is only flagged
(the butterfly of combine, CUTS.combine_butterfly, of the first signal run, for every sample), so the tables can apply it after the BDT.
The events are those the reconstruction stored, minus the bad triggers (and below RUN.first2process).
Port of studies/darkcurrent/extract.py + cutflow.base_tracks (+ darkkill.pop_truth / mceff.match for the MC).
"""
from __future__ import annotations

import json
import math
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from ..errors import WTrackerError

# name: what it is (the inputs are computed for every track; the spec chooses which ones the BDT uses)
# the inputs a spec can use. Positions: the fitted line at zDipoleExit (D) and at the first chip (0), with the global
# alignment applied; angles: atan2(dx, dz) and atan2(dy, dz) of the fitted direction
INPUTS = {
    "xD": "x at the dipole exit [mm]",
    "yD": "y at the dipole exit [mm]",
    "thx": "angle in xz [mrad]",
    "thy": "angle in yz [mrad]",
    "x0": "x at the first chip [mm]",
    "y0": "y at the first chip [mm]",
    "chi2dof": "chi2/dof of the fit",
    "maxcls": "largest cluster [pixels]",
}
NAMES = tuple(INPUTS)


def track_inputs(track, geo) -> list:
    """The values of INPUTS for one track (in that order)."""
    r0, _rN, _rW, _rF, rD = geo.track_at_extremes(track.params)
    d = track.direction
    return [rD[0], rD[1], math.atan2(d[0], d[2]) * 1e3, math.atan2(d[1], d[2]) * 1e3, r0[0], r0[1],
            track.chi2ndof, track.maxcls]


def base_tracks(tracks, cfg, sel, base) -> list:
    """The base selection (see the module docstring) of the tracks of one event, in their stored order."""
    from ..reco.selections import keep_best_chi2_track_per_tunnel, resolve_shared_clusters
    c2min, c2max = base["cut_chi2dof"]
    acc = [t for t in tracks if t.success and t.maxcls <= base["cut_maxcls"] and c2min <= t.chi2ndof <= c2max
           and sel.geoacc(t)]
    if not cfg["cut_allow_multiple_trks_per_tunnel"]:
        acc = keep_best_chi2_track_per_tunnel(acc)
    return resolve_shared_clusters(acc, cfg)


@dataclass
class RunFeatures:
    """One run: per track the trigger, the inputs (columns NAMES), the butterfly flag; for the MC the truth."""
    job: str
    run: int
    ngood: int                  # good triggers (events) read
    trigger: np.ndarray         # int, per track
    X: np.ndarray               # (ntracks, len(NAMES))
    butterfly: np.ndarray       # bool
    reco: dict                  # the reconstruction settings the model is tied to (model.RECO_KEYS)
    # MC only: the particle a track matches on every plane, and the particles of the truth
    match_pid: np.ndarray | None = None     # -1 when the track is not a full match
    match_pop: np.ndarray | None = None     # its population (-1: none)
    particles: np.ndarray | None = None     # (n, 3): trigger, pid, population of the particles crossing all planes

    def col(self, name) -> np.ndarray:
        return self.X[:, NAMES.index(name)]

    def save(self, path: Path):
        path.parent.mkdir(parents=True, exist_ok=True)
        arrays = dict(trigger=self.trigger, X=self.X, butterfly=self.butterfly,
                      meta=np.array(json.dumps({"job": self.job, "run": self.run, "ngood": self.ngood,
                                                "names": list(NAMES), "reco": self.reco})))
        if self.match_pid is not None:
            arrays.update(match_pid=self.match_pid, match_pop=self.match_pop, particles=self.particles)
        tmp = path.with_suffix(".tmp.npz")
        np.savez_compressed(tmp, **arrays)
        tmp.replace(path)

    @staticmethod
    def load(path: Path) -> "RunFeatures":
        with np.load(path, allow_pickle=False) as z:
            meta = json.loads(str(z["meta"]))
            if meta["names"] != list(NAMES):
                raise WTrackerError(f"{path} was written with other inputs ({meta['names']}): run with --force")
            mc = "match_pid" in z
            return RunFeatures(meta["job"], meta["run"], meta["ngood"], z["trigger"], z["X"], z["butterfly"],
                               meta["reco"], z["match_pid"] if mc else None, z["match_pop"] if mc else None,
                               z["particles"] if mc else None)


def mc_truth(rawfile, ndet: int) -> dict:
    """{(entry, pid): (population, number of planes it fired)} from the truth branches of a fake-MC raw file
    (t_det, t_pid, t_pop; written by `wtracker mc`). Background (pid < 0) is left out."""
    from ..io.rootenv import import_root
    ROOT = import_root()
    f = ROOT.TFile.Open(str(rawfile))
    if not f or f.IsZombie():
        raise WTrackerError(f"cannot open {rawfile}")
    t = f.Get("MyTree")
    if not t or not t.GetBranch("t_pop"):
        raise WTrackerError(f"{rawfile} has no MC truth (t_pop): an mc_* sample needs a file made by `wtracker mc`")
    P: dict = {}
    for i in range(t.GetEntries()):
        t.GetEntry(i)
        for d, p, pp in zip(t.t_det, t.t_pid, t.t_pop):
            if p < 0:
                continue
            q = P.setdefault((i, int(p)), [int(pp), set()])
            q[1].add(int(d))
    f.Close()
    return {k: (q[0], len(q[1])) for k, q in P.items()}


def extract(events, cfg, base, bf_cfg, badtriggers=(), truth=None, job="", run=-1, reco=None) -> RunFeatures:
    """The RunFeatures of a stream of stored events. bf_cfg: the configuration whose combine butterfly (CUTS.combine_butterfly) is flagged.
    truth: mc_truth() of the run for an MC sample (the MC trigger number is the entry of the raw file)."""
    from ..analysis.combine import butterfly_cut
    from ..geometry import Geometry
    from ..objects import truth_match_degree
    from ..reco.selections import Selections
    geo = Geometry(cfg)
    sel = Selections(cfg, geo)
    bad = set(int(b) for b in badtriggers)
    ndet = len(cfg["detectors"])
    trg, rows, bf, mpid, mpop = [], [], [], [], []
    seen = set()
    ngood = 0
    for ev in events:
        trigger = int(ev.trigger)
        if trigger < cfg["first2process"] or trigger in bad:
            continue
        ngood += 1
        seen.add(trigger)
        for t in base_tracks(ev.tracks, cfg, sel, base):
            trg.append(trigger)
            rows.append(track_inputs(t, geo))
            bf.append(butterfly_cut(t, bf_cfg))
            if truth is not None:
                deg, pid = truth_match_degree(t, ndet)
                q = truth.get((trigger, pid)) if deg == ndet else None
                mpid.append(pid if q is not None else -1)
                mpop.append(q[0] if q is not None else -1)
    out = RunFeatures(job, run, ngood, np.array(trg, dtype=np.int64),
                      np.array(rows, dtype=float).reshape(len(rows), len(NAMES)), np.array(bf, dtype=bool), reco or {})
    if truth is not None:
        parts = [(k[0], k[1], q[0]) for k, q in truth.items() if q[1] == ndet and k[0] in seen]
        out.match_pid = np.array(mpid, dtype=np.int64)
        out.match_pop = np.array(mpop, dtype=np.int64)
        out.particles = np.array(sorted(parts), dtype=np.int64).reshape(len(parts), 3)
    return out


def run_inputs(cfg, output_root):
    """(the event files, the bad triggers) of the reconstruction of one run of a job."""
    from ..io import eventstore
    from ..io.paths import RunPaths, find_raw_file
    from ..io.runs import facility_of
    raw = find_raw_file(cfg["inputfile"], cfg["is_file_per_shot"])
    paths = RunPaths(output_root, cfg.job.name, cfg.run, raw, facility_of(cfg["inputfile"]), cfg["hfilesufx"],
                     cfg.job.inputs_from)
    files = [p for p in paths.event_files() if p.stat().st_size > 0]
    if not files:
        raise WTrackerError(f"no event files of {cfg.job.name} run {cfg.run} in {paths.dir}: "
                            f"run `wtracker reco {cfg.job.name} --run {cfg.run}` first")
    bad = []
    if cfg["runtype"] == "beam" and cfg["checkbadtriggers"]:
        f = paths.find_input(paths.bad_triggers, f"beam_quality/{paths.stem}_BadTriggers.pkl")
        if f is None:
            raise WTrackerError(f"{cfg.job.name} run {cfg.run}: checkbadtriggers is on but there is no bad-trigger "
                                f"list ({paths.bad_triggers}): run `wtracker e320 beam-quality` first")
        bad = eventstore.load(f)
    return files, bad, raw


def stream(files):
    from ..io import eventstore
    for fpkl in files:
        with open(fpkl, "rb") as handle:
            yield from eventstore.read_stream(handle)
