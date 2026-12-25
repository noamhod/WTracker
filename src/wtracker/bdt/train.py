# WTracker - written by Noam Tal Hod (noam.hod@weizmann.ac.il)
"""Training: the features of every sample, the fold models (signal vs background), the working points, the scores.

Port of the "data raw6" setup of studies/darkcurrent/bdt_final.py: the background and signal are DATA; the MC is
used only to measure the signal efficiency (the working points: the BDT cut alone keeping a fraction of the MC core
particles that the base selection finds) and to validate.
"""
from __future__ import annotations

import pickle
import time
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from ..errors import WTrackerError
from .features import NAMES, RunFeatures, extract, mc_truth, run_inputs, stream
from .model import FoldedBDT, diff_settings, reco_settings
from .spec import Spec


@dataclass
class SampleData:
    """The runs of one sample put together."""
    label: str
    role: str
    runs: list                          # RunFeatures
    run: np.ndarray = field(init=False)
    trigger: np.ndarray = field(init=False)
    X: np.ndarray = field(init=False)   # all NAMES
    butterfly: np.ndarray = field(init=False)
    ngood: int = field(init=False)

    def __post_init__(self):
        rs = self.runs
        self.run = np.concatenate([np.full(len(r.trigger), r.run) for r in rs]) if rs else np.zeros(0, int)
        self.trigger = np.concatenate([r.trigger for r in rs])
        self.X = np.vstack([r.X for r in rs])
        self.butterfly = np.concatenate([r.butterfly for r in rs])
        self.ngood = sum(r.ngood for r in rs)
        if rs and rs[0].match_pid is not None:
            self.match_pid = np.concatenate([r.match_pid for r in rs])
            self.match_pop = np.concatenate([r.match_pop for r in rs])
            self.particles = np.vstack([np.column_stack([np.full(len(r.particles), r.run), r.particles]) for r in rs])
        else:
            self.match_pid = self.match_pop = self.particles = None

    def inputs(self, names) -> np.ndarray:
        return self.X[:, [NAMES.index(n) for n in names]]

    def col(self, name) -> np.ndarray:
        return self.X[:, NAMES.index(name)]

    def ngood_of(self, runs) -> int:
        return sum(r.ngood for r in self.runs if r.run in runs)

    @property
    def is_mc(self) -> bool:
        return self.match_pid is not None


def feature_path(spec: Spec, output_root, job: str, run: int) -> Path:
    return spec.outdir(output_root) / "features" / f"{job}_run{run}.npz"


def features(spec: Spec, output_root, force=False, only=None, log=print) -> dict:
    """{label: SampleData}; a run's features are extracted from its event files once and then read from
    <output_root>/bdt/<name>/features/ (force: extract again)."""
    from ..config import load
    out = {}
    sig = spec.of_role("signal")[0]
    bf_cfg = load(spec.job_file(sig.job), run=sig.runs[0])
    for s in spec.samples:
        if only is not None and s.role not in only:
            continue
        runs = []
        for run in s.runs:
            cfg = load(spec.job_file(s.job), run=run)
            p = feature_path(spec, output_root, cfg.job.name, run)
            if p.exists() and not force:
                runs.append(RunFeatures.load(p))
                continue
            t0 = time.time()
            files, bad, raw = run_inputs(cfg, output_root)
            truth = None
            if s.is_mc:
                if not (cfg["isMC"] and cfg["isFakeMC"]):
                    raise WTrackerError(f"sample {s.label} has role {s.role} but {cfg.job.name} is not a fake-MC job")
                truth = mc_truth(raw, len(cfg["detectors"]))
            rf = extract(stream(files), cfg, spec.base, bf_cfg, bad, truth, cfg.job.name, run, reco_settings(cfg))
            rf.save(p)
            log(f"{s.label}: {cfg.job.name} run {run}: {rf.ngood} good triggers, {len(rf.trigger)} base tracks "
                f"({time.time() - t0:.0f} s) -> {p}")
            runs.append(rf)
        out[s.label] = SampleData(s.label, s.role, runs)
    return out


def check_settings(spec: Spec, data: dict) -> dict:
    """All the data runs must share the reconstruction settings (the model is tied to them); the MC runs must share
    the seeding. Returns the settings."""
    ref, where = None, None
    for s in spec.samples:
        for r in data[s.label].runs:
            if ref is None:
                ref, where = r.reco, f"{r.job} run {r.run}"
                continue
            d = diff_settings(ref, r.reco)
            if s.is_mc:
                d = [k for k in d if k.startswith("seed_")]
            if d:
                raise WTrackerError(f"the samples must be reconstructed alike: {r.job} run {r.run} differs from {where} "
                                    f"in {', '.join(d[:6])}{' ...' if len(d) > 6 else ''}")
    return ref


def core_keys(D: SampleData, core: int):
    """The MC core particles crossing all planes (keys run, trigger, pid) and, per track, the key of the core particle
    it fully matches (None otherwise)."""
    truth = {(int(r), int(t), int(p)) for r, t, p, q in D.particles if q == core}
    key = [(int(r), int(t), int(p)) if q == core else None
           for r, t, p, q in zip(D.run, D.trigger, D.match_pid, D.match_pop)]
    return truth, key


def particle_curve(scores, keys, ok=None) -> np.ndarray:
    """One entry per particle found (its best track's score), sorted: the efficiency curve of the cut."""
    best: dict = {}
    for i, (k, x) in enumerate(zip(keys, scores)):
        if k is None or (ok is not None and not ok[i]):
            continue
        best[k] = min(best.get(k, 9.), x)
    return np.sort(np.array(list(best.values())))


def train(spec: Spec, output_root, force_features=False, log=print):
    t0 = time.time()
    data = features(spec, output_root, force=force_features, log=log)
    settings = check_settings(spec, data)
    S = [data[s.label] for s in spec.of_role("signal")]
    B = [data[s.label] for s in spec.of_role("background")]
    Xs = np.vstack([d.inputs(spec.inputs) for d in S])
    Gs = np.concatenate([d.trigger for d in S])
    Xb = np.vstack([d.inputs(spec.inputs) for d in B])
    Gb = np.concatenate([d.trigger for d in B])
    log(f"training: {len(Xs)} signal tracks ({', '.join(d.label for d in S)}) vs {len(Xb)} background tracks "
        f"({', '.join(d.label for d in B)}), inputs {', '.join(spec.inputs)}, {spec.nfold} folds by trigger")
    model, ss, sb = FoldedBDT.fit(Xs, Gs, Xb, Gb, spec.inputs, spec.nfold, spec.model)
    scores, i, j = {}, 0, 0
    for d in S:
        scores[d.label] = ss[i:i + len(d.trigger)]
        i += len(d.trigger)
    for d in B:
        scores[d.label] = sb[j:j + len(d.trigger)]
        j += len(d.trigger)
    for s in spec.samples:
        if s.label not in scores:
            d = data[s.label]
            scores[s.label] = model.score(d.inputs(spec.inputs), d.trigger)
    meta = {"name": spec.name, "description": spec.description, "applies_to": spec.applies_to, "reco": settings,
            "spec": str(spec.path), "wp_reference": spec.wp_reference, "base": spec.base,
            "samples": {s.label: {"role": s.role, "job": s.job, "runs": list(s.runs)} for s in spec.samples}}
    if spec.wp_reference == "mc_signal":
        M = data[spec.of_role("mc_signal")[0].label]
        truth, keys = core_keys(M, spec.mc_core_population)
        curve = particle_curve(scores[M.label], keys)
        meta.update(curve=curve.tolist(), npool=len(curve), ntruth=len(truth),
                    pool=f"the population-{spec.mc_core_population} particles of {M.label} crossing all planes "
                         f"that the base selection finds ({len(curve)} of {len(truth)})")
    else:
        curve = np.sort(np.concatenate([scores[d.label] for d in S]))
        meta.update(curve=curve.tolist(), npool=len(curve), ntruth=None,
                    pool=f"the base tracks of {', '.join(d.label for d in S)} (out-of-fold)")
    model.meta = meta
    meta["working_points"] = {f"{e:g}": model.threshold(e) for e in spec.working_points}
    out = spec.outdir(output_root)
    model.save(spec.model_path(output_root))
    with open(out / "scores.pkl", "wb") as f:
        pickle.dump(scores, f, protocol=pickle.HIGHEST_PROTOCOL)
    from .report import auc
    log(f"AUC (out-of-fold) {S[0].label} vs {B[0].label}: {auc(ss, sb):.3f}")
    log("working points (score <= threshold): " + "  ".join(f"{100 * e:g}% -> {t:.5f}"
                                                             for e, t in zip(spec.working_points, meta['working_points'].values())))
    log(f"model: {spec.model_path(output_root)}  ({time.time() - t0:.0f} s)")
    return model, scores, data
