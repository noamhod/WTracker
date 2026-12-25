# WTracker - written by Noam Tal Hod (noam.hod@weizmann.ac.il)
"""The folded BDT: one gradient-boosted classifier per fold, folds by trigger number.

Model k is trained on the tracks whose trigger % nfold != k. EVERY track is scored by exactly one model, the one
of its own fold: the training tracks are so scored out-of-fold (by a model that never saw their trigger), and any
other sample gets the same single score scale (the mean of the fold models has another scale; see
studies/darkcurrent/bdt_final.py). The score is the probability of BACKGROUND: the cut keeps score <= threshold.

The model file also holds the working points (the efficiency curve they come from, so any efficiency maps to a
threshold), which jobs it may be applied to (applies_to: job-name patterns) and the reconstruction settings it was
trained with (RECO_KEYS): the analysis refuses a job whose settings differ, e.g. another Hough binning, since the
seeding sculpts the track sample differently at every binning.
"""
from __future__ import annotations

import fnmatch
import math
import pickle
import time
from pathlib import Path

import numpy as np

from ..errors import ConfigError, WTrackerError

FORMAT = 1


def reco_settings(cfg) -> dict:
    """The settings a model is tied to: the seeding (SEED, the Hough binning above all), the geometry and alignment
    (TRANSFORMATIONS, GLOBALIGNMENT, the per-chip misalignment), the chips, the fit method and the hit errors of the
    fit (CLUSTER.use_const/large_clserr_for_algnmnt, which change the fitted tracks and their chi2/dof)."""
    from ..config.schema import SCHEMA
    names = [k.name for k in SCHEMA if k.section in ("SEED", "TRANSFORMATIONS", "GLOBALIGNMENT")]
    names += ["misalignment", "detectors", "fit_method", "use_const_clserr_for_algnmnt", "use_large_clserr_for_algnmnt"]
    return {n: _plain(cfg[n]) for n in names if n in cfg}


def _plain(v):
    if isinstance(v, dict):
        return {str(k): _plain(x) for k, x in v.items()}
    if isinstance(v, (list, tuple, np.ndarray)):
        return [_plain(x) for x in v]
    if isinstance(v, (np.floating, float)):
        return float(v)
    if isinstance(v, (np.integer, int)) and not isinstance(v, bool):
        return int(v)
    return v


def diff_settings(a: dict, b: dict) -> list:
    """The keys whose values differ (floats to 1e-9 relative)."""
    def same(x, y):
        if isinstance(x, float) or isinstance(y, float):
            try:
                return math.isclose(float(x), float(y), rel_tol=1e-9, abs_tol=1e-12)
            except (TypeError, ValueError):
                return False
        if isinstance(x, list) and isinstance(y, list):
            return len(x) == len(y) and all(same(p, q) for p, q in zip(x, y))
        if isinstance(x, dict) and isinstance(y, dict):
            return x.keys() == y.keys() and all(same(x[k], y[k]) for k in x)
        return x == y
    return sorted(k for k in set(a) | set(b) if not same(a.get(k), b.get(k)))


def sklearn_model(params: dict):
    from sklearn.ensemble import HistGradientBoostingClassifier
    return HistGradientBoostingClassifier(**params)


class FoldedBDT:
    def __init__(self, models: list, inputs: list, nfold: int, meta: dict):
        self.models, self.inputs, self.nfold, self.meta = models, list(inputs), nfold, meta

    # ---------------------------------------------------------------------------------------------- training
    @staticmethod
    def fit(Xs, Gs, Xb, Gb, inputs, nfold: int, params: dict, use=None):
        """Train signal rows (use: a mask of them) against background rows. Returns the model and the scores of
        both samples (every row by the model of its fold: out-of-fold for these training rows)."""
        Gs, Gb = np.asarray(Gs), np.asarray(Gb)
        use = np.ones(len(Xs), bool) if use is None else np.asarray(use, bool)
        ss, sb, models = np.zeros(len(Xs)), np.zeros(len(Xb)), []
        for k in range(nfold):
            a, b = (Gs % nfold != k) & use, Gb % nfold != k
            if a.sum() == 0 or b.sum() == 0:
                raise WTrackerError(f"fold {k} has no training signal or background: too few tracks")
            X = np.vstack([Xs[a], Xb[b]])
            y = np.r_[np.zeros(a.sum()), np.ones(b.sum())]
            m = sklearn_model(params).fit(X, y, sample_weight=np.where(y == 1, a.sum() / b.sum(), 1.0))
            models.append(m)
            t = Gs % nfold == k
            if t.any():
                ss[t] = m.predict_proba(Xs[t])[:, 1]
            if (~b).any():
                sb[~b] = m.predict_proba(Xb[~b])[:, 1]
        return FoldedBDT(models, inputs, nfold, {}), ss, sb

    # ---------------------------------------------------------------------------------------------- scoring
    def score(self, X, G) -> np.ndarray:
        """The score of every row by the model of its trigger's fold."""
        X, G = np.asarray(X, float), np.asarray(G)
        s = np.zeros(len(X))
        for k in range(self.nfold):
            m = G % self.nfold == k
            if m.any():
                s[m] = self.models[k].predict_proba(X[m])[:, 1]
        return s

    def score_one(self, x, trigger: int) -> float:
        return float(self.models[int(trigger) % self.nfold].predict_proba(np.asarray([x], float))[0, 1])

    # ---------------------------------------------------------------------------------------------- working points
    @staticmethod
    def threshold_from_curve(curve, eff: float) -> float:
        """The loosest cut keeping at most `eff` of the pool: curve = the sorted scores of the reference pool (one
        per signal particle, its best track; or one per signal track)."""
        n = len(curve)
        if n == 0:
            raise WTrackerError("the working-point curve is empty")
        return float(curve[min(max(int(math.floor(eff * n)) - 1, 0), n - 1)])

    def threshold(self, eff: float) -> float:
        return self.threshold_from_curve(self.meta["curve"], eff)

    # ---------------------------------------------------------------------------------------------- the cut
    def check(self, cfg, job_name: str):
        """Refuse a job this model was not made for (applies_to) or whose reconstruction differs."""
        pats = self.meta.get("applies_to") or []
        if pats and not any(fnmatch.fnmatch(job_name, p) for p in pats):
            raise ConfigError(f"the BDT {self.meta['name']} applies only to the jobs {', '.join(pats)}, "
                              f"not to {job_name}")
        d = diff_settings(self.meta["reco"], reco_settings(cfg))
        if d:
            show = ", ".join(f"{k} (model {_short(self.meta['reco'].get(k))}, job {_short(_plain(cfg[k]) if k in cfg else None)})"
                             for k in d[:4])
            raise ConfigError(f"the BDT {self.meta['name']} was trained with other reconstruction settings than "
                              f"{job_name} run {cfg.run}: {show}{' ...' if len(d) > 4 else ''}. Train one for this "
                              "job's settings (a spec in config/bdt/ and `wtracker bdt train`)")

    # ---------------------------------------------------------------------------------------------- files
    def save(self, path: Path):
        import sklearn
        path.parent.mkdir(parents=True, exist_ok=True)
        self.meta.setdefault("written", time.strftime("%Y-%m-%d %H:%M:%S"))
        self.meta["sklearn"] = sklearn.__version__
        with open(path, "wb") as f:
            pickle.dump({"format": FORMAT, "models": self.models, "inputs": self.inputs, "nfold": self.nfold,
                         "meta": self.meta}, f, protocol=pickle.HIGHEST_PROTOCOL)

    @staticmethod
    def load(path) -> "FoldedBDT":
        path = Path(path)
        if not path.exists():
            raise WTrackerError(f"no BDT model {path}: run `wtracker bdt train` first")
        with open(path, "rb") as f:
            d = pickle.load(f)
        if d.get("format") != FORMAT:
            raise WTrackerError(f"{path}: unknown model format {d.get('format')}")
        import sklearn
        if d["meta"].get("sklearn") != sklearn.__version__:
            print(f"WARNING: {path} was written with scikit-learn {d['meta'].get('sklearn')}, this is "
                  f"{sklearn.__version__}: retrain if the scores look wrong")
        return FoldedBDT(d["models"], d["inputs"], d["nfold"], d["meta"])


def _short(v, n=60):
    s = str(v)
    return s if len(s) <= n else s[:n] + "..."


def resolve_model_path(name_or_path: str, output_root) -> Path:
    """cut_bdt_model: a spec name (-> <output_root>/bdt/<name>/model.pkl) or a path."""
    p = Path(name_or_path).expanduser()
    if p.suffix == ".pkl":
        return p
    return Path(output_root) / "bdt" / name_or_path / "model.pkl"
