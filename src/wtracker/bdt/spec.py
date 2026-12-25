# WTracker - written by Noam Tal Hod (noam.hod@weizmann.ac.il)
"""A BDT specification: ``config/bdt/<name>.toml``.

It names the samples (a job and runs each, with a role), the input variables, the base selection of the tracks, the
folds and the working points. Everything `wtracker bdt` writes goes to ``<output_root>/bdt/<name>/``.

Roles:
    signal          training signal (data)
    background      training background (data)
    test            independent data, never trained on (e.g. a beam-off run)
    mc_signal       MC used ONLY to measure the signal efficiency: its particles of population mc_core_population
                    crossing all planes are the signal truth (the working points are set on them, wp_reference)
    mc_background   MC background, for validation only
"""
from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path

from ..config import toml_io
from ..errors import ConfigError

ROLES = ("signal", "background", "test", "mc_signal", "mc_background")
DATA_ROLES = ("signal", "background", "test")

# HistGradientBoostingClassifier settings of studies/darkcurrent/bdt.py
DEFAULT_MODEL = dict(max_iter=400, learning_rate=0.05, max_leaf_nodes=15, min_samples_leaf=25, l2_regularization=1.0,
                     early_stopping=True, validation_fraction=0.15, n_iter_no_change=30, random_state=0)

TOP = {"name", "description", "applies_to", "inputs", "nfold", "working_points", "wp_reference", "chi2dof_after",
       "mc_core_population", "fom_rates", "base", "model", "closure"}


@dataclass(frozen=True)
class Sample:
    label: str
    role: str
    job: str
    runs: tuple
    views: dict = field(default_factory=dict)   # {label: [runs]}: parts of the sample reported on their own
    like: str = ""                              # an MC sample: the data sample it models (the plots share its colour)

    @property
    def is_mc(self) -> bool:
        return self.role.startswith("mc_")


@dataclass
class Spec:
    path: Path
    name: str
    description: str
    applies_to: list
    inputs: list
    nfold: int
    working_points: list
    wp_reference: str
    chi2dof_after: float
    mc_core_population: int
    fom_rates: list
    base: dict
    model: dict
    closure: dict | None
    samples: list

    @staticmethod
    def load(name_or_path, config_dir: Path | None = None) -> "Spec":
        from ..settings import REPO
        p = Path(name_or_path)
        if not p.suffix:
            p = (config_dir or REPO / "config") / "bdt" / f"{name_or_path}.toml"
        if not p.exists():
            raise ConfigError(f"no BDT spec {p}")
        d = toml_io.read(p)
        b = d.get("bdt")
        if b is None:
            raise ConfigError(f"{p}: no [bdt] table")
        unknown = set(b) - TOP
        if unknown:
            raise ConfigError(f"{p}: unknown entries in [bdt]: {sorted(unknown)}")
        from .features import INPUTS
        inputs = list(b.get("inputs", ["xD", "yD", "thx", "thy", "x0", "y0"]))
        bad = [i for i in inputs if i not in INPUTS]
        if bad:
            raise ConfigError(f"{p}: unknown inputs {bad} (known: {', '.join(INPUTS)})")
        samples = []
        for s in d.get("sample", []):
            extra = set(s) - {"label", "role", "job", "runs", "views", "like"}
            if extra or not {"label", "role", "job", "runs"} <= set(s):
                raise ConfigError(f"{p}: a [[sample]] needs label, role, job, runs (and may have views, like); "
                                  f"got {sorted(s)}")
            if s["role"] not in ROLES:
                raise ConfigError(f"{p}: sample {s['label']}: role must be one of {ROLES}")
            views = {k: tuple(int(r) for r in v) for k, v in s.get("views", {}).items()}
            for k, v in views.items():
                if not set(v) <= set(s["runs"]):
                    raise ConfigError(f"{p}: sample {s['label']}: view {k} has runs outside the sample")
            samples.append(Sample(s["label"], s["role"], s["job"], tuple(int(r) for r in s["runs"]), views,
                                  s.get("like", "")))
        labels = [s.label for s in samples]
        if len(set(labels)) != len(labels):
            raise ConfigError(f"{p}: the sample labels must differ")
        for s in samples:
            if s.like and (s.like not in labels or next(x for x in samples if x.label == s.like).is_mc):
                raise ConfigError(f"{p}: sample {s.label}: like = {s.like!r} is not a data sample of this spec")
        for role in ("signal", "background"):
            if not any(s.role == role for s in samples):
                raise ConfigError(f"{p}: no {role} sample")
        wp_ref = b.get("wp_reference", "mc_signal" if any(s.role == "mc_signal" for s in samples) else "signal")
        if wp_ref not in ("mc_signal", "signal"):
            raise ConfigError(f"{p}: wp_reference must be mc_signal or signal")
        if wp_ref == "mc_signal" and not any(s.role == "mc_signal" for s in samples):
            raise ConfigError(f"{p}: wp_reference = mc_signal needs an mc_signal sample")
        wps = [float(x) for x in b.get("working_points", [0.95, 0.90, 0.75, 0.50, 0.20, 0.15, 0.10, 0.05])]
        if not all(0 < x <= 1 for x in wps):
            raise ConfigError(f"{p}: working points must be in (0, 1]")
        base = {"cut_chi2dof": [-1.0, 1e30], "cut_maxcls": 4.0}
        base.update(b.get("base", {}))
        if set(base) - {"cut_chi2dof", "cut_maxcls"}:
            raise ConfigError(f"{p}: [bdt.base] takes cut_chi2dof and cut_maxcls")
        model = dict(DEFAULT_MODEL)
        model.update(b.get("model", {}))
        closure = b.get("closure")
        if closure is not None:
            for lab in [closure["data"]] + list(closure["mc"]):
                if lab not in labels:
                    raise ConfigError(f"{p}: [bdt.closure] names an unknown sample {lab!r}")
        return Spec(p, b.get("name", p.stem), b.get("description", ""), list(b.get("applies_to", [])), inputs,
                    int(b.get("nfold", 5)), wps, wp_ref, float(b.get("chi2dof_after", 3.0)),
                    int(b.get("mc_core_population", 0)), [float(x) for x in b.get("fom_rates", [0.10, 0.05, 0.02, 0.01])],
                    base, model, closure, samples)

    def job_file(self, job: str) -> str:
        """A sample's job: a path, or the name of a job in the jobs/ folder next to this spec's bdt/ folder."""
        p = Path(job)
        if p.suffix == ".toml" or "/" in job:
            return job
        return str(self.path.resolve().parent.parent / "jobs" / f"{job}.toml")

    def of_role(self, *roles) -> list:
        return [s for s in self.samples if s.role in roles]

    def outdir(self, output_root) -> Path:
        return Path(output_root) / "bdt" / self.name

    def model_path(self, output_root) -> Path:
        return self.outdir(output_root) / "model.pkl"
