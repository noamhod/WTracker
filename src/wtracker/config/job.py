# WTracker - written by Noam Tal Hod (noam.hod@weizmann.ac.il)
"""Jobs, run catalogs and the resolved configuration of one run.

A *job* file (config/jobs/*.toml) says which layers make up the configuration, which run catalog to use,
which runs it covers by default, and may override any key:

    [job]
    name    = "eli_cosmics_2200MeV"
    layers  = ["../setups/eli_cosmics_dec2025.toml", "../profiles/eli_cosmics.toml", "../alignment/eli_2200MeV.toml"]
    catalog = "../runs/eli_cosmics_dec2025.toml"
    runs    = [53, 54, 55]

    [FIT]                    # optional overrides, any section
    fit_theta2_pMeV = 2200

The value of a key is taken from, in increasing priority: the layers (in order), the catalog-wide overrides, the
run's overrides in the catalog, the job's own tables, and the command line (--set SECTION.key=value).
"""
from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass, field
from pathlib import Path

from ..errors import ConfigError
from . import toml_io
from .resolve import build_map
from .schema import BY_PATH, REMOVED, RENAMED, SCHEMA
from .values import from_toml


# ----------------------------------------------------------------------------- run catalog
@dataclass
class RunEntry:
    run: int
    file: str
    first2process: int = 0
    nmax2process: int = 0
    description: str = ""
    overrides: dict = field(default_factory=dict)   # {section: {key: toml value}}


@dataclass
class Catalog:
    path: Path
    name: str
    facility: str
    runs: dict[int, RunEntry]
    overrides: dict = field(default_factory=dict)   # {section: {key: toml value}} for every run of the catalog

    @staticmethod
    def load(path) -> "Catalog":
        path = Path(path)
        d = toml_io.read(path)
        unknown = set(d) - {"catalog", "runs", "overrides"}
        if unknown:
            raise ConfigError(f"{path}: unknown tables {sorted(unknown)} (expected [catalog], [overrides.SECTION], [runs.N])")
        meta = d.get("catalog", {})
        data_dir, pattern = meta.get("data_dir", ""), meta.get("file_pattern", "")
        runs = {}
        for srun, e in d.get("runs", {}).items():
            run = int(srun)
            f = e.get("file") or (str(Path(data_dir) / pattern.format(run=run)) if pattern else None)
            if not f:
                raise ConfigError(f"{path}: run {run} has no file (and the catalog has no file_pattern)")
            unknown = set(e) - {"file", "first2process", "nmax2process", "description", "overrides"}
            if unknown:
                raise ConfigError(f"{path}: run {run}: unknown entries {sorted(unknown)}")
            runs[run] = RunEntry(run, f, int(e.get("first2process", 0)), int(e.get("nmax2process", 0)),
                                 e.get("description", ""), e.get("overrides", {}))
        return Catalog(path, meta.get("name", path.stem), meta.get("facility", ""), runs, d.get("overrides", {}))


# ----------------------------------------------------------------------------- job
@dataclass
class Job:
    path: Path
    name: str
    description: str
    layers: list[Path]
    catalog: Catalog | None
    runs: list[int]
    overrides: dict          # {section: {key: toml value}}
    inputs_from: list = field(default_factory=list)  # jobs whose run folders hold this job's noise scans / bad triggers
    # the alignment iterations adopted into this job (`wtracker align adopt --in-place`): 0 = its original alignment.
    # The fits and the combined pages of iteration N >= 1 go into iter<N>/ subfolders of its output (iter_dir)
    alignment_iteration: int = 0

    @staticmethod
    def load(path) -> "Job":
        path = Path(path).resolve()
        d = toml_io.read(path)
        meta = d.pop("job", None)
        if meta is None:
            raise ConfigError(f"{path}: not a job file (no [job] table)")
        unknown = set(meta) - {"name", "description", "layers", "catalog", "runs", "imported_from", "filled_keys", "filled_from",
                          "upgraded_keys", "inputs_from", "alignment_iteration"}
        if unknown:
            raise ConfigError(f"{path}: unknown entries in [job]: {sorted(unknown)}")
        layers = [(path.parent / p).resolve() for p in meta.get("layers", [])]
        for p in layers:
            if not p.exists():
                raise ConfigError(f"{path}: layer {p} does not exist")
        cat = Catalog.load((path.parent / meta["catalog"]).resolve()) if meta.get("catalog") else None
        inputs_from = meta.get("inputs_from", [])
        inputs_from = [inputs_from] if isinstance(inputs_from, str) else list(inputs_from)
        it = meta.get("alignment_iteration", 0)
        if not isinstance(it, int) or isinstance(it, bool) or it < 0:
            raise ConfigError(f"{path}: [job] alignment_iteration must be a whole number >= 0, not {it!r}")
        return Job(path, meta.get("name", path.stem), meta.get("description", ""), layers, cat,
                   [int(r) for r in meta.get("runs", [])], d, inputs_from, it)

    def default_run(self) -> int | None:
        """The run a job is shown for when none is given: its first run, else the first run of its catalog. (Without
        a run the catalog's overrides do not apply, and the E320 beam-quality keys, for example, live there.)"""
        if self.runs:
            return self.runs[0]
        return min(self.catalog.runs) if self.catalog and self.catalog.runs else None


# ----------------------------------------------------------------------------- merging
def _merge_into(merged: dict, sources: dict, tables: dict, origin: str, allow_run_keys: bool = False) -> None:
    for section, body in tables.items():
        if not isinstance(body, dict):
            raise ConfigError(f"{origin}: top-level key {section!r} outside a [SECTION] table")
        for name, value in body.items():
            key = BY_PATH.get(f"{section}.{name}")
            if key is None:
                new, gone = RENAMED.get(f"{section}.{name}"), REMOVED.get(f"{section}.{name}")
                raise ConfigError(f"{origin}: {section}.{name} is now {new}" if new else
                                  f"{origin}: {section}.{name} was removed: {gone}. Delete it from the file" if gone else
                                  f"{origin}: unknown key {section}.{name}")
            if key.layer == "run" and not allow_run_keys:
                raise ConfigError(f"{origin}: {section}.{name} is per run: put it in the run catalog (or use --input/--first/--nmax)")
            merged[key.path] = value
            sources[key.path] = origin


def parse_set(items) -> dict:
    """--set SECTION.key=value (value in TOML syntax) -> {section: {key: value}}."""
    out: dict = {}
    for it in items or []:
        if "=" not in it or "." not in it.split("=", 1)[0]:
            raise ConfigError(f"--set expects SECTION.key=value, got {it!r}")
        lhs, rhs = it.split("=", 1)
        section, name = lhs.strip().split(".", 1)
        try:
            value = toml_io.loads(f"v = {rhs.strip()}")["v"]
        except Exception:
            value = rhs.strip()  # a bare word is a string
        out.setdefault(section, {})[name] = value
    return out


class Config(Mapping):
    """The resolved configuration of one run: a read-only mapping key -> value (the old cfg map),
    plus where each key came from."""

    def __init__(self, cmap: dict, sources: dict, job: Job | None = None, run: int | None = None, warnings=(),
                 values: dict | None = None):
        self._map = cmap
        self.sources = sources
        self.values = values or {}  # key name -> typed value, before the map is derived (e.g. degrees, not radians)
        self.job = job
        self.run = run
        self.warnings = list(warnings)

    def __getitem__(self, k):
        return self._map[k]

    def __iter__(self):
        return iter(self._map)

    def __len__(self):
        return len(self._map)

    @property
    def map(self) -> dict:
        """The plain dict, for code ported from tracker_lib that reads config.Config().map."""
        return self._map

    def __repr__(self):
        return f"Config(job={self.job.name if self.job else None!r}, run={self.run}, {len(self)} keys)"


def resolve(layers: list, run_entry: RunEntry | None = None, job_overrides: dict | None = None, cli_overrides: dict | None = None,
            data_root: Path | None = None, inputfile: str | None = None, first: int | None = None, nmax: int | None = None,
            job: Job | None = None, quiet: bool = True, catalog_overrides: dict | None = None) -> Config:
    """layers: list of (origin, {section: {key: toml value}}).
    Priority: layers < catalog_overrides < run_entry.overrides < job_overrides < cli_overrides."""
    merged: dict = {}
    sources: dict = {}
    for origin, tables in layers:
        _merge_into(merged, sources, tables, origin)
    if catalog_overrides:
        _merge_into(merged, sources, catalog_overrides, f"catalog {job.catalog.path if job and job.catalog else ''}")
    if run_entry is not None:
        _merge_into(merged, sources, run_entry.overrides, f"catalog run {run_entry.run}")
    if job_overrides:
        _merge_into(merged, sources, job_overrides, f"job {job.path if job else ''}")
    if cli_overrides:
        _merge_into(merged, sources, cli_overrides, "--set", allow_run_keys=True)
    # the per-run values: explicit arguments > --set > the catalog entry
    cli_run = (cli_overrides or {}).get("RUN", {})
    inputfile = inputfile if inputfile is not None else cli_run.get("inputfile")
    first = first if first is not None else cli_run.get("first2process")
    nmax = nmax if nmax is not None else cli_run.get("nmax2process")
    f = inputfile if inputfile is not None else (run_entry.file if run_entry else merged.get("RUN.inputfile"))
    if f is not None and data_root is not None and not Path(f).expanduser().is_absolute():
        f = str(Path(data_root) / f)
    merged["RUN.inputfile"] = f
    merged["RUN.first2process"] = first if first is not None else (run_entry.first2process if run_entry else merged.get("RUN.first2process", 0))
    merged["RUN.nmax2process"] = nmax if nmax is not None else (run_entry.nmax2process if run_entry else merged.get("RUN.nmax2process", 0))
    # types, defaults, required keys
    values: dict = {}
    missing = []
    for key in SCHEMA:
        if key.path in merged:
            values[key.name] = from_toml(key, merged[key.path])
        elif key.required:
            if key.name == "inputfile":
                values[key.name] = None
            else:
                missing.append(key.path)
        else:
            values[key.name] = key.default
            sources.setdefault(key.path, "default")
    if missing:
        raise ConfigError(f"missing required keys: {', '.join(missing)}")
    warnings: list = []
    from .facilities import config_dir_of, find
    fac = find(values["facility"], config_dir_of(job.path) if job is not None and job.path else None)
    cmap = build_map(values, warn=warnings.append, fac=fac)
    if cmap["cut_bdt"] and job is not None:
        _check_bdt_job(cmap["cut_bdt_model"], job)
    if not quiet:
        for w in warnings:
            print(w)
    return Config(cmap, sources, job, run_entry.run if run_entry else None, warnings, values)


def _check_bdt_job(model: str, job: Job) -> None:
    """CUTS.cut_bdt: the job must be one the BDT applies to (applies_to of its spec in config/bdt/). A model given as a
    model.pkl path is checked when the analysis loads it."""
    import fnmatch
    if model.endswith(".pkl"):
        return
    spec = Path(job.path).resolve().parent.parent / "bdt" / f"{model}.toml"
    if not spec.exists():
        raise ConfigError(f"cut_bdt_model = {model!r}: there is no BDT spec {spec}")
    applies = toml_io.read(spec).get("bdt", {}).get("applies_to", [])
    if not any(fnmatch.fnmatchcase(job.name, pat) for pat in applies):
        raise ConfigError(f"cut_bdt: the BDT {model} applies only to the jobs {', '.join(applies)}, not to {job.name}")


def load(job_path, run: int | None = None, set_items=None, data_root=None, inputfile=None, first=None, nmax=None,
         quiet: bool = True) -> Config:
    """The configuration of one run of a job (run=None: the job without a run, e.g. to inspect it)."""
    job = Job.load(job_path)
    if data_root is None:
        from ..settings import Settings
        data_root = Settings.load().data_root
    entry = None
    if run is not None:
        if job.catalog is None or run not in job.catalog.runs:
            if inputfile is None:
                raise ConfigError(f"run {run} is not in the catalog of job {job.name}")
        else:
            entry = job.catalog.runs[run]
    layers = [(str(p), toml_io.read(p)) for p in job.layers]
    return resolve(layers, entry, job.overrides, parse_set(set_items), data_root, inputfile, first, nmax, job, quiet,
                   job.catalog.overrides if (job.catalog and entry is not None) else None)
