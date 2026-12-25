# WTracker - written by Noam Tal Hod (noam.hod@weizmann.ac.il)
"""A brand new job, block by block (the "New job" form of `wtracker web`).

A job is made of three layers (setup, profile, alignment) and a run catalog. A layer is either shared (an existing
file, used as it is) or new: config/<folder>/<job name>.toml, written section by section. Each (layer, section) is a
block. A block is mandatory when the section has a required key of that layer; its values are copied from an
existing file of that layer that has the section, or are the schema defaults (only for a block without required
keys), or zero (the alignment blocks: not aligned yet), or left to the run catalog when its overrides set that
section (the E320 beam-quality windows). An optional block may be left out. The catalog is shared or new (data_dir,
file_pattern, the run numbers, and optionally the catalog-wide overrides of an existing catalog).

Nothing is written unless the new job resolves for each of its runs (checked in a copy of the config folder), and no
existing file is ever overwritten.
"""
from __future__ import annotations

import re
import textwrap
import shutil
import tempfile
import time
import tomllib
from pathlib import Path

from ..errors import ConfigError
from . import allkeys, runspec, toml_io
from .resolve import centre
from .schema import BY_PATH, REQUIRED, SCHEMA, SECTIONS

LAYERS = ("setup", "profile", "alignment")
FOLDER = {"setup": "setups", "profile": "profiles", "alignment": "alignment"}
DEFAULTS, ZEROS, CATALOG = "@defaults", "@zeros", "@catalog"
NAME = re.compile(r"[A-Za-z0-9][A-Za-z0-9_.-]*$")
# a block a facility cannot do without, although the schema lets other jobs leave it out
NEEDED_BY = {("setup", "DIPOLE"): "E320 needs it (the spectrometer dipole)",
             ("profile", "BEAMQUALITY"): "the E320 beam-quality step needs it (or the catalog's overrides)",
             ("profile", "NOISE"): "needed when the noise mask is applied (RUN.skipmasking = false)"}


def _keys(layer: str, section: str) -> list:
    return [k for k in SCHEMA if k.section == section and k.layer == layer]


def blocks(layer: str) -> list[dict]:
    """The blocks of a layer in schema order: {section, mandatory, keys, defaults (possible), zeros (possible)}."""
    out = []
    for sec in SECTIONS:
        ks = _keys(layer, sec)
        if not ks:
            continue
        out.append({"section": sec, "mandatory": any(k.default is REQUIRED for k in ks),
                    "keys": [k.name for k in ks],
                    "defaults": all(k.default is not REQUIRED for k in ks) and any(k.default is not None for k in ks),
                    "zeros": layer == "alignment", "note": NEEDED_BY.get((layer, sec), "")})
    return out


def _read(path: Path) -> dict:
    return tomllib.loads(path.read_text())


def options(config_dir: Path) -> dict:
    """What the form offers: per layer its files and blocks (with the files that have each block), the catalogs,
    and per job the files it uses (to start from)."""
    config_dir = Path(config_dir)
    layers = {}
    for layer in LAYERS:
        files = {p.stem: _read(p) for p in sorted((config_dir / FOLDER[layer]).glob("*.toml"))}
        bl = blocks(layer)
        for b in bl:
            b["files"] = [f for f, d in files.items() if isinstance(d.get(b["section"]), dict)]
        layers[layer] = {"files": list(files), "blocks": bl}
    catalogs = []
    for p in sorted((config_dir / "runs").glob("*.toml")):
        meta = _read(p).get("catalog", {})
        d = _read(p)
        data_dir, pattern = meta.get("data_dir", ""), meta.get("file_pattern", "")
        first = next(((int(r), e.get("file")) for r, e in d.get("runs", {}).items() if e.get("file")), None)
        if first and not data_dir:   # a guess for a new catalog: the folder of the first run's file
            data_dir = str(Path(first[1]).parent)
        if first and not pattern and str(first[0]) in Path(first[1]).name:   # and its name with {run}
            pattern = Path(first[1]).name.replace(str(first[0]), "{run}", 1)
        catalogs.append({"name": p.stem, "facility": meta.get("facility", ""), "data_dir": data_dir,
                         "file_pattern": pattern, "runs": sorted(int(r) for r in d.get("runs", {})),
                         "override_sections": sorted(d.get("overrides", {}))})
    jobs = []
    for p in sorted((config_dir / "jobs").glob("*.toml")):
        meta = _read(p).get("job", {})
        uses = {"name": p.stem, "runs": meta.get("runs", [])}
        for lp in meta.get("layers", []):
            lp = (p.parent / lp).resolve()
            for layer in LAYERS:
                if lp.parent.name == FOLDER[layer] and layer not in uses:
                    uses[layer] = lp.stem
        if meta.get("catalog"):
            uses["catalog"] = (p.parent / meta["catalog"]).resolve().stem
        jobs.append(uses)
    return {"layers": layers, "catalogs": catalogs, "jobs": jobs}


def _check_name(config_dir: Path, name: str, spec: dict) -> None:
    if not name or not NAME.match(name) or name.endswith(".toml"):
        raise ConfigError(f"bad job name {name!r}: letters, digits, _ . - (e.g. eli_beam_mar2027)")
    taken = [config_dir / "jobs" / f"{name}.toml"]
    taken += [config_dir / FOLDER[ly] / f"{name}.toml" for ly in LAYERS if "share" not in spec["layers"][ly]]
    if "new" in spec["catalog"]:
        taken.append(config_dir / "runs" / f"{name}.toml")
    for p in taken:
        if p.exists():
            raise ConfigError(f"{p.parent.name}/{p.name} exists: choose another name (existing files are never overwritten)")


MISALIGNMENT_PARS = ("dx", "dy", "dz", "theta", "tiltx", "tilty")


def _zeros(section: str, det: dict) -> dict:
    """No alignment assumed: every constant 0 (all six per chip, the stave moves); the stave pivots (which then do
    nothing) at the stave centres, so that a move entered later turns about the stave."""
    if section == "GLOBALIGNMENT":
        return {k.name: 0.0 for k in _keys("alignment", section)}
    if section != "ALIGNMENT":
        raise ConfigError(f"[{section}] cannot be zero")
    dets = list(det.get("detectors", []))
    if not dets:
        raise ConfigError("[ALIGNMENT] all zero needs the setup's chips: choose the setup's [DETECTOR] first")
    staves = [int(x) for x in det.get("staves", [])]
    pivots = {}
    for stv in staves:
        pts = [det["rdetectors"][d] for d in dets if int(det["det2stvchp"][d][0]) == stv]
        if pts:
            pivots[str(stv)] = centre(pts)
    out = {"misalignment": {d: {p: 0.0 for p in MISALIGNMENT_PARS} for d in dets}, "stavepivot": pivots}
    for k in ("deltax", "deltay", "deltaz", "deltathetax", "deltathetay", "deltathetaz"):
        out[k] = {str(stv): 0.0 for stv in staves}
    return out


def _layer_tables(config_dir: Path, layer: str, chosen: dict, det: dict, cat_sections: set) -> tuple[dict, list[str]]:
    """{section: table} of a new layer and the provenance lines of its header."""
    tables, prov = {}, []
    for b in blocks(layer):
        sec, src = b["section"], chosen.get(b["section"])
        if not src:
            if b["mandatory"]:
                raise ConfigError(f"{layer} [{sec}] is needed: choose where its values come from")
            continue
        if src == CATALOG:
            if sec not in cat_sections:
                raise ConfigError(f"{layer} [{sec}]: the run catalog has no [overrides.{sec}] to take it from")
            prov.append(f"[{sec}] not here: the run catalog's [overrides.{sec}] sets it")
            continue
        if src == DEFAULTS:
            if not b["defaults"]:
                raise ConfigError(f"{layer} [{sec}] has required keys: it cannot take the schema defaults")
            body = {k.name: toml_io_value(k.default) for k in _keys(layer, sec) if k.default is not None}
            prov.append(f"[{sec}] the schema defaults")
        elif src == ZEROS:
            if layer != "alignment":
                raise ConfigError(f"{layer} [{sec}]: only the alignment blocks can be zero")
            body = _zeros(sec, det)
            prov.append(f"[{sec}] all zero (no alignment assumed)"
                        + (": every chip and stave constant 0, the stave pivots at the stave centres" if sec == "ALIGNMENT" else ""))
        else:
            p = config_dir / FOLDER[layer] / f"{src}.toml"
            if not p.is_file():
                raise ConfigError(f"no {FOLDER[layer]}/{src}.toml")
            body = _read(p).get(sec)
            if not isinstance(body, dict):
                raise ConfigError(f"{FOLDER[layer]}/{src}.toml has no [{sec}]")
            prov.append(f"[{sec}] from {FOLDER[layer]}/{src}.toml")
        if body:
            tables[sec] = body
    return tables, prov


def toml_io_value(v):
    """A schema default as a TOML value (tuples become lists)."""
    if isinstance(v, tuple):
        return [toml_io_value(x) for x in v]
    if isinstance(v, dict):
        return {str(k): toml_io_value(x) for k, x in v.items()}
    return v


def _subtables(tables: dict) -> set:
    return {(s, k) for s, body in tables.items() for k, v in body.items()
            if isinstance(v, dict) and f"{s}.{k}" in BY_PATH and BY_PATH[f"{s}.{k}"].type.startswith("map[")}


def _docs(tables: dict) -> dict:
    return {(s, k): BY_PATH[f"{s}.{k}"].doc for s, body in tables.items() for k in body if f"{s}.{k}" in BY_PATH}


def build(config_dir: Path, spec: dict) -> dict[str, str]:
    """The files of the new job: {path relative to the config folder: text}. Raises ConfigError for a bad spec."""
    config_dir = Path(config_dir)
    name = (spec.get("name") or "").strip()
    for ly in LAYERS:
        if ly not in spec.get("layers", {}):
            raise ConfigError(f"no choice for the {ly} layer")
    if "share" not in spec.get("catalog", {}) and "new" not in spec.get("catalog", {}):
        raise ConfigError("no choice for the run catalog")
    _check_name(config_dir, name, spec)
    stamp = time.strftime("%Y-%m-%d %H:%M")
    cat = spec["catalog"]
    if "share" in cat:
        cp = config_dir / "runs" / f"{cat['share']}.toml"
        if not cp.is_file():
            raise ConfigError(f"no runs/{cat['share']}.toml")
        overrides = _read(cp).get("overrides", {})
    else:
        src = (cat["new"].get("overrides_from") or "").strip()
        if src and not (config_dir / "runs" / f"{src}.toml").is_file():
            raise ConfigError(f"no runs/{src}.toml")
        overrides = _read(config_dir / "runs" / f"{src}.toml").get("overrides", {}) if src else {}
    files, layer_paths = {}, []
    facility, det = None, {}
    for ly in LAYERS:
        choice = spec["layers"][ly]
        if "share" in choice:
            p = config_dir / FOLDER[ly] / f"{choice['share']}.toml"
            if not p.is_file():
                raise ConfigError(f"no {FOLDER[ly]}/{choice['share']}.toml")
            tables = _read(p)
            layer_paths.append(f"../{FOLDER[ly]}/{p.name}")
        else:
            tables, prov = _layer_tables(config_dir, ly, choice.get("blocks", {}), det, set(overrides))
            header = "\n".join([f"{ly} {name}", f"made by `wtracker web` (new job) on {stamp}, block by block:"]
                               + [f"  {x}" for x in prov] + [f"layer: {ly}  (keys documented in docs/configuration.md)"])
            rel = f"{FOLDER[ly]}/{name}.toml"
            files[rel] = toml_io.dumps(tables, docs=_docs(tables), header=header, subtable_keys=_subtables(tables))
            layer_paths.append(f"../{rel}")
        if ly == "setup":
            facility = tables.get("RUN", {}).get("facility")
            det = dict(tables.get("DETECTOR", {}))
    if "share" in cat:
        known = sorted(int(r) for r in _read(cp).get("runs", {}))
        text = (cat.get("runs") or "").strip()
        runs = [] if not text else known if text.lower() == "all" else _runs(text)
        missing = [r for r in runs if r not in known]
        if missing:
            raise ConfigError(f"runs/{cp.name} has no run {runspec.compact(missing)}")
        catalog = f"../runs/{cp.name}"
    else:
        new = cat["new"]
        data_dir, pattern = (new.get("data_dir") or "").strip(), (new.get("file_pattern") or "").strip()
        runs = _runs(new["runs"]) if (new.get("runs") or "").strip() else []
        if runs and not pattern:
            raise ConfigError("to list runs in a new catalog give its file pattern (e.g. tree_Run{run}.root), or "
                              "leave the runs empty and add them later in the Runs panel")
        if pattern and "{run}" not in pattern:
            raise ConfigError("the file pattern needs {run}, e.g. tree_Run{run}.root")
        meta = {"name": name, "facility": facility or ""}
        if data_dir:
            meta["data_dir"] = data_dir
        if pattern:
            meta["file_pattern"] = pattern
        lines = [f"# run catalog {name}", f"# made by `wtracker web` (new job) on {stamp}"
                 + (f"; the catalog-wide overrides copied from runs/{src}.toml" if overrides else ""), "", "[catalog]"]
        lines += [f"{k} = {toml_io.value(v)}" for k, v in meta.items()]
        for sec, body in overrides.items():   # for every run of the catalog, unless a run says otherwise
            lines += ["", f"[overrides.{sec}]"]
            for k, v in body.items():
                doc = BY_PATH[f"{sec}.{k}"].doc if f"{sec}.{k}" in BY_PATH else ""
                lines += [f"# {ln}" for ln in textwrap.wrap(doc, 110)] + [f"{k} = {toml_io.value(v)}"]
        for r in runs:
            lines += ["", f"[runs.{r}]", "first2process = 0", "nmax2process = 0",   # as `runs add` writes them
                      f"description = {toml_io.value(f'run {r}, added {stamp}')}"]
        files[f"runs/{name}.toml"] = "\n".join(lines) + "\n"
        catalog = f"../runs/{name}.toml"
    job = {"name": name, "description": (spec.get("description") or "").strip() or f"new job, made on {stamp}",
           "layers": layer_paths, "catalog": catalog, "runs": runs}
    header = (f"job {name}\nmade by `wtracker web` (new job) on {stamp}\n"
              "run with: wtracker <command> <this file> [--run 1,2,4-8 | --run all]")
    files[f"jobs/{name}.toml"] = toml_io.dumps({"job": job}, header=header)
    return files


def _runs(text: str) -> list[int]:
    try:
        runs = runspec.parse(text, allow_all=False)
    except ValueError as e:
        raise ConfigError(str(e)) from e
    return list(dict.fromkeys(runs))


def check(config_dir: Path, files: dict[str, str]) -> None:
    """The new job resolves for each of its runs (without runs: as a job without a run), in a copy of the config
    folder. Raises ConfigError naming the run."""
    from .job import Job, load
    with tempfile.TemporaryDirectory(prefix="wtracker_newjob_") as tmp:
        cdir = Path(tmp) / "config"
        shutil.copytree(config_dir, cdir, ignore=shutil.ignore_patterns(".backup", "keys.toml"))
        for rel, text in files.items():
            (cdir / rel).write_text(text)
        jp = next(cdir / rel for rel in files if rel.startswith("jobs/"))
        job = Job.load(jp)
        for run in job.runs or [None]:
            try:
                load(jp, run=run)
            except Exception as e:
                raise ConfigError(("the new job does not resolve" + (f" for run {run}" if run is not None else "")
                                   + f", nothing written: {e}")) from e


def create(config_dir: Path, spec: dict, log=print) -> Path:
    """Build, check, then write the files (refusing any that exists). Returns the job file."""
    config_dir = Path(config_dir)
    files = build(config_dir, spec)
    check(config_dir, files)
    for rel in files:
        if (config_dir / rel).exists():
            raise ConfigError(f"{rel} exists: nothing written")
    for rel, text in files.items():
        (config_dir / rel).write_text(text)
        log(f"wrote {rel}")
    allkeys.refresh(config_dir, log)
    return config_dir / f"jobs/{spec['name'].strip()}.toml"
