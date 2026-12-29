# WTracker - written by Noam Tal Hod (noam.hod@weizmann.ac.il)
"""The web configuration editor's backend (`wtracker web`): plain functions on the config files, so they can be tested
without a server.

What the editor writes: job files (config/jobs/*.toml), only their [SECTION] tables (the job overrides, above the
layers and the catalog) and their run list; new runs at the end of a run catalog, and runs taken out of it
(config/runs/, runs_edit.py); and the job's own alignment layer. It never writes a shared layer and never changes a
catalog entry:
  * setup and profile layers are shared by many jobs: a change for one job belongs in that job;
  * alignment keys stay in an alignment layer (so that `wtracker align adopt` can replace it later). An edited alignment
    constant goes into the job's own alignment file: one the editor made for this job and no other job uses, rewritten
    in place (backed up); otherwise a new file alignment/<job>.toml (the current layer with the changes) that the job
    then uses. A shared or fitted alignment file is never changed;
  * per-run keys (input file, event range) belong in the run catalog.
A change is checked by resolving the job for every one of its runs before anything is written. A job that already
has outputs is saved in place only with `overwrite`; otherwise as a new job. Every file changed in place is backed up
first (config/.backup/, see config/backup.py) and can be restored from there.
"""
from __future__ import annotations

import json
import os
import re
import shlex
import time
import urllib.parse
from pathlib import Path

from ..alignment import history
from ..alignment.adopt import (adopted_as, alignment_overrides, current_layer, file_header, fit_iteration,
                               in_place_problem, is_alignment_layer, iteration_problem, iterations, iterations_dir,
                               layer_iteration, next_iteration, rollback_plan, suggest_name)
from ..config import allkeys, backup, runs_edit, runspec, toml_io
from ..config.facilities import names as facility_names
from ..config.job import Job, load, parse_set
from ..config.legacy import _subtables
from ..config.resolve import stave_centre
from ..config.schema import BEAMQUALITY_KEYS, BUTTERFLY_KEYS, BY_PATH, NOISE_KEYS, REMOVED, RENAMED, SCHEMA, STAVE_KEYS, key_groups
from ..config.values import from_toml, to_toml
from ..errors import ConfigError, WTrackerError
from ..io.paths import ANALYSIS_ONLY_CUTS, RunPaths, cuts_vs_analysis, stale_alignment
from ..display.browser import pages as display_pages

# the sections whose keys make the inputs a new job may take from its parent (inputs_from): the noise scan and the
# bad-trigger list. A new job that changes them must make its own.
INPUT_SECTIONS = {"BEAMQUALITY": "the bad-trigger list (wtracker e320 beam-quality)", "NOISE": "the noise scan (wtracker noise)"}


def _short(origin: str, config_dir: Path) -> str:
    """'job /x/config/jobs/a.toml' -> 'job jobs/a.toml'."""
    for word in origin.split():
        p = Path(word)
        if p.is_absolute():
            try:
                return origin.replace(word, str(p.relative_to(config_dir)))
            except ValueError:
                return origin
    return origin


def list_jobs(config_dir: Path, output_root: Path) -> list[dict]:
    out = []
    for p in sorted((config_dir / "jobs").glob("*.toml")):
        try:
            j = Job.load(p)
        except Exception as e:  # a broken job is listed with its error
            out.append({"name": p.stem, "error": str(e)})
            continue
        out.append({"name": j.name, "file": p.name, "description": j.description,
                    "layers": [str(q.relative_to(config_dir)) if q.is_relative_to(config_dir) else str(q) for q in j.layers],
                    "catalog": j.catalog.name if j.catalog else None,
                    "runs": j.runs, "catalog_runs": sorted(j.catalog.runs) if j.catalog else [],
                    "inputs_from": j.inputs_from, "has_outputs": (output_root / j.name).is_dir()})
    return out


def parse_changes(changes: dict) -> dict:
    """{"SECTION.key": "toml text"} -> {section: {key: value}} (a bare word is a string, as for --set); checks the
    keys exist and may be set in a job."""
    items = []
    for path, text in changes.items():
        key = BY_PATH.get(path)
        if key is None:
            raise ConfigError(f"unknown key {path}")
        if key.layer == "run":
            raise ConfigError(f"{path} is per run: it lives in the run catalog (or use --first/--nmax on the command)")
        items.append(f"{path}={text}")
    return parse_set(items)


def _resolve(job_path: Path, run, tables: dict):
    """load() with the changes as --set (the highest priority), as strings."""
    sets = [f"{s}.{k}={toml_io.value(v)}" for s, body in tables.items() for k, v in body.items()]
    return load(job_path, run=run, set_items=sets)


# the keys the page edits in a table of their own (per chip, per stave): their value also goes out as JSON ("data")
STRUCTURED = ("misalignment",) + STAVE_KEYS


def _stave_full(cfg, name):
    """A stave key with every stave: the value set (if any), the default for the others (0; the pivot: the stave's
    centre). (value, all staves set?)"""
    v = dict(cfg.values.get(name) or {})
    full = {}
    for stv in cfg["staves"]:
        if stv in v:
            full[stv] = v[stv]
        else:
            full[stv] = stave_centre(cfg.map, stv) if name == "stavepivot" else 0.0
    return full, all(stv in v for stv in cfg["staves"])


def _shown(key, cfg):
    """(the value shown, default text or None): the stave keys with all staves filled in."""
    if key.name in STAVE_KEYS:
        full, complete = _stave_full(cfg, key.name)
        what = "the centre of the stave's chips" if key.name == "stavepivot" else "0, no move"
        return full, (None if complete else what)
    return cfg.values.get(key.name), None


def _jsonable(v):
    if isinstance(v, dict):
        return {str(k): _jsonable(x) for k, x in v.items()}
    if isinstance(v, (list, tuple)):
        return [_jsonable(x) for x in v]
    return v


def alignment_layer(job: Job) -> Path | None:
    al = [p for p in job.layers if is_alignment_layer(p)]
    if len(al) > 1:
        raise WTrackerError(f"job {job.name} has {len(al)} alignment layers; the editor expects one")
    return al[0] if al else None


def _layer_users(config_dir: Path, layer: Path, but: Path | None = None) -> list[str]:
    out = []
    for p in sorted((config_dir / "jobs").glob("*.toml")):
        if but is not None and p.resolve() == but.resolve():
            continue
        j = runs_edit._load_or_none(p)
        if j is not None and any(q.resolve() == layer.resolve() for q in j.layers):
            out.append(j.name)
    return out


def _web_made(path: Path) -> bool:
    return any("by `wtracker web`" in line for line in _header(path))


def alignment_target(job: Job, config_dir: Path, name: str) -> tuple[Path, bool]:
    """Where the alignment changes of a save go: (file, in place?). In place: the job's own alignment file (made by the
    editor, used by no other job), when saving the job itself. Otherwise a new alignment/<name>.toml
    (<name>_edited.toml if that is taken, e.g. by a fitted layer)."""
    cur = alignment_layer(job)
    if name == job.name and cur is not None and _web_made(cur) and not _layer_users(config_dir, cur, but=job.path):
        return cur, True
    # a job that iterates in place (alignment/<job>/iter<N>.toml): the edited layer stays in its folder
    folder, first = config_dir / "alignment", name
    if name == job.name and cur is not None and cur.parent.resolve() == iterations_dir(job).resolve():
        folder, first = cur.parent, f"{cur.stem}_edited"
    for stem in [first, f"{name}_edited"] + [f"{name}_edited{i}" for i in range(2, 1000)]:
        dst = folder / f"{stem}.toml"
        if not dst.exists():
            return dst, False
    raise WTrackerError(f"no free name for a new alignment layer of {name}")


def _flat(v, pre=""):
    if isinstance(v, dict):
        out = {}
        for k, x in v.items():
            out.update(_flat(x, f"{pre}{k}."))
        return out
    return {pre[:-1]: v}


def describe(job_path: Path, tables: dict) -> str:
    """The changes in words; for a table value (the per-chip and per-stave constants), only the entries that change."""
    job = Job.load(job_path)
    base = load(job_path, run=job.default_run())
    out = []
    for s, body in tables.items():
        for k, v in body.items():
            key = BY_PATH[f"{s}.{k}"]
            new = from_toml(key, v)
            old = _shown(key, base)[0]
            if isinstance(new, dict) and isinstance(old, dict):
                fo, fn = _flat(old), _flat(new)
                diff = [f"{p} = {toml_io.value(fn[p])}" for p in fn if fo.get(p) != fn[p]]
                diff += [f"{p} removed" for p in fo if p not in fn]
                out.append(f"{s}.{k}: " + (", ".join(diff) if diff else "unchanged"))
            else:
                out.append(f"{s}.{k} = {toml_io.value(v)}")
    return ", ".join(sorted(out))


def job_view(job_path: Path, run: int | None, config_dir: Path, changes: dict | None = None) -> dict:
    """Every key of the resolved job (for a run): value (TOML text), where it comes from, doc, type, choices, layer;
    with `changes`, also the value before them. Errors of the changes are returned, not raised."""
    job = Job.load(job_path)
    if run is None:
        run = job.default_run()
    base = load(job_path, run=run)
    out = {"job": job.name, "run": run, "runs": job.runs, "description": job.description, "error": None,
           "warnings": base.warnings, "facility": base["facility"], "beam_line": base["beam_line"],
           "runtype": base["runtype"]}
    cfg = base
    if changes:
        try:
            cfg = _resolve(job_path, run, parse_changes(changes))
            out["warnings"] = cfg.warnings
        except (ConfigError, WTrackerError, ValueError) as e:
            out["error"] = str(e)
            cfg = base
    keys = []
    groups = {}
    for section in dict.fromkeys(k.section for k in SCHEMA):
        groups.update(key_groups([k.name for k in SCHEMA if k.section == section]))
    # the optional blocks a job does without (the user, 25 Dec 2026): cosmics and every facility without the beam line
    # have no [BEAMQUALITY] (a SLAC E320 beam selection), beam runs no [NOISE] (they skip the mask); listed anyway when set
    hide = set()
    if (cfg["runtype"] == "cosmics" or not cfg["beam_line"]) and BEAMQUALITY_KEYS[0] not in cfg.map:
        hide.add("BEAMQUALITY")
    if cfg["runtype"] == "beam" and NOISE_KEYS[0] not in cfg.map:
        hide.add("NOISE")
    for key in SCHEMA:
        if cfg["runtype"] == "cosmics" and key.name in BUTTERFLY_KEYS:   # a beam shape: not listed for cosmics
            continue
        if key.section in hide:
            continue
        v, vdef = _shown(key, cfg)
        before, bdef = _shown(key, base)
        src = cfg.sources.get(key.path, "default")
        sb = _short(base.sources.get(key.path, "default"), config_dir)
        if bdef:   # a stave key: some or all staves take the default
            sb = f"default ({bdef})" if sb == "default" else f"{sb}; the other staves: {bdef}"
        item = {"path": key.path, "section": key.section, "name": key.name, "type": key.type,
                "layer": key.layer, "doc": key.doc,
                "choices": facility_names(config_dir) if key.name == "facility" else list(key.choices),
                "value": None if v is None else toml_io.value(to_toml(key, v)),
                "before": None if before is None else toml_io.value(to_toml(key, before)),
                "source": "edited" if src == "--set" else _short(src, config_dir),
                "source_before": sb, "editable": key.layer != "run", "group": groups[key.name]}
        if key.name in STRUCTURED:
            item["data"], item["data_before"] = _jsonable(v), _jsonable(before)
        keys.append(item)
    out["keys"] = keys
    out["detectors"], out["staves"] = list(base["detectors"]), list(base["staves"])
    try:
        cur = alignment_layer(job)
        target, in_place = alignment_target(job, config_dir, job.name)
        out["alignment"] = {"file": _rel(cur, config_dir) if cur else None, "target": _rel(target, config_dir),
                            "in_place": in_place}
    except WTrackerError as e:
        out["alignment"] = {"error": str(e)}
    return out


def check_all_runs(job_path: Path, tables: dict) -> None:
    """The job with the changes resolves for each of its runs (a job without runs: the first run of its catalog)."""
    job = Job.load(job_path)
    runs = job.runs or [job.default_run()]
    for run in runs:
        try:
            _resolve(job_path, run, tables)
        except Exception as e:
            raise WTrackerError(f"run {run}: {e}") from e


def save(job_path: Path, changes: dict, config_dir: Path, output_root: Path, new_name: str | None = None,
         overwrite: bool = False, log=print) -> Path:
    """Write the changes into the job (new_name=None) or into a new job <new_name> (a copy of the job with the
    changes, inputs_from the job unless the changes touch INPUT_SECTIONS). Returns the written file."""
    job = Job.load(job_path)
    tables = parse_changes(changes)
    if not tables:
        raise WTrackerError("no changes")
    check_all_runs(job_path, tables)
    align = {s: {k: v for k, v in body.items() if BY_PATH[f"{s}.{k}"].layer == "alignment"} for s, body in tables.items()}
    align = {s: b for s, b in align.items() if b}
    raw = toml_io.read(job.path)
    meta = dict(raw.pop("job"))
    for s, body in tables.items():
        for k, v in body.items():
            key = BY_PATH[f"{s}.{k}"]
            if key.layer != "alignment":
                raw.setdefault(s, {})[k] = to_toml(key, from_toml(key, v))
    stamp = time.strftime("%Y-%m-%d %H:%M")
    what = describe(job_path, tables)
    layer_file = None   # (path, text, in place?) of the alignment layer the changes go into
    if align:
        edited = {f"{s}.{k}" for s, b in align.items() for k in b}
        hidden = [h for h in alignment_overrides(job) if h.split(": ", 1)[-1] in edited]
        if hidden:
            raise WTrackerError(f"job {job.name} sets these alignment keys above its layers, where a change to the "
                                f"alignment layer would not be seen: {hidden}")
        cur = alignment_layer(job)
        target, in_place = alignment_target(job, config_dir, new_name or job.name)
        layer = toml_io.read(cur) if cur is not None else {}
        for s, body in align.items():
            for k, v in body.items():
                key = BY_PATH[f"{s}.{k}"]
                layer.setdefault(s, {})[k] = to_toml(key, from_toml(key, v))
        awhat = describe(job_path, align)
        if in_place:
            aheader = _header(target) + [f"edited in `wtracker web` on {stamp}: {awhat}"]
        else:
            src = _rel(cur, config_dir) if cur is not None else "no alignment layer"
            aheader = [f"alignment {target.stem}",
                       f"made by `wtracker web` on {stamp} for job {new_name or job.name}: {src} with {awhat}",
                       "layer: alignment  (keys documented in docs/configuration.md)"]
        adocs = {(s, k): BY_PATH[f"{s}.{k}"].doc for s, body in layer.items() for k in body if f"{s}.{k}" in BY_PATH}
        layer_file = (target, toml_io.dumps(layer, docs=adocs, header="\n".join(aheader), subtable_keys=_subtables(layer)),
                      in_place)
        if not in_place:   # the job (or the new job) uses the new file instead of the current one
            layers = [(job.path.parent / p).resolve() for p in meta.get("layers", [])]
            if cur is not None:
                layers = [target if q == cur.resolve() else q for q in layers]
            else:
                layers.append(target)
            meta["layers"] = [_rel(q, job.path.parent) for q in layers]
    if new_name is None:
        if (output_root / job.name).is_dir() and not overwrite:
            raise WTrackerError(f"job {job.name} has outputs in {output_root / job.name}: they were made with the "
                                "current settings. Save as a new job, or confirm the overwrite")
        dst = job.path
        header = _header(job.path) + [f"edited in `wtracker web` on {stamp}: {what}"]
    else:
        if not new_name or "/" in new_name or new_name.endswith(".toml") or new_name != new_name.strip():
            raise WTrackerError(f"bad name {new_name!r}: a plain name, e.g. {job.name}_v2")
        dst = config_dir / "jobs" / f"{new_name}.toml"
        if dst.exists():
            raise WTrackerError(f"{dst} exists: choose another name")
        meta["name"] = new_name
        meta["description"] = f"{job.name} with {what}"
        meta.pop("imported_from", None)
        layers = [(job.path.parent / p).resolve() for p in meta.get("layers", [])]
        meta["layers"] = [_rel(p, dst.parent) for p in layers]
        if meta.get("catalog"):
            meta["catalog"] = _rel((job.path.parent / meta["catalog"]).resolve(), dst.parent)
        touched = [INPUT_SECTIONS[s] for s in tables if s in INPUT_SECTIONS]
        if touched:
            meta.pop("inputs_from", None)
            log(f"the changes touch {', '.join(touched)}: make them for the new job")
        else:
            meta["inputs_from"] = list(dict.fromkeys([job.name] + job.inputs_from))
        header = [f"job {new_name}", f"written by `wtracker web` on {stamp}: job {job.name} with {what}",
                  "run with: wtracker <command> <this file> [--run 1,2,4-8 | --run all]"]
    docs = {(s, k): BY_PATH[f"{s}.{k}"].doc for s, body in raw.items() if isinstance(body, dict) for k in body
            if f"{s}.{k}" in BY_PATH}
    text = toml_io.dumps({"job": meta, **raw}, docs=docs, header="\n".join(header), subtable_keys=_subtables(raw))
    # only alignment changes, saved into the job's own alignment file: the job file stays as it is
    job_unchanged = new_name is None and layer_file is not None and layer_file[2] and not (set(tables) - set(align)) \
        and all(set(tables[s]) == set(align.get(s, {})) for s in tables)
    writes = ([] if layer_file is None else [layer_file[:2]]) + ([] if job_unchanged else [(dst, text)])
    olds = {p: (p.read_text() if p.exists() else None) for p, _ in writes}
    saved = {}
    try:
        for p, t in writes:
            saved[p] = backup.write(p, t)
        check_all_runs(dst, {})
    except Exception as e:  # cannot happen if the checks above are complete; never leave a broken job behind
        for p, old in olds.items():
            if old is None:
                p.unlink(missing_ok=True)
            else:
                p.write_text(old)
        raise WTrackerError(f"the written job does not resolve, nothing changed: {e}") from e
    for p, _ in writes:
        b = saved.get(p)
        log(f"wrote {p}" + (f" (the previous version: .backup/{b.parent.name}/{b.name})" if b else ""))
    if layer_file is not None and not layer_file[2]:
        log(f"the alignment changes are in the new layer {_rel(layer_file[0], config_dir)}, which job "
            f"{new_name or job.name} now uses (the earlier layer is unchanged)")
    allkeys.refresh(config_dir, log)
    return dst


# ----------------------------------------------------------------------------- runs and backups
def runs_view(job_path: Path, data_root=None, output_root=None) -> dict:
    """The catalog's runs (in the job or not) and the raw files that could be added; per run, the other jobs that list
    it and whether a job of the catalog has outputs of it (then its catalog entry cannot be deleted)."""
    job = Job.load(job_path)
    if job.catalog is None:
        return {"catalog": None, "runs": [], "new": []}
    others = [j for j in (runs_edit._load_or_none(p) for p in sorted(job.path.parent.glob("*.toml")) if p != job.path)
              if j is not None and j.catalog is not None and j.catalog.path.resolve() == job.catalog.path.resolve()]

    def outputs(r):
        if output_root is None:
            return None
        return next((str(d) for d in (runs_edit._has_outputs(output_root, n, r) for n in [job.name] + [j.name for j in others]) if d), None)
    runs = [{"run": r, "file": e.file, "description": e.description, "in_job": r in job.runs,
             "other_jobs": [j.name for j in others if r in j.runs], "outputs": outputs(r),
             "overrides": [f"{s}.{k}" for s, b in e.overrides.items() for k in b]} for r, e in sorted(job.catalog.runs.items())]
    try:
        new = runs_edit.find_new_runs(job_path, data_root)
        err = None
    except Exception as e:  # e.g. no data_root on this machine
        new, err = [], str(e)
    return {"catalog": job.catalog.path.name, "runs": runs, "new": new, "error": err}


def add_runs(job_path: Path, entries: list[dict], data_root=None, log=print) -> list[int]:
    return runs_edit.add_runs(job_path, entries, data_root, log)


def remove_runs(job_path: Path, runs: list, from_catalog=False, output_root=None, log=print) -> list[int]:
    return runs_edit.remove_runs(job_path, runs, from_catalog, output_root, log)


def suggest_file(job_path: Path, run: int, data_root=None) -> str | None:
    return runs_edit.suggest_file(job_path, int(run), data_root)


def backups_view(job_path: Path) -> list[dict]:
    """The earlier versions of the job file and of its catalog, newest first."""
    job = Job.load(job_path)
    out = [{"which": "job", "file": job.path.name, "name": b.name, "when": backup.when(b)} for b in backup.backups(job.path)]
    if job.catalog is not None:
        out += [{"which": "catalog", "file": job.catalog.path.name, "name": b.name, "when": backup.when(b)}
                for b in backup.backups(job.catalog.path)]
    al = _alignment_or_none(job)
    if al is not None:
        out += [{"which": "alignment", "file": al.name, "name": b.name, "when": backup.when(b)} for b in backup.backups(al)]
    return sorted(out, key=lambda b: b["when"], reverse=True)


def _alignment_or_none(job: Job) -> Path | None:
    try:
        return alignment_layer(job)
    except WTrackerError:
        return None


def restore(job_path: Path, which: str, name: str, log=print) -> Path:
    """Put back an earlier version of the job file (which="job"), of its catalog ("catalog") or of its alignment layer
    ("alignment"); the current one is backed up first, and the job must still resolve for its runs."""
    job = Job.load(job_path)
    if which == "job":
        target = job.path
    elif which == "catalog" and job.catalog is not None:
        target = job.catalog.path
    elif which == "alignment" and _alignment_or_none(job) is not None:
        target = _alignment_or_none(job)
    else:
        raise WTrackerError(f"nothing to restore for {which!r}")
    src = backup.find_backup(target, name)
    old = target.read_text()
    saved = backup.write(target, src.read_text())
    try:
        check_all_runs(job.path, {})
    except Exception as e:
        target.write_text(old)
        raise WTrackerError(f"that version does not resolve with the current files, nothing changed: {e}") from e
    log(f"restored {target.name} from {src.name} (the version replaced: {saved.name})")
    allkeys.refresh(backup.config_dir_of(target), log)
    return target


def _rel(p: Path, base: Path) -> str:
    return os.path.relpath(p, base)


def _header(path: Path) -> list[str]:
    return file_header(path)


def select_runs(job_path: Path, text: str | None, shown_run=None) -> tuple[str, list[int]]:
    """The runs of the command card from the page's runs field: (the --run text, the run list). Empty: all of the
    job's runs, or the run shown when the job has no run list. Every run must be in the job's catalog (as for the
    commands themselves); the text is rebuilt from the parsed numbers, never passed on as typed."""
    job = Job.load(job_path)
    t = (text or "").strip()
    if not t:
        t = runspec.ALL if job.runs else ("" if shown_run is None else str(shown_run))
    try:
        spec = runspec.parse(t)
    except ValueError as e:
        raise ConfigError(str(e)) from None
    runs = runspec.select([spec], job)
    return (runspec.ALL if spec == runspec.ALL else runspec.compact(runs)), runs


def parse_sets(job_path: Path, text: str | None, runs: list[int], base=(), step_cuts=False) -> list[str]:
    """The --set items of the page's field (one SECTION.key=value per line; empty lines and # comments ignored),
    checked by resolving the job with them (after the items base) for every run, and rebuilt from the parsed values
    (never passed on as typed). Any key the command line takes (e.g. RUN.nmax2process for a quick test). ConfigError
    for anything wrong. step_cuts: the cuts field of the combine step, CUTS keys that combine applies only."""
    what = "cuts field:" if step_cuts else "--set"
    items = []
    for line in (text or "").splitlines():
        t = line.strip()
        if not t or t.startswith("#"):
            continue
        try:
            tables = parse_set([t])
        except (ConfigError, ValueError) as e:
            raise ConfigError(f"{what} {t}: {e}") from None
        for section, body in tables.items():
            for k, v in body.items():
                path = f"{section}.{k}"
                if path not in BY_PATH:
                    why = (f"is now {RENAMED[path]}" if path in RENAMED else
                           f"was removed: {REMOVED[path]}" if path in REMOVED else "is not a key")
                    raise ConfigError(f"{what} {t}: {path} {why}")
                if step_cuts:
                    why = ("is not a CUTS key (only cuts go here; any other key: the --set field above)" if section != "CUTS" else
                           "acts in the analysis only (change it in the job and rerun the analysis)" if k in ANALYSIS_ONLY_CUTS else
                           "is not applied by combine (its butterfly is CUTS.combine_butterfly, per run)" if k.startswith("cut_RoI_btrfly") else
                           "labels the cut flow of the reconstruction" if k == "cuts" else None)
                    if why:
                        raise ConfigError(f"{what} {t}: {path} {why}")
                item = f"{path}={toml_io.value(v)}"
                if "&&" in item or "\n" in item:
                    raise ConfigError(f"{what} {t}: && and line breaks are not possible in a value here")
                items.append(item)
    for run in runs:
        try:
            load(job_path, run=run, set_items=list(base) + items)
        except (ConfigError, WTrackerError, ValueError) as e:
            raise ConfigError(f"with the {'cuts of the combine step' if step_cuts else '--set values'}, run {run}: {e}") from None
    return items


# the rows of the card that read the analysed tracks with the cuts again: the cuts field goes to these only
CUT_STEPS = ("combine runs", "chip alignment", "stave alignment")


def job_cuts_now(job_path: Path, run, items=()) -> str:
    """The job's values (with the --set items) of the main cuts of combine, for the cuts field."""
    cfg = load(job_path, run=run, set_items=list(items))
    keys = ["cut_chi2dof", "cut_maxcls"] + (["combine_stave_tracks", "combine_stave_id"] if len(cfg["staves"]) > 1 else []) \
        + [k for k in ("cut_strip", "cut_spot", "cut_dk_algn", "cut_antidk_algn") if cfg.values.get(k)]
    return ", ".join(f"{k} = {toml_io.value(cfg.values.get(k))}" for k in keys)


def step_cuts_check(job_path: Path, runs: list[int], output_root: Path, items) -> dict:
    """The cuts of combine and the fits (the job's, the --set values and the cuts field: items) against each run's
    analysis (io.paths.cuts_vs_analysis): {"loosened": [...] (they refuse to run), "unrecorded": [...] (an analysis
    without a record of its cuts, compared with its reconstruction)}."""
    job = Job.load(job_path)
    found = {"loosened": {}, "unrecorded": {}}   # message -> the runs it is for
    for run in runs:
        cfg = load(job_path, run=run, set_items=list(items))
        raw = Path(cfg["inputfile"])
        paths = RunPaths(output_root, job.name, run, raw, cfg["run_digits"], cfg["hfilesufx"])
        loose, record = cuts_vs_analysis(cfg, paths)
        if loose:
            found["loosened" if record == "analysis" else "unrecorded"].setdefault("; ".join(loose), []).append(run)
    return {k: [f"run{'s' if len(rs) > 1 else ''} {history.compact_runs(rs)}: {msg}" for msg, rs in v.items()]
            for k, v in found.items()}


def _where(found: Path, paths: RunPaths, job: Job, output_root: Path) -> str:
    """Where reco finds an input: this job's run folder, the folder of an inputs_from job, or the old location."""
    if found == paths.bad_triggers or found == paths.noise:
        return "this job"
    for j in job.inputs_from:
        if Path(output_root) / j in found.parents:
            return f"job {j}"
    return "next to the raw file (old layout)"


def input_status(job_path: Path, runs: list[int], output_root: Path, sets=()) -> dict:
    """For the steps whose output reco reads (the bad-trigger list, the noise scan): for each run, whether reco
    would find it, where, or that the run does not need it (with the --set values). Found the way reco looks
    (RunPaths.find_input).
    {step: {"needed": [runs], "have": {run: where}, "mtime": {run: time}, "missing": [runs], "why_not": text},
     "runs": {run: {"reco": time of its reconstruction record or None, "reco_other": made with another alignment,
                    "ana": time of its track list or None, "displays": the event-display pages in its folder,
                    "pdfs": {step: [paths of its PDFs, relative to output_root]} (run_pdfs)}}}
    (for progress(), the event-displays row and the PDFs of each step)"""
    job = Job.load(job_path)
    out = {"beam quality": {"needed": [], "have": {}, "mtime": {}, "missing": [], "why_not": ""},
           "noise scan": {"needed": [], "have": {}, "mtime": {}, "missing": [], "why_not": ""}, "runs": {}}
    for run in runs:
        cfg = load(job_path, run=run, set_items=list(sets))
        raw = Path(cfg["inputfile"])
        paths = RunPaths(output_root, job.name, run, raw, cfg["run_digits"], cfg["hfilesufx"],
                         job.inputs_from)
        rec, trk = paths.config_used.with_suffix(".json"), paths.dir / f"{paths.stem}_alltrks.pkl"
        out["runs"][run] = {"reco": rec.stat().st_mtime if rec.exists() else None,
                            "reco_other": rec.exists() and any(w.startswith("the reconstruction was made with another")
                                                               for w in stale_alignment(cfg, paths)),
                            "ana": trk.stat().st_mtime if trk.exists() else None,
                            "displays": len(display_pages(paths.displays)),
                            "pdfs": run_pdfs(paths, output_root)}
        bq = out["beam quality"]
        if cfg["runtype"] == "beam" and cfg["checkbadtriggers"] and not cfg["isMC"]:
            bq["needed"].append(run)
            f = paths.find_input(paths.bad_triggers, f"beam_quality/{paths.stem}_BadTriggers.pkl")
            if f is None:
                bq["missing"].append(run)
            else:
                bq["have"][run] = _where(f, paths, job, output_root)
                bq["mtime"][run] = f.stat().st_mtime
        else:
            bq["why_not"] = "not needed: " + ("the input is simulation (isMC)" if cfg["isMC"] else
                                              "RUN.checkbadtriggers is off" if cfg["runtype"] == "beam" else
                                              "a cosmics run")
        nz = out["noise scan"]
        if not cfg["skipmasking"]:
            nz["needed"].append(run)
            f = paths.find_input(paths.noise, f"{paths.stem}_noise.root")
            if f is None:
                nz["missing"].append(run)
            else:
                nz["have"][run] = _where(f, paths, job, output_root)
                nz["mtime"][run] = f.stat().st_mtime
        else:
            nz["why_not"] = "not needed: RUN.skipmasking is on"
    return out


# ------------------------------------------------------------------------------------------------ the PDFs of the steps
# the user, 29 Dec 2026: an "open" button for the PDFs each step makes (a list to choose from where there are several,
# e.g. one per run); served read-only by `wtracker web` under /files/<path relative to output_root>
def run_pdfs(paths, output_root) -> dict:
    """{step: [PDF paths relative to output_root]} of one run folder: the beam-quality pages, the quick look of the
    reconstruction (summary) and the analysis pages."""
    d, stem, root = paths.dir, paths.stem, Path(output_root)
    found = {"beam quality": sorted((d / "beam_quality").glob(f"{stem}_*.pdf")),
             "quick look": sorted(d.glob(f"{stem}_*postprocessplots.pdf")),
             "analysis": sorted(d.glob(f"{stem}_allplots*.pdf")) + sorted(d.glob(f"{stem}_multiplicities*.pdf"))}
    return {k: [str(p.relative_to(root)) for p in v] for k, v in found.items() if v}


def job_pdfs(job_path: Path, output_root: Path) -> dict:
    """{step: [PDF paths relative to output_root]} of the job-level steps at the job's alignment iteration: combine
    runs (combine/[iter<N>/]<name>/), the chip and the stave alignment (alignment/[iter<N>/]chips_*/ and *_stave<N>/)."""
    from ..io.paths import iter_dir
    job, root = Job.load(job_path), Path(output_root)
    try:
        comb, ali = iter_dir(root / job.name / "combine", job), iter_dir(root / job.name / "alignment", job)
    except WTrackerError:
        return {}
    staves = sorted(p for p in ali.glob("*/*.pdf") if re.search(r"_stave\d+$", p.parent.name))
    found = {"combine runs": sorted(comb.glob("*/*.pdf")),
             "chip alignment": sorted(p for p in ali.glob("chips_*/*.pdf")),
             "stave alignment": staves}
    return {k: [str(p.relative_to(root)) for p in v] for k, v in found.items() if v}


def _pdf_links(step: str, status: dict | None, jobpdfs: dict | None) -> list:
    """The PDFs of a step for its row: [{"group": "run 943" or the folder, "label": the file, "href"}], newest
    runs last as in the runs field."""
    links = []
    for run, r in ((status or {}).get("runs") or {}).items():
        for rel in (r.get("pdfs") or {}).get(step, []):
            name = Path(rel).name   # tree_Run943_allplots.pdf -> allplots.pdf (the run is the group)
            label = re.sub(rf"^.*?Run{run}_", "", name)
            links.append({"group": f"run {run}", "label": label, "href": "/files/" + urllib.parse.quote(rel)})
    for rel in (jobpdfs or {}).get(step, []):
        p = Path(rel)
        links.append({"group": p.parent.name, "label": p.name, "href": "/files/" + urllib.parse.quote(rel)})
    return links


# ------------------------------------------------------------------------------------------------ where the job is
# the steps of the card in the order of the work (the user, 25 Dec 2026: colour the step the job is at, and what ran
# last and when); "reco + analysis" takes the state of the two
PROGRESS_ORDER = ("beam quality", "noise scan", "reconstruction", "analysis", "combine runs", "chip alignment",
                  "stave alignment", "adopt alignment")
TODO = ("missing", "partial", "stale", "ready")


def _when(t) -> str:
    return time.strftime("%Y-%m-%d %H:%M", time.localtime(t)) if t else ""


def progress(job_path: Path, runs: list[int], output_root: Path, status: dict, adopt: dict | None = None) -> dict:
    """The state of each step of the card for these runs, from the files in the job's output: {step: {"state": done |
    partial | stale | missing | ready (adopt: a fit to adopt) | idle, "when": the newest output ("YYYY-MM-DD HH:MM"),
    "t": the same in seconds, "text"}} (commands() marks the next step and the last one, _mark). status:
    input_status() of the runs; adopt: adopt_options()."""
    from ..io.paths import iter_dir
    job = Job.load(job_path)
    out: dict = {}
    R = status.get("runs", {})
    rs = [r for r in runs if r in R]

    def put(step, state, t, text):
        out[step] = {"state": state, "t": t or 0, "when": _when(t), "text": text}
    for step in ("beam quality", "noise scan"):
        st = status.get(step) or {}
        if st.get("needed"):
            n, m = len(st["needed"]), len(st["missing"])
            put(step, "done" if not m else "partial" if m < n else "missing", max(st["mtime"].values(), default=None),
                f"made for all {n} runs" if not m else f"missing for {runspec.compact(st['missing'])}")
    if not rs:
        return out
    no_reco = [r for r in rs if not R[r]["reco"]]
    other = [r for r in rs if R[r]["reco_other"]]
    t_reco = max((R[r]["reco"] for r in rs if R[r]["reco"]), default=None)
    if no_reco:
        put("reconstruction", "missing" if len(no_reco) == len(rs) else "partial", t_reco,
            f"not reconstructed yet: {runspec.compact(no_reco)}")
    elif other:
        put("reconstruction", "stale", t_reco, f"made with another alignment than the job's now: {runspec.compact(other)}")
    else:
        put("reconstruction", "done", t_reco, f"done for {'the run' if len(rs) == 1 else f'all {len(rs)} runs'}")
    no_ana = [r for r in rs if not R[r]["ana"]]
    old = [r for r in rs if R[r]["ana"] and R[r]["reco"] and R[r]["ana"] < R[r]["reco"]]
    t_ana = max((R[r]["ana"] for r in rs if R[r]["ana"]), default=None)
    if no_ana:
        put("analysis", "missing" if len(no_ana) == len(rs) else "partial", t_ana, f"not analysed yet: {runspec.compact(no_ana)}")
    elif old or other:
        put("analysis", "stale", t_ana, f"older than the reconstruction: {runspec.compact(old)}" if old else
            "on a reconstruction made with another alignment")
    else:
        put("analysis", "done", t_ana, f"done for {'the run' if len(rs) == 1 else f'all {len(rs)} runs'}")
    a, b = out["reconstruction"], out["analysis"]
    worst = a if a["state"] != "done" else b
    out["reco + analysis"] = {**worst, "t": max(a["t"], b["t"]), "when": _when(max(a["t"], b["t"]))}
    ana_ok = b["state"] == "done"
    try:
        cdir = iter_dir(Path(output_root) / job.name / "combine", job) / "combined"
        adir = iter_dir(Path(output_root) / job.name / "alignment", job)
    except WTrackerError:
        return out
    sums = sorted(cdir.glob("*_summary.json"), key=lambda p: p.stat().st_mtime) if cdir.is_dir() else []
    if not sums:
        put("combine runs", "missing", None, "not combined yet at this alignment iteration")
    else:
        t = sums[-1].stat().st_mtime
        try:
            used = [int(r) for r in json.loads(sums[-1].read_text()).get("runs", [])]
        except (ValueError, OSError):
            used = []
        if not ana_ok or (t_ana and t < t_ana):
            put("combine runs", "stale", t, "older than the analyses")
        elif used and sorted(used) != sorted(rs):
            put("combine runs", "partial", t, f"made for runs {runspec.compact(used)}")
        else:
            put("combine runs", "done", t, "done")
    fits = sorted(adir.glob("*/*_alignment.toml"), key=lambda p: p.stat().st_mtime) if adir.is_dir() else []
    for step, fl in (("chip alignment", [p for p in fits if "_stave" not in p.parent.name]),
                     ("stave alignment", [p for p in fits if "_stave" in p.parent.name])):
        if not fl:
            put(step, "missing", None, "no fit at this alignment iteration yet")
        else:
            t = fl[-1].stat().st_mtime
            put(step, "stale" if not ana_ok or (t_ana and t < t_ana) else "done", t,
                f"{fl[-1].parent.name}" + (" (older than the analyses)" if t_ana and t < t_ana else ""))
    if adopt is not None:
        fresh = [x for x in adopt["layers"] if not x["problem"]]
        if fresh:
            put("adopt alignment", "ready", None, f"a fit to adopt: {fresh[0]['id']}")
        elif job.alignment_iteration:
            d = history.parse_header(file_header(current_layer(job))).get("adopt", {}).get("date") if current_layer(job) else None
            try:
                t = time.mktime(time.strptime(d, "%Y-%m-%d %H:%M")) if d else None
            except ValueError:
                t = None
            put("adopt alignment", "done", t, f"iteration {job.alignment_iteration} adopted")
    return out


def _mark(out: dict, steps) -> tuple[str | None, str | None]:
    """Of the card's steps: which is next (the first still to do, in the order of the work) and which ran last."""
    out = {k: v for k, v in out.items() if k in steps}
    reco_done = out.get("reconstruction", {}).get("state") == "done"    # its inputs were there when it ran
    cur = next((s for s in PROGRESS_ORDER if s in out and out[s]["state"] in TODO
                and not (reco_done and s in ("beam quality", "noise scan"))), None)
    if cur == "adopt alignment" and out.get("chip alignment", {}).get("state") == "missing" and \
            out.get("stave alignment", {}).get("state") == "missing":
        cur = "chip alignment"
    last = max((s for s in out if s != "reco + analysis" and out[s]["t"]), key=lambda s: out[s]["t"], default=None)
    return cur, last


def _status_text(st: dict, what: str) -> dict:
    """The line shown under an input step: state exists (all the runs that need it have it) / partial / missing /
    unneeded, the text, and the runs still missing (for the "only the missing runs" button)."""
    need, have, miss = st["needed"], st["have"], st["missing"]
    if not need:
        return {"state": "unneeded", "text": st["why_not"] or "not needed", "missing": ""}
    wheres = sorted(set(have.values()))
    where = f" (in {', '.join(wheres)})" if wheres and wheres != ["this job"] else ""
    # the command looks only in this job's own run folder: it refuses there, and elsewhere it makes the job its own
    own = "this job" in wheres
    redo = ('the command refuses to overwrite it; tick "redo (--force)" to make it again' if wheres == ["this job"] else
            "running the command makes this job its own, which reco then uses instead")
    if not miss:
        n = len(need)
        return {"state": "exists", "missing": "", "own": own,
                "text": f"the {what} exists already for {'the run' if n == 1 else f'all {n} runs'}{where}: skip this "
                        f"step ({redo})"}
    if not have:
        return {"state": "missing", "missing": runspec.compact(miss), "own": False,
                "text": f"to be made: no {what} yet for {runspec.compact(miss)}"}
    return {"state": "partial", "missing": runspec.compact(miss), "own": own,
            "text": f"the {what} exists for {runspec.compact(sorted(have))}{where}, missing for {runspec.compact(miss)}: "
                    f"give only the missing runs ({redo})"}


NAME_RE = r"[A-Za-z0-9][A-Za-z0-9_.-]*"


def fitted_layers(output_root: Path, job_name: str) -> list[dict]:
    """The alignment layers written by the fits of this job (<output_root>/<job>/alignment/**/<stem>_alignment.toml),
    newest first: {"id" (the path below alignment/), "path", "when"}."""
    base = Path(output_root) / job_name / "alignment"
    if not base.is_dir():
        return []
    files = sorted(base.rglob("*_alignment.toml"), key=lambda p: p.stat().st_mtime, reverse=True)
    return [{"id": p.relative_to(base).as_posix(), "path": str(p),
             "when": time.strftime("%Y-%m-%d %H:%M", time.localtime(p.stat().st_mtime))} for p in files]


def parse_ref(detectors: list, ref) -> list[str]:
    """The reference chips of the chip alignment (--ref) from the page: a list or a comma-separated text of the job's
    chips, returned in the job's order."""
    names = [x.strip() for x in (ref.split(",") if isinstance(ref, str) else (ref or [])) if x and x.strip()]
    bad = [x for x in names if x not in detectors]
    if bad:
        raise WTrackerError(f"unknown reference chip {', '.join(bad)} (the job's chips: {', '.join(detectors)})")
    return [d for d in detectors if d in names]


def adopt_options(job_path: Path, config_dir: Path, output_root: Path, adopt: dict | None) -> dict:
    """What the adopt and rollback steps need: the fitted layers of the job (each with the iteration it was fitted
    at, the iteration it was adopted as, and why it cannot be adopted in place), the one chosen (default: the newest
    that can), the mode ("in-place" or "new", default in place), the name of a new job (default: suggest_name), the
    iterations, and the iteration to roll back to ("to")."""
    job = Job.load(job_path)
    a = adopt or {}
    layers = fitted_layers(output_root, job.name)
    for x in layers:
        x["fitted_at"] = fit_iteration(x["path"], job)
        x["adopted"] = adopted_as(x["path"], job)
        x["problem"] = in_place_problem(x["path"], job)
    root = Path(config_dir)
    its = []
    for n, q in iterations(job).items():
        origin = ""
        if q is not None and Path(q).is_file():
            h = history.history(Path(q), root)
            origin = h[0]["origin"] if h else ""
        its.append({"n": n, "layer": os.path.relpath(q, root) if q is not None else "no alignment layer", "origin": origin})
    to = a.get("to")
    try:
        to = int(to) if to not in (None, "") else None
    except ValueError:
        to = None
    # the rollback: the iterations it can go back to, the one chosen (default: the one the job's iteration now was
    # adopted on top of; for a job file to set right, the iteration its layer is), and what it would delete
    it, problem = job.alignment_iteration, iteration_problem(job)
    k = layer_iteration(job, current_layer(job)) or 0
    targets = [x["n"] for x in its if x["n"] < it or (problem and x["n"] == k)]
    plan = None
    if targets:
        built = _built_on(job)
        default = k if problem and k in targets else built if built in targets else max(targets)
        to = to if to in targets else default
        try:
            plan = rollback_plan(job, to, output_root)
            plan = {"layers": [os.path.relpath(q, root) for q in plan["layers"]],
                    "outputs": [os.path.relpath(q, Path(output_root) / job.name) for q in plan["outputs"]]}
        except WTrackerError as e:
            plan = {"error": str(e)}
    return {"layers": layers, "layer": a.get("layer") or None,
            "mode": a.get("mode") or "in-place", "name": (a.get("name") or "").strip(), "suggest": suggest_name(job),
            "iteration": it, "next": next_iteration(job, output_root), "config_dir": root,
            "iterations": its, "to": to, "targets": targets, "plan": plan, "problem": problem}


def _built_on(job: Job) -> int | None:
    """The iteration the job's iteration now was adopted on top of (its layer's "the job's alignment before")."""
    cur = current_layer(job)
    if layer_iteration(job, cur) is None:
        return None
    before = history.parse_header(file_header(cur)).get("before")
    if before is None:
        return None
    if before == "no alignment layer":
        return 0
    k = layer_iteration(job, job.path.parent.parent / before)
    return 0 if k is None else k


def _adopt_step(j: str, o: dict) -> dict:
    """The adopt row of the card: the command for the chosen layer and mode, or an "error" (and no command)."""
    nxt = o["next"]
    view = {k: o[k] for k in ("layer", "mode", "name", "suggest", "iteration", "next")}
    view["layers"] = [{"id": x["id"], "when": x["when"],
                       "state": (f"adopted as iteration {x['adopted']}" if x["adopted"] is not None else
                                 f"fitted at iteration {x['fitted_at']}" if x["fitted_at"] is not None else "")}
                      for x in o["layers"]]
    row = {"step": "adopt alignment", "cmd": "", "adopt": view}
    now = (f"now at alignment iteration {o['iteration']}" if o["iteration"] else
           "now at iteration 0, its original alignment")
    if not o["layers"]:
        row["note"] = f"no fitted layer in this job's output yet: run the chip (or stave) alignment first (the job is {now})"
        return row
    fresh = [x for x in o["layers"] if not x["problem"]]
    f = next((x for x in o["layers"] if x["id"] == (o["layer"] or (fresh or o["layers"])[0]["id"])), None)
    if f is None:
        row["error"] = f"no fitted layer {o['layer']} in this job's output"
        return row
    view["layer"] = f["id"]
    fit = history.parse_header(file_header(Path(f["path"]))).get("fit")
    if fit and fit.get("iteration") is None:
        fit["iteration"] = history.src_iteration(f["path"])
    fitted = f"the {history.fit_label(fit)}" if fit else ""
    if o["mode"] == "in-place":
        if f["problem"]:
            row["error"] = f["problem"]
            row["note"] = (f"{fitted}. " if fitted else "") + (
                "" if fresh or o["problem"] else
                f"No new fit since the job's iteration {o['iteration']} was adopted: run the chip (or stave) alignment "
                f"above at this iteration first (after reco + analysis with it)")
            return row
        row["cmd"] = f"wtracker align adopt {shlex.quote(f['path'])} {j} --in-place"
        row["note"] = ((f"{fitted}. " if fitted else "") +
                       f"Into this job ({now}): it becomes iteration {nxt}, with the layer alignment/{j}/iter{nxt}.toml; "
                       f"the job file is backed up first, and the step \"roll back alignment\" below sets the job back to "
                       f"iteration {o['iteration']} if needed. Then rerun reco + analysis and combine; the fits and pages "
                       f"of this iteration go into alignment/iter{nxt}/ and combine/iter{nxt}/ of the job's output")
    elif o["mode"] == "new":
        name = o["name"] or o["suggest"]
        view["name"] = name
        if not re.fullmatch(NAME_RE, name):
            row["error"] = f"bad job name {name!r}: letters, digits, _ . - (e.g. {o['suggest']})"
            return row
        taken = [f"{d}/{name}.toml" for d in ("jobs", "alignment") if (o["config_dir"] / d / f"{name}.toml").exists()]
        if taken:
            row["error"] = f"{', '.join(taken)} exists: choose another name (e.g. {o['suggest']})"
            return row
        row["cmd"] = f"wtracker align adopt {shlex.quote(f['path'])} {j} --as {name}"
        row["note"] = ((f"{fitted}. " if fitted else "") +
                       f"As a new job {name} (jobs/{name}.toml with alignment/{name}.toml) and its own output folder; "
                       "this job stays as it is. It reads the noise scans and bad-trigger lists of this job "
                       "(inputs_from)")
    else:
        row["error"] = f"unknown adopt mode {o['mode']!r}"
    return row


def _rollback_step(j: str, o: dict) -> dict | None:
    """The rollback row of the card (`wtracker align rollback`): set the job back to an earlier alignment iteration,
    deleting what the later ones made, or set right a job file whose iteration and layer disagree. None when there
    is no earlier iteration."""
    its, it, problem, to, plan = o["iterations"], o["iteration"], o["problem"], o["to"], o["plan"]
    if not o["targets"]:
        return None
    view = {"to": to, "iteration": it,
            "iterations": [{"n": x["n"], "layer": x["layer"], "origin": x["origin"],
                            "current": x["n"] == it and not problem, "can": x["n"] in o["targets"]} for x in its]}
    row = {"step": "roll back alignment", "cmd": f"wtracker align rollback {j} --to {to}", "rollback": view}
    if plan.get("error"):
        row["cmd"], row["error"] = "", plan["error"]
        return row
    x = next(x for x in its if x["n"] == to)
    gone = [f"config/{q}" for q in plan["layers"]] + [f"{q}/ of the job's output" for q in plan["outputs"]]
    row["note"] = (("Sets the job file right: " if problem else "") +
                   f"the job goes back to its alignment iteration {to} ({x['layer']}): its alignment layer and "
                   "alignment_iteration change, your other edits to the job stay, and the job file is backed up first. "
                   + (f"Deleted: {', '.join(gone)} (the layer files keep a copy in config/.backup/). " if gone else
                      "Nothing else to delete. ") +
                   "The fits made at this iteration stay and can be adopted again. Then rerun reco + analysis (and "
                   f"combine) before the next fit; the next adopt becomes iteration {to + 1}")
    if gone:
        n1, n2 = len(plan["layers"]), len(plan["outputs"])
        row["warning"] = (f"deletes what came after iteration {to}: " + ", ".join(
            x for x in (f"{n1} layer file{'s' if n1 > 1 else ''}" if n1 else "", f"{n2} output folder{'s' if n2 > 1 else ''}"
                        " (fits, combined pages)" if n2 else "") if x))
    return row


def _with_step_cuts(rows: list, cuts: dict | None) -> None:
    """The cuts field of the combine step: its items added as --set to CUT_STEPS, the field on the combine row."""
    cuts = cuts or {}
    items, err, chk = cuts.get("items") or [], cuts.get("error"), cuts.get("check") or {}
    extra = "".join(f" --set {shlex.quote(s)}" for s in items)
    for r in rows:
        if r["step"] not in CUT_STEPS:
            continue
        if r["step"] == "combine runs":
            r["cuts"] = {"text": cuts.get("text") or "", "now": cuts.get("now", ""), "n": len(items)}
        if err:
            r["cmd"] = ""
            r["error"] = err if r["step"] == "combine runs" else "the cuts field of the combine step does not parse (see there)"
            continue
        if chk.get("loosened"):
            r["cmd"] = ""
            r["error"] = ("the cuts reach outside those of the analysis, whose tracks this step reads (the others are not in "
                          "the track file): " + " | ".join(chk["loosened"]) + ". Narrow them, or rerun the analysis with the "
                          "wider cuts" if r["step"] == "combine runs" else "the cuts reach outside those of the analysis (see combine runs)")
            continue
        r["cmd"] += extra
        if items:
            r["note"] = (r.get("note") or "") + (". " if r.get("note") else "") + \
                f"With the cuts of the combine step: {', '.join(items)} (this step only; the job is unchanged)"
        if chk.get("unrecorded") and r["step"] == "combine runs":
            r["warning"] = ("the analysis of these runs left no record of its cuts (made before 24 Dec 2026); against those of "
                            "the reconstruction, these cuts are wider: " + " | ".join(chk["unrecorded"]) +
                            ". If so, the step keeps the narrower cuts of the analysis")


def _chips_step(job_view_: dict, j: str, sel: str, ref: list, adopt: dict | None) -> dict:
    it = adopt["iteration"] if adopt else 0
    where = f"alignment/{'iter%d/' % it if it else ''}chips_{'ref' + '-'.join(ref) if ref else 'refnone'}/"
    note = (f"the per-chip constants from the analysed tracks of these runs -> {where} in the job's output; then "
            "adopt the result (next step). The reference chips are held fixed")
    if not ref:
        note += (". With none, the tracks do not fix the telescope's overall shift, rotation and z (only the priors "
                 "do) and tilts cannot be fitted: tick one, usually ALPIDE_0")
    return {"step": "chip alignment", "cmd": f"wtracker align chips {j} {sel}" + (f" --ref {','.join(ref)}" if ref else ""),
            "note": note, "ref": {"chips": list(job_view_.get("detectors", [])), "chosen": list(ref)}}


def commands(job_view_: dict, runs: str | None = None, run_list: list | None = None,
             status: dict | None = None, sets: list | None = None, ref: list | None = None,
             adopt: dict | None = None, cuts: dict | None = None, progress: dict | None = None,
             pdfs: dict | None = None) -> list[dict]:
    """The chain for this job, in order: [{"step", "cmd", "note"[, "status"]}]. runs: the --run text of the runs
    field (select_runs; default: the job's runs); run_list: those runs (unused since the event displays take them all).
    status: input_status() of those runs, shown on the beam-quality and noise steps. sets: --set items
    (parse_sets), added to every command that takes them. ref: the reference chips of the chip alignment
    (parse_ref). adopt: adopt_options(), for the adopt step (without it, no adopt step). cuts: the cuts field of the
    combine step {"text", "items" (parse_sets step_cuts), "error", "check" (step_cuts_check)}: its items go to
    CUT_STEPS only. progress: progress(), shown on each row as "progress" {state, when, text, current, last}.
    pdfs: job_pdfs(); with status, each step that made PDFs gets "pdfs" (_pdf_links), the page's open button."""
    j = job_view_["job"]
    if runs is None:
        runs = runspec.ALL if job_view_["runs"] else str(job_view_["run"])
    sel = f"--run {runs}" + "".join(f" --set {shlex.quote(s)}" for s in sets or [])
    out = []
    # the input steps where they belong (the user, 23 Dec 2026): the bad-trigger list for E320 beam runs (reco never
    # reads one for cosmics), the noise scan for cosmics and wherever the noise mask is applied (not in beam runs,
    # which skip the mask)
    masking = next((k["value"] == "false" for k in job_view_.get("keys", []) if k["path"] == "RUN.skipmasking"), False)
    if job_view_["beam_line"] and job_view_["runtype"] == "beam":
        out.append({"step": "beam quality", "cmd": f"wtracker e320 beam-quality {j} {sel}",
                    "note": "the bad-trigger list of each run (once per run; jobs with inputs_from reuse it)"})
    if job_view_["runtype"] == "cosmics" or masking:
        out.append({"step": "noise scan", "cmd": f"wtracker noise {j} {sel}",
                    "note": "the noisy-pixel mask of each run (once per run; jobs with inputs_from reuse it)"})
    out += [{"step": "reconstruction", "cmd": f"wtracker reco {j} {sel}", "note": "clusters, seeds, track fits"},
            {"step": "quick look", "cmd": f"wtracker summary {j} {sel}", "note": "the reconstruction histograms"},
            {"step": "analysis", "cmd": f"wtracker analyze {j} {sel}", "note": "track selection, plots, track list"},
            {"step": "reco + analysis", "cmd": f"wtracker reco {j} {sel} && wtracker analyze {j} {sel}",
             "note": "the two in a row (the analysis only if the reconstruction succeeded)"},
            {"step": "combine runs", "cmd": f"wtracker combine {j} {sel}",
             "note": "after the analysis: the selected tracks of these runs together, with the CUTS applied again, and "
                     "their plots (residuals, pulls, chi2/dof, occupancies); no fit -> combine/"
                     + (f"iter{adopt['iteration']}/" if adopt and adopt["iteration"] else "") + "combined/ in the job's output"},
            _chips_step(job_view_, j, sel, ref or [], adopt)]
    if len(job_view_["staves"]) >= 2:   # the stave-to-stave alignment needs two staves (ELI-NP)
        out.append({"step": "stave alignment", "cmd": f"wtracker align staves {j} {sel}",
                    "note": "the rigid move of stave 1 (cross-stave tracks)"})
    if adopt is not None:
        out.append(_adopt_step(j, adopt))
        rb = _rollback_step(j, adopt)
        if rb is not None:
            out.append(rb)
    _with_step_cuts(out, cuts)
    disp = {"step": "event displays", "cmd": f"wtracker displays serve {j} --run {runs}",
            "note": "the events of the runs above in one page: a list with filters, the one clicked on the right. "
                    "\u2197 open shows it in a new tab, with nothing to start; the command is only for a phone or another "
                    "computer on the local network",
            # the user, 25 Dec 2026: a button that opens them in a new tab (served by `wtracker web` itself); the
            # command is then only for other devices, and its run button says so
            "open": f"/displays/{urllib.parse.quote(j)}/?runs={urllib.parse.quote(runs)}",
            "run_label": "serve to network",
            "run_title": "start `wtracker displays serve`: the page for a phone or another computer on the local "
                         "network (its output gives the address), until you press Stop. Not needed for \u2197 open"}
    nds = [r.get("displays") for r in ((status or {}).get("runs") or {}).values()]
    if nds and not any(nds):     # the user, 25 Dec 2026: the server ran on an empty folder and looked stuck
        disp["warning"] = ("the runs above have no event displays yet: the analysis makes them with "
                           "PLOT.plot_offline_evtdisp = true (in the --set box above, then rerun the analysis; its "
                           "tracks stay the same), the reconstruction with PLOT.plot_online_evtdisp = true")
        del disp["open"]
    out.append(disp)
    if status:
        for c in out:
            if c["step"] == "beam quality":
                c["status"] = _status_text(status["beam quality"], "bad-trigger list")
            elif c["step"] == "noise scan":
                c["status"] = _status_text(status["noise scan"], "noise scan")
            # where the job's own run folder has the file, the step's --force variant (the user, 23 Dec 2026): the
            # page shows it behind a "redo (--force)" tick, and the server runs it as the step "<step> --force"
            if c.get("status", {}).get("own"):
                c["force"] = {"step": c["step"] + " --force", "cmd": c["cmd"] + " --force"}
    for c in out:
        links = _pdf_links(c["step"], status, pdfs)
        if links:
            c["pdfs"] = links
    if progress:
        cur, last = _mark(progress, {c["step"] for c in out})
        for c in out:
            pg = progress.get(c["step"])
            if pg:
                c["progress"] = {k: pg[k] for k in ("state", "when", "text")}
                c["progress"]["current"] = c["step"] == cur or (c["step"] == "reco + analysis" and cur in ("reconstruction", "analysis"))
                c["progress"]["last"] = c["step"] == last
    return out
