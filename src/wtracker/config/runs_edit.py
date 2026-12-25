# WTracker - written by Noam Tal Hod (noam.hod@weizmann.ac.il)
"""Adding runs to a job (`wtracker runs add`, and "add runs" in the editor), e.g. during data taking, as runs end, and
taking them out again (`wtracker runs remove`, "remove" in the editor).

A run is added to the job's run catalog (a new [runs.N] entry at the end of config/runs/<catalog>.toml) and to the
job's run list ([job] runs). Entries already in the catalog are never changed: a run that is there is only added to
the job's list. Both files are backed up first (config/.backup/), and the job must resolve for every new run, or
both files are put back.

The file of a new run: given, or found next to the files of the catalog's runs (same folder, a name of the same
form, e.g. tree_Run<N>.root), or from the catalog's file_pattern.
"""
from __future__ import annotations

import re
import time
from pathlib import Path

from ..errors import WTrackerError
from ..io.runs import run_from_file
from . import allkeys, backup, toml_io
from .job import Job, load


def _catalog_meta(job: Job) -> dict:
    return toml_io.read(job.catalog.path).get("catalog", {})


def _name_regex(name: str) -> re.Pattern:
    """tree_09_17_2026_15_30_49_Run1270_10.root -> tree_\\d+_..._Run\\d+_\\d+\\.root (any digits where digits are)."""
    return re.compile("".join(r"\d+" if part.isdigit() else re.escape(part) for part in re.split(r"(\d+)", name)) + "$")


def _resolve(f: str, data_root) -> Path:
    p = Path(f).expanduser()
    return p if p.is_absolute() or data_root is None else Path(data_root) / p


def _per_shot(job: Job, data_root) -> bool:
    run = job.default_run()
    return bool(load(job.path, run=run, data_root=data_root)["is_file_per_shot"]) if run is not None else False


def _runs_of(name: str, per_shot: bool):
    try:
        return run_from_file(name, per_shot)
    except (ValueError, IndexError):
        return None


def find_new_runs(job_path, data_root=None) -> list[dict]:
    """The raw files next to those of the catalog (same folders, names of the same form) whose run is not in the
    catalog: [{"run", "file"}], sorted by run. "file" is written the way the catalog writes its files."""
    job = Job.load(job_path)
    if job.catalog is None or not job.catalog.runs:
        return []
    data_root = _data_root(data_root)
    per_shot = _per_shot(job, data_root)
    known = set(job.catalog.runs)
    places = {}  # folder as written in the catalog -> (folder on disk, name regexes)
    for e in job.catalog.runs.values():
        rel = Path(e.file).parent
        folder, rx = places.setdefault(str(rel), (_resolve(str(rel), data_root), set()))
        rx.add(_name_regex(Path(e.file).name).pattern)
    out = {}
    for rel, (folder, rxs) in places.items():
        if not folder.is_dir():
            continue
        pats = [re.compile(r) for r in rxs]
        for p in sorted(folder.glob("*.root")):
            if not any(r.match(p.name) for r in pats):
                continue
            run = _runs_of(p.name, per_shot)
            if run is None or run in known or run in out:
                continue
            out[run] = {"run": run, "file": str(Path(rel) / p.name)}
    return [out[r] for r in sorted(out)]


def suggest_file(job_path, run: int, data_root=None) -> str | None:
    """The file of a new run: the catalog's file_pattern, else a file of that run next to the catalog's files,
    else the newest entry's file with its run number replaced (if that is the only number in the name)."""
    job = Job.load(job_path)
    if job.catalog is None:
        return None
    meta = _catalog_meta(job)
    if meta.get("file_pattern"):
        return str(Path(meta.get("data_dir", "")) / meta["file_pattern"].format(run=run))
    for e in find_new_runs(job_path, data_root):
        if e["run"] == run:
            return e["file"]
    if not job.catalog.runs:
        return None
    last = job.catalog.runs[max(job.catalog.runs)]
    name = Path(last.file).name
    if len(re.findall(r"\d+", name)) == 1 and str(last.run) in name:
        return str(Path(last.file).parent / name.replace(str(last.run), str(run)))
    return None


def _data_root(data_root):
    if data_root is not None:
        return Path(data_root)
    from ..settings import Settings
    return Settings.load().data_root


def _entry_text(run, file, description, first, nmax, pattern_file) -> str:
    lines = [f"[runs.{run}]"]
    if file != pattern_file:  # with a file_pattern the catalog derives it
        lines.append(f"file = {toml_io.value(file)}")
    lines += [f"first2process = {int(first)}", f"nmax2process = {int(nmax)}", f"description = {toml_io.value(description)}"]
    return "\n".join(lines) + "\n"


def _with_job_runs(text: str, runs: list[int]) -> str:
    """The job file with [job] runs = the given list."""
    m = re.search(r"(?ms)^\[job\]\n(.*?)(?=^\[|\Z)", text)
    if not m:
        raise WTrackerError("no [job] table in the job file")
    body = m.group(1)
    line = f"runs = {toml_io.value(runs)}"
    if re.search(r"(?m)^runs\s*=.*$", body):
        new = re.sub(r"(?m)^runs\s*=.*$", line, body, count=1)
    elif re.search(r"(?m)^catalog\s*=.*$", body):
        new = re.sub(r"(?m)^(catalog\s*=.*)$", lambda x: x.group(1) + "\n" + line, body, count=1)
    else:
        new = line + "\n" + body
    return text[:m.start(1)] + new + text[m.end(1):]


def add_runs(job_path, entries: list[dict], data_root=None, log=print) -> list[int]:
    """entries: [{"run": N, "file": optional, "description": optional, "first2process": 0, "nmax2process": 0}].
    Returns the runs added to the job's list."""
    job = Job.load(job_path)
    if job.catalog is None:
        raise WTrackerError(f"job {job.name} has no run catalog to add runs to")
    if not entries:
        raise WTrackerError("no runs given")
    data_root = _data_root(data_root)
    per_shot = _per_shot(job, data_root)
    cat, meta = job.catalog, _catalog_meta(job)
    stamp = time.strftime("%Y-%m-%d %H:%M")
    texts, to_job, seen = [], [], set()
    for e in entries:
        run = int(e["run"])
        if run <= 0 or run in seen:
            raise WTrackerError(f"bad or repeated run number {run}")
        seen.add(run)
        f = (e.get("file") or "").strip()
        if run in cat.runs:
            if f and f != cat.runs[run].file:
                raise WTrackerError(f"run {run} is in the catalog with the file {cat.runs[run].file}: catalog entries "
                                    "are never changed (results may have been made with them)")
            log(f"run {run} is in the catalog already: only added to the job")
        else:
            f = f or suggest_file(job_path, run, data_root)
            if not f:
                raise WTrackerError(f"run {run}: no file found next to the catalog's files, give it")
            n = _runs_of(Path(f).name, per_shot)
            if n is not None and n != run:
                raise WTrackerError(f"run {run}: the file {Path(f).name} is run {n}")
            if not _resolve(f, data_root).exists():
                log(f"WARNING: run {run}: {_resolve(f, data_root)} does not exist (yet)")
            pattern_file = (str(Path(meta.get("data_dir", "")) / meta["file_pattern"].format(run=run))
                            if meta.get("file_pattern") else None)
            texts.append(_entry_text(run, f, e.get("description") or f"run {run}, added {stamp}",
                                     e.get("first2process", 0), e.get("nmax2process", 0), pattern_file))
        if run not in job.runs:
            to_job.append(run)
    if not texts and not to_job:
        raise WTrackerError("the runs are in the catalog and in the job already")
    cat_text, job_text = cat.path.read_text(), job.path.read_text()
    written = []
    try:
        if texts:
            backup.write(cat.path, cat_text.rstrip("\n") + "\n\n" + "\n".join(texts))
            written.append((cat.path, cat_text))
        if to_job:
            backup.write(job.path, _with_job_runs(job_text, sorted(set(job.runs) | set(to_job))))
            written.append((job.path, job_text))
        for run in sorted(seen):
            load(job.path, run=run, data_root=data_root)
    except Exception as e:
        for p, old in written:  # put both back
            p.write_text(old)
        raise WTrackerError(f"nothing changed: {e}") from e
    if texts:
        log(f"added to the catalog {cat.path.name}: runs {', '.join(str(int(e['run'])) for e in entries if int(e['run']) not in cat.runs)}")
    if to_job:
        log(f"added to the job {job.name}: runs {', '.join(map(str, to_job))}")
    allkeys.refresh(backup.config_dir_of(job.path), log)
    others = sorted(p.stem for p in job.path.parent.glob("*.toml") if p != job.path and _uses_catalog(p, cat.path))
    if texts and others:
        log(f"the catalog is shared with {', '.join(others)}: there the new runs work with --run N")
    return to_job


def _without_entries(text: str, runs: set) -> str:
    """The catalog text without the [runs.N] tables of the given runs (with their [runs.N.*] sub-tables and the
    comment lines just above them)."""
    out, skip = [], False
    for line in text.splitlines(keepends=True):
        if line.lstrip().startswith("["):
            m = re.match(r"\s*\[+\s*runs\.(\d+)\s*[.\]]", line)
            skip = bool(m) and int(m.group(1)) in runs
            if skip:
                while out and out[-1].lstrip().startswith("#"):
                    out.pop()
        if not skip:
            out.append(line)
    return re.sub(r"\n{3,}", "\n\n", "".join(out)).rstrip("\n") + "\n"


def _has_outputs(output_root, job_name: str, run: int) -> Path | None:
    d = Path(output_root) / job_name
    if not d.is_dir():
        return None
    for p in d.iterdir():
        m = re.fullmatch(r"run_(\d+)", p.name)
        if m and int(m.group(1)) == run and p.is_dir():
            return p
    return None


def remove_runs(job_path, runs, from_catalog=False, output_root=None, log=print) -> list[int]:
    """Take runs out of the job's run list ([job] runs). With from_catalog, also delete their entries from the run
    catalog: only for a run that no other job lists and that no job of the catalog has outputs of (the outputs were
    made with that entry). Both files are backed up first, and the job must still resolve, or both are put back.
    Returns the runs taken out of the job's list."""
    from .runspec import compact
    job = Job.load(job_path)
    runs = sorted({int(r) for r in runs})
    if not runs:
        raise WTrackerError("no runs given")
    cat = job.catalog
    if from_catalog and cat is None:
        raise WTrackerError(f"job {job.name} has no run catalog")
    known = set(job.runs) | (set(cat.runs) if from_catalog else set())
    missing = [r for r in runs if r not in known]
    if missing:
        raise WTrackerError(f"run {compact(missing)} is not in the job" + (" nor in its catalog" if from_catalog else
                            "'s run list"))
    if from_catalog:
        others = [j for j in (_load_or_none(p) for p in sorted(job.path.parent.glob("*.toml")) if p != job.path)
                  if j is not None and j.catalog is not None and j.catalog.path.resolve() == cat.path.resolve()]
        for r in runs:
            users = [j.name for j in others if r in j.runs]
            if users:
                raise WTrackerError(f"run {r} is in the run list of {', '.join(users)} too: its catalog entry stays "
                                    "(take it out there first, or out of this job only)")
            for jn in [job.name] + [j.name for j in others]:
                d = _has_outputs(output_root, jn, r) if output_root is not None else None
                if d is not None:
                    raise WTrackerError(f"run {r} has outputs in {d}: they were made with its catalog entry, which "
                                        "stays (take the run out of the job only)")
        if not set(cat.runs) - set(runs):
            raise WTrackerError(f"the catalog {cat.path.name} would have no runs left")
    left = [r for r in job.runs if r not in runs]
    out_of_job = [r for r in runs if r in job.runs]
    cat_text, job_text = (cat.path.read_text() if cat else None), job.path.read_text()
    written = []
    try:
        if out_of_job:
            backup.write(job.path, _with_job_runs(job_text, left))
            written.append((job.path, job_text))
        if from_catalog:
            new = _without_entries(cat_text, set(runs))
            want = toml_io.read(cat.path)
            for r in runs:
                want.get("runs", {}).pop(str(r), None)
            if toml_io.loads(new) != want:
                raise WTrackerError("removing the entries would change more than them")
            backup.write(cat.path, new)
            written.append((cat.path, cat_text))
        for r in left or [Job.load(job.path).default_run()]:
            load(job.path, run=r)
    except Exception as e:
        for p, old in written:  # put both back
            p.write_text(old)
        raise WTrackerError(f"nothing changed: {e}") from e
    if out_of_job:
        log(f"taken out of the job {job.name}: runs {compact(out_of_job)}" + ("" if left else " (no runs left in its list)"))
    if from_catalog:
        log(f"deleted from the catalog {cat.path.name}: runs {compact(runs)} (the previous version is in config/.backup)")
    allkeys.refresh(backup.config_dir_of(job.path), log)
    return out_of_job


def _load_or_none(p: Path):
    try:
        return Job.load(p)
    except Exception:
        return None


def _uses_catalog(job_file: Path, catalog: Path) -> bool:
    try:
        j = Job.load(job_file)
    except Exception:
        return False
    return j.catalog is not None and j.catalog.path.resolve() == catalog.resolve()
