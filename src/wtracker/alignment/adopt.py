# WTracker - written by Noam Tal Hod (noam.hod@weizmann.ac.il)
"""Install a fitted alignment layer: `wtracker align adopt`.

`align chips` and `align staves` write `<stem>_alignment.toml` into their output folder. Two ways to use it:

  * as a new job (`--as NAME`, adopt()): the layer is copied to `config/alignment/<name>.toml` and a new job
    `config/jobs/<name>.toml` is written, a copy of the job the fit was made from with its alignment layer replaced.
    The new job has its own output folder; the old job and its outputs stay as they were.
  * in place (`--in-place`, adopt_in_place()): the iterations of one job stay together. The layer is copied to
    `config/alignment/<job>/iter<N>.toml` (N = 1, 2, ...: one more than any iteration of the job so far) and the
    job file itself is pointed at it, with `[job] alignment_iteration = N`; the previous job file goes to the backups
    (config/.backup/jobs/). In the job's output folder the fits and the combined pages of iteration N go into
    alignment/iter<N>/ and combine/iter<N>/ (io/paths.py iter_dir), so nothing of the earlier iterations is
    overwritten; the run folders hold the latest reconstruction only, and the fits refuse run outputs made with
    another alignment than the job's (io/paths.py stale_alignment). Only a fit made at the job's iteration now, and
    not adopted before, is taken (in_place_problem).

`wtracker align rollback JOB --to N` (rollback()) sets the job back to its iteration N, e.g. after a mistake: its
alignment layer and alignment_iteration change (nothing else of the job file), and the layers and the alignment/ and
combine/ outputs of the iterations after N are deleted, so the next adopt is N + 1 again.

An alignment layer file that exists is never changed, so the configuration that earlier results were produced with
stays as it was.
"""
from __future__ import annotations

import os
import re
import time
from pathlib import Path

from ..config import backup, toml_io
from ..config.job import Job
from ..config.legacy import _subtables
from ..config.schema import BY_PATH
from ..errors import WTrackerError


def alignment_keys(tables: dict) -> list[str]:
    return [f"{s}.{k}" for s, body in tables.items() if isinstance(body, dict) for k in body
            if f"{s}.{k}" in BY_PATH and BY_PATH[f"{s}.{k}"].layer == "alignment"]


def check_layer(path: Path) -> dict:
    """The layer's tables; it must hold alignment keys only."""
    d = toml_io.read(path)
    bad = [f"{s}.{k}" for s, body in d.items() if isinstance(body, dict) for k in body
           if f"{s}.{k}" not in BY_PATH or BY_PATH[f"{s}.{k}"].layer != "alignment"]
    bad += [k for k, v in d.items() if not isinstance(v, dict)]
    if bad:
        more = f" and {len(bad) - 5} more" if len(bad) > 5 else ""
        raise WTrackerError(f"{path}: not an alignment layer (keys {bad[:5]}{more} are not alignment keys)")
    if not d:
        raise WTrackerError(f"{path}: empty")
    return d


def is_alignment_layer(p: Path) -> bool:
    """A layer in config/alignment/, or in a job's folder of iterations there (config/alignment/<job>/iter<N>.toml)."""
    p = Path(p)
    return p.parent.name == "alignment" or p.parent.parent.name == "alignment"


def iterations_dir(job: Job) -> Path:
    """config/alignment/<job>/: the alignment layers adopted into the job in place (iter1.toml, iter2.toml, ...)."""
    return job.path.parent.parent / "alignment" / job.name


def next_iteration(job: Job, output_root=None) -> int:
    """One more than the job's alignment_iteration, than every iter<N>.toml of its folder and (with output_root) than
    every alignment/iter<N>/ and combine/iter<N>/ of its output, so that a number whose layer or outputs are still
    there (e.g. after restoring an earlier job file) is not used twice. `wtracker align rollback` deletes them."""
    d = iterations_dir(job)
    used = [int(m.group(1)) for q in (d.glob("iter*.toml") if d.is_dir() else []) if (m := re.fullmatch(r"iter(\d+)", q.stem))]
    if output_root is not None:
        for sub in ("alignment", "combine"):
            o = Path(output_root) / job.name / sub
            used += [int(m.group(1)) for q in (o.iterdir() if o.is_dir() else [])
                     if q.is_dir() and (m := re.fullmatch(r"iter(\d+)", q.name))]
    return max(used + [job.alignment_iteration]) + 1


def current_layer(job: Job) -> Path | None:
    """The job's alignment layer (the last of its layers in config/alignment/), or None."""
    al = [p for p in job.layers if is_alignment_layer(p)]
    return al[-1] if al else None


_MADE_FROM = re.compile(r"made by `wtracker web` on \S+ \S+ for job \S+: (\S+) with ")


def layer_iteration(job: Job, p: Path | None, _depth: int = 0) -> int | None:
    """N for a layer of the job's own folder of iterations (config/alignment/<job>/): iter<N>.toml, an edit of it in
    the web editor (iter<N>_edited.toml, or <job>_edited<k>.toml made from one: its header names the source), else
    None."""
    if p is None or Path(p).resolve().parent != iterations_dir(job).resolve():
        return None
    m = re.fullmatch(r"iter(\d+)(?:_edited\d*)?", Path(p).stem)
    if m:
        return int(m.group(1))
    src = next((m.group(1) for line in file_header(Path(p)) if (m := _MADE_FROM.match(line))), None)
    if src is None or _depth > 10:
        return None
    root = job.path.parent.parent
    q = next((q for q in (root / src, iterations_dir(job) / Path(src).name) if q.is_file()), None)
    return layer_iteration(job, q, _depth + 1) if q is not None else None


_BEFORE = re.compile(r"\(the job's alignment before: (.+)\)$")


def _before(layer: Path | None, root: Path):
    """The layer named in an adopted layer's header as the job's alignment before it: a path, None for "no alignment
    layer", or False when the header has none."""
    b = next((m.group(1) for line in (file_header(layer) if layer is not None and layer.is_file() else [])
              if (m := _BEFORE.match(line))), False)
    return False if b is False else (None if b == "no alignment layer" else root / b)


def iterations(job: Job) -> dict:
    """The alignment layer the job used at each of its iterations: {N: path}. N >= 1: config/alignment/<job>/iter<N>.toml,
    or the edit of it (iter<N>_edited.toml, ...) that the next iteration was adopted on top of (its header), or that
    the job uses now; 0: the job's alignment before its first in-place adopt (the header of iter1.toml; None for no
    alignment layer), or the job's own layer while it is at none of its iterations. 0 is left out when it cannot be
    told (iter1.toml is missing and the job is at one of its iterations)."""
    d = iterations_dir(job)
    out = {int(m.group(1)): q for q in (sorted(d.glob("iter*.toml")) if d.is_dir() else [])
           if (m := re.fullmatch(r"iter(\d+)", q.stem)) and int(m.group(1)) >= 1}
    root = job.path.parent.parent
    for n in sorted(out):
        b = _before(out.get(n + 1), root)
        if b and layer_iteration(job, b) == n and b.is_file():
            out[n] = b
    cur = current_layer(job)
    k = layer_iteration(job, cur)
    if k is not None and k in out:
        out[k] = cur
    b = _before(out.get(1), root)
    if b is not False:
        out[0] = b
    elif k is None:
        out[0] = cur
    return dict(sorted(out.items()))


def iteration_files(job: Job, output_root=None, above: int = 0) -> dict:
    """What belongs to the job's iterations above `above`: {"layers": the files of config/alignment/<job>/ of those
    iterations (iter<N>.toml and the editor's edits of them), "outputs": the folders alignment/iter<N>/ and
    combine/iter<N>/ of the job's output (with output_root)}, N > above."""
    d = iterations_dir(job)
    layers = [q for q in (sorted(d.glob("*.toml")) if d.is_dir() else [])
              if (n := layer_iteration(job, q)) is not None and n > above]
    outputs = []
    if output_root is not None:
        for sub in ("alignment", "combine"):
            o = Path(output_root) / job.name / sub
            outputs += [q for q in (sorted(o.iterdir()) if o.is_dir() else [])
                        if q.is_dir() and (m := re.fullmatch(r"iter(\d+)", q.name)) and int(m.group(1)) > above]
    return {"layers": layers, "outputs": outputs}


def iteration_problem(job: Job) -> str | None:
    """The job file's alignment_iteration and its alignment layer disagree (e.g. after editing the job file by hand):
    what is wrong and the command that sets it right, else None. The fits, combine and adopt refuse such a job (their
    outputs would go into the folders of another iteration)."""
    it, cur = job.alignment_iteration, current_layer(job)
    k = layer_iteration(job, cur)
    if (it == 0 and k is None) or k == it:
        return None
    root = job.path.parent.parent
    have = os.path.relpath(cur, root) if cur is not None else "no alignment layer"
    want = iterations_dir(job) / f"iter{it}.toml"
    fix = k if k is not None else 0
    return (f"the job file says alignment iteration {it}, but its alignment layer is {have}"
            + (f", not {os.path.relpath(want, root)}" + ("" if want.exists() else " (which does not exist)") if it else
               f" (iteration {k} of the job)")
            + f": set the two together with `wtracker align rollback {job.name} --to {fix}` (iteration {fix} is the "
              "layer the job file points at now)")


def _tables(p: Path) -> dict | None:
    try:
        return toml_io.read(p)
    except Exception:
        return None


def adopted_as(layer_path, job: Job) -> int | None:
    """The iteration N >= 1 of the job whose layer holds the same constants as the fitted layer (it was adopted as N),
    else None."""
    t = _tables(Path(layer_path))
    if t is None:
        return None
    return next((n for n, q in iterations(job).items() if n >= 1 and _tables(q) == t), None)


def fit_iteration(layer_path, job: Job) -> int | None:
    """The iteration of `job` that a fitted layer was made at (its fit record, else its folder), or None when it is
    not a fit of this job (or cannot be told)."""
    from . import history
    fit = history.parse_header(file_header(Path(layer_path))).get("fit") or {}
    if fit.get("job") != job.name:
        return None
    f = fit.get("iteration")
    return history.src_iteration(str(layer_path)) if f is None else f


def in_place_problem(layer_path, job: Job) -> str | None:
    """Why the fitted layer cannot become the job's next iteration in place, else None: the job's iteration and layer
    disagree; the layer is one of the job's iterations already (the same constants); or it is a fit of this job made
    at another iteration than the job's now. A fit adds its correction to the constants it started from, so adopting
    a fit of iteration 1 into a job at iteration 2 would drop iteration 2 (the user, 24 Dec 2026: the page offered the
    fit already adopted as iteration 2 for iteration 3). To build on another iteration, go back to it first."""
    prob = iteration_problem(job)
    if prob:
        return prob
    n = adopted_as(layer_path, job)
    if n is not None:
        if n == job.alignment_iteration:
            return f"this fit is the job's alignment already: its iteration {n} (alignment/{job.name}/iter{n}.toml)"
        return (f"this fit was adopted as iteration {n} of the job already (alignment/{job.name}/iter{n}.toml): to use "
                f"it again, go back to that iteration with `wtracker align rollback {job.name} --to {n}`")
    f = fit_iteration(layer_path, job)
    if f is None or f == job.alignment_iteration:
        return None
    return (f"this fit was made at iteration {f} of the job and adds its correction to the constants of that "
            f"iteration; the job is at iteration {job.alignment_iteration} now, so adopting it would "
            + ("drop what came after iteration " + str(f) if f < job.alignment_iteration else
               f"bring back iteration {f}, which the job left") +
            f". To build on iteration {f}, go to it first: `wtracker align rollback {job.name} --to {f}`")


def suggest_name(job: Job) -> str:
    """A free name for the next iteration as a new job: <job>_iter1, or <base>_iter<k+1> for a job <base>_iter<k>."""
    m = re.fullmatch(r"(.+)_iter(\d+)", job.name)
    base, k = (m.group(1), int(m.group(2)) + 1) if m else (job.name, 1)
    root = job.path.parent.parent
    while (root / "jobs" / f"{base}_iter{k}.toml").exists() or (root / "alignment" / f"{base}_iter{k}.toml").exists():
        k += 1
    return f"{base}_iter{k}"


def file_header(path: Path) -> list[str]:
    """The leading comment lines of a TOML file, without the '# '."""
    out = []
    for line in Path(path).read_text().splitlines():
        if not line.startswith("#"):
            break
        out.append(line[2:] if line.startswith("# ") else line[1:])
    return out


def alignment_overrides(job: Job) -> list[str]:
    """Alignment keys that the job or its catalog set above the layers (they would hide the new layer)."""
    out = [f"job: {k}" for k in alignment_keys(job.overrides)]
    if job.catalog is not None:
        out += [f"catalog defaults: {k}" for k in alignment_keys(job.catalog.overrides)]
        for r, e in job.catalog.runs.items():
            if r in job.runs:
                out += [f"catalog run {r}: {k}" for k in alignment_keys(e.overrides)]
    return out


def shown_source(src, output_root=None) -> str:
    """The fit a layer was adopted from, as the layer's header names it: below the output root as <output_root>/...
    (the user, 25 Dec 2026: the layers go into git, so they name no machine's folders), else as given. The alignment
    history reads the iteration from the folder names, which this keeps."""
    if output_root is not None:
        try:
            return "<output_root>/" + Path(src).resolve().relative_to(Path(output_root).expanduser().resolve()).as_posix()
        except ValueError:
            pass
    return str(src)


def _git_forget(paths, log=print) -> list[Path]:
    """Stage the removal of the deleted files that git tracks (the user, 25 Dec 2026: a rolled-back layer is removed in
    git too; the next commit records it, git's history keeps the old versions). Nothing without git or a repository."""
    import subprocess
    done = []
    for q in paths:
        try:
            r = subprocess.run(["git", "-C", str(q.parent), "rm", "--cached", "--quiet", "--", q.name], capture_output=True)
        except OSError:
            return done
        if r.returncode == 0:
            done.append(q)
    if done:
        log("git: the removal of " + ", ".join(q.name for q in done) + " is staged; commit it with the job file "
            "(e.g. `git commit -a`) to record it")
    return done


def adopt(layer_path, job_path, name: str, log=print, output_root=None) -> tuple[Path, Path]:
    """Copy the layer to config/alignment/<name>.toml and write config/jobs/<name>.toml (the job with its alignment
    layer replaced). Returns (layer, job) paths."""
    src = Path(layer_path).resolve()
    if not src.is_file():
        raise WTrackerError(f"{src}: no such file")
    check_layer(src)
    job = Job.load(job_path)
    if not name or "/" in name or name.endswith(".toml"):
        raise WTrackerError(f"bad name {name!r}: a plain name, e.g. {job.name}_iter2")
    root = job.path.parent.parent                       # config/
    dst_layer = root / "alignment" / f"{name}.toml"
    dst_job = root / "jobs" / f"{name}.toml"
    for p in (dst_layer, dst_job):
        if p.exists():
            raise WTrackerError(f"{p} exists: choose another name (files that results were made with are never "
                                "overwritten)")
    hidden = alignment_overrides(job)
    if hidden:
        raise WTrackerError(f"job {job.name} sets alignment keys above the layers, which would hide the new layer: "
                            f"{hidden}")

    layers = list(job.layers)
    ialign = [i for i, p in enumerate(layers) if is_alignment_layer(p)]
    if len(ialign) > 1:
        raise WTrackerError(f"job {job.name} has {len(ialign)} alignment layers; adopt expects one")
    if ialign:
        old = layers[ialign[0]]
        layers[ialign[0]] = dst_layer
    else:
        old = None
        layers.append(dst_layer)

    stamp = time.strftime("%Y-%m-%d %H:%M")
    text = src.read_text()
    dst_layer.parent.mkdir(parents=True, exist_ok=True)
    dst_layer.write_text(f"# alignment {name}: adopted on {stamp} from {shown_source(src, output_root)}\n{text}")

    raw = toml_io.read(job.path)
    meta = dict(raw.pop("job"))
    meta["name"] = name
    meta["description"] = (f"{job.name} with the alignment layer {dst_layer.name}"
                           + (f" (was {old.name})" if old else ""))
    meta["layers"] = [os.path.relpath(p, dst_job.parent) for p in layers]
    meta.pop("imported_from", None)
    # the noise scans and bad-trigger lists stay where they were made: the new job reads them from there
    meta["inputs_from"] = list(dict.fromkeys([job.name] + job.inputs_from))
    header = (f"job {name}\nwritten by `wtracker align adopt` on {stamp}: job {job.name} with its alignment layer "
              f"replaced by {dst_layer.name}\nrun with: wtracker <command> <this file> [--run 1,2,4-8 | --run all]")
    docs = {(s, k): BY_PATH[f"{s}.{k}"].doc for s, body in raw.items() if isinstance(body, dict) for k in body
            if f"{s}.{k}" in BY_PATH}
    dst_job.write_text(toml_io.dumps({"job": meta, **raw}, docs=docs, header=header, subtable_keys=_subtables(raw)))
    try:                                                 # the new job must resolve
        from ..config.job import load
        load(dst_job, run=job.runs[0] if job.runs else None)
    except Exception as e:
        dst_layer.unlink()
        dst_job.unlink()
        raise WTrackerError(f"the new job does not resolve, nothing written: {e}") from e
    log(f"alignment layer: {dst_layer}")
    log(f"job:             {dst_job}")
    from ..config import allkeys
    allkeys.refresh(root, log)
    return dst_layer, dst_job


def adopt_in_place(layer_path, job_path, output_root=None, log=print) -> tuple[Path, Path]:
    """Copy the layer to config/alignment/<job>/iter<N>.toml and point the job file at it (alignment_iteration = N;
    the previous job file is backed up). Returns (layer, job) paths."""
    src = Path(layer_path).resolve()
    if not src.is_file():
        raise WTrackerError(f"{src}: no such file")
    check_layer(src)
    job = Job.load(job_path)
    hidden = alignment_overrides(job)
    if hidden:
        raise WTrackerError(f"job {job.name} sets alignment keys above the layers, which would hide the new layer: "
                            f"{hidden}")
    why = in_place_problem(src, job)
    if why:
        raise WTrackerError(f"not adopted into job {job.name}: {why}")
    layers = list(job.layers)
    ialign = [i for i, p in enumerate(layers) if is_alignment_layer(p)]
    if len(ialign) > 1:
        raise WTrackerError(f"job {job.name} has {len(ialign)} alignment layers; adopt expects one")
    n = next_iteration(job, output_root)
    dst_layer = iterations_dir(job) / f"iter{n}.toml"
    old = layers[ialign[0]] if ialign else None
    if ialign:
        layers[ialign[0]] = dst_layer
    else:
        layers.append(dst_layer)
    root = job.path.parent.parent                       # config/
    rel = lambda q: os.path.relpath(q, root)            # noqa: E731
    stamp = time.strftime("%Y-%m-%d %H:%M")
    was = rel(old) if old else "no alignment layer"
    dst_layer.parent.mkdir(parents=True, exist_ok=True)
    dst_layer.write_text(f"# alignment iteration {n} of job {job.name}: adopted on {stamp} from {shown_source(src, output_root)}\n"
                         f"# (the job's alignment before: {was})\n{src.read_text()}")

    raw = toml_io.read(job.path)
    meta = dict(raw.pop("job"))
    meta["layers"] = [os.path.relpath(p, job.path.parent) for p in layers]
    meta["alignment_iteration"] = n
    header = file_header(job.path) + [f"alignment iteration {n} adopted on {stamp} (`wtracker align adopt --in-place`): "
                                      f"{rel(dst_layer)}, was {was}"]
    docs = {(s_, k): BY_PATH[f"{s_}.{k}"].doc for s_, body in raw.items() if isinstance(body, dict) for k in body
            if f"{s_}.{k}" in BY_PATH}
    text = toml_io.dumps({"job": meta, **raw}, docs=docs, header="\n".join(header), subtable_keys=_subtables(raw))
    before = job.path.read_text()
    saved = None
    try:
        saved = backup.write(job.path, text)
        from ..config.job import load
        for run in (job.runs or [job.default_run()]):  # the job must still resolve for every run
            load(job.path, run=run)
    except Exception as e:
        job.path.write_text(before)
        dst_layer.unlink()
        if saved is not None:
            saved.unlink()            # the job file is as it was: no new version to keep
        raise WTrackerError(f"the job does not resolve with the new layer, nothing changed: {e}") from e
    log(f"alignment layer: {dst_layer}")
    log(f"job:             {job.path} (alignment iteration {n}; the previous version: "
        f"{os.path.relpath(saved, root) if saved else '-'})")
    out = f"{Path(output_root) / job.name}" if output_root else f"the output folder of {job.name}"
    log(f"the reconstructions and analyses in {out} were made with the previous alignment: rerun `wtracker reco` "
        f"and `wtracker analyze` (then `wtracker combine`) before the next fit. The fits and the combined pages of "
        f"this iteration go into alignment/iter{n}/ and combine/iter{n}/ there. To go back: `wtracker align rollback "
        f"{job.name} --to {job.alignment_iteration}`")
    from ..config import allkeys
    allkeys.refresh(root, log)
    return dst_layer, job.path


def rollback_plan(job: Job, to: int, output_root=None) -> dict:
    """What `rollback` would do: {"target" (the layer of iteration `to`, or None), "from" (the iteration now),
    "layers", "outputs" (what is deleted: iteration_files above `to`)}; raises WTrackerError when it cannot."""
    if not isinstance(to, int) or isinstance(to, bool) or to < 0:
        raise WTrackerError(f"--to must be a whole number >= 0, not {to!r}")
    its = iterations(job)
    now, problem = job.alignment_iteration, iteration_problem(job)
    k = layer_iteration(job, current_layer(job)) or 0
    if to not in its:
        have = ", ".join(str(n) for n in its) or "none"
        why = (f" (the alignment before the first in-place adopt is not known: alignment/{job.name}/iter1.toml is "
               "missing)" if to == 0 else "")
        raise WTrackerError(f"job {job.name} has no alignment iteration {to} to go back to{why}; its iterations: {have}")
    if not (to < now or (problem and to == k)):
        raise WTrackerError(f"job {job.name} is at alignment iteration {now}: a rollback goes back to an earlier one "
                            f"(0-{now - 1})" if now else f"job {job.name} is at alignment iteration 0 already")
    target = its[to]
    if target is not None and not Path(target).is_file():
        raise WTrackerError(f"the layer of iteration {to}, {target}, does not exist")
    files = iteration_files(job, output_root, above=to)
    return {"target": target, "from": now, **files}


def rollback(job_path, to: int, output_root=None, log=print, dry_run: bool = False) -> dict:
    """Set the job back to its alignment iteration `to` and delete everything of the iterations after it (the user,
    25 Dec 2026): the job's alignment layer becomes that iteration's (iterations()) and alignment_iteration = to,
    nothing else of the job file changes (the user's other edits stay; the previous job file is backed up); the layers
    of the later iterations (iter<N>.toml and their edits) are removed from config/alignment/<job>/ (a copy goes to
    config/.backup/, as for every config file the tools replace) and their outputs, alignment/iter<N>/ and
    combine/iter<N>/ of the job's output, are deleted. The next adopt is iteration to + 1 again. Also sets right a job
    file whose alignment_iteration and layer disagree (iteration_problem). The run folders hold the latest
    reconstruction only and are not touched: rerun reco and analyze. dry_run: only say what would be done. Returns
    rollback_plan()."""
    job = Job.load(job_path)
    root = job.path.parent.parent                       # config/
    rel = lambda q: os.path.relpath(q, root) if q is not None else "no alignment layer"   # noqa: E731
    plan = rollback_plan(job, to, output_root)
    target, cur, now = plan["target"], current_layer(job), job.alignment_iteration
    gone = [f"config/{rel(q)}" for q in plan["layers"]] + [str(q) for q in plan["outputs"]]
    if dry_run:
        log(f"job {job.name}: would go to alignment iteration {to} ({rel(target)}), from {now} ({rel(cur)})")
        log("would delete: " + ("\n  ".join([""] + gone) if gone else "nothing"))
        return plan
    hidden = alignment_overrides(job)
    if hidden:
        raise WTrackerError(f"job {job.name} sets alignment keys above the layers, which would hide the layer: {hidden}")
    layers = list(job.layers)
    ialign = [i for i, p in enumerate(layers) if is_alignment_layer(p)]
    if len(ialign) > 1:
        raise WTrackerError(f"job {job.name} has {len(ialign)} alignment layers; rollback expects one")
    if ialign and target is not None:
        layers[ialign[0]] = Path(target)
    elif ialign:
        layers.pop(ialign[0])
    elif target is not None:
        layers.append(Path(target))
    stamp = time.strftime("%Y-%m-%d %H:%M")
    raw = toml_io.read(job.path)
    meta = dict(raw.pop("job"))
    meta["layers"] = [os.path.relpath(p, job.path.parent) for p in layers]
    if to:
        meta["alignment_iteration"] = to
    else:
        meta.pop("alignment_iteration", None)
    header = file_header(job.path) + [f"alignment rolled back to iteration {to} on {stamp} (`wtracker align rollback`): "
                                      f"{rel(target)}, was {rel(cur)} (iteration {now})"]
    docs = {(s_, k): BY_PATH[f"{s_}.{k}"].doc for s_, body in raw.items() if isinstance(body, dict) for k in body
            if f"{s_}.{k}" in BY_PATH}
    text = toml_io.dumps({"job": meta, **raw}, docs=docs, header="\n".join(header), subtable_keys=_subtables(raw))
    before = job.path.read_text()
    saved = None
    try:
        saved = backup.write(job.path, text)
        from ..config.job import load
        for run in (job.runs or [job.default_run()]):  # the job must still resolve for every run
            load(job.path, run=run)
    except Exception as e:
        job.path.write_text(before)
        if saved is not None:
            saved.unlink()
        raise WTrackerError(f"the job does not resolve with the layer of iteration {to}, nothing changed: {e}") from e
    log(f"job {job.name}: alignment iteration {to} ({rel(target)}), was {now} ({rel(cur)}); the previous job file: "
        f"{os.path.relpath(saved, root) if saved else '-'}")
    import shutil
    for q in plan["layers"]:
        copy = backup.backup(q)
        q.unlink()
        log(f"deleted config/{rel(q)} (a copy: config/{rel(copy)})")
    _git_forget(plan["layers"], log)
    d = iterations_dir(job)
    if d.is_dir() and not any(d.iterdir()):
        d.rmdir()
    for q in plan["outputs"]:
        shutil.rmtree(q)
        log(f"deleted {q}")
    out = f"{Path(output_root) / job.name}" if output_root else f"the output folder of {job.name}"
    log(f"the run folders in {out} hold the latest reconstruction, made with another alignment: rerun `wtracker reco` "
        f"and `wtracker analyze` (then `wtracker combine`) before the next fit (the fits refuse them until then). The next "
        f"adopt into the job becomes iteration {next_iteration(Job.load(job.path), output_root)}")
    return plan
