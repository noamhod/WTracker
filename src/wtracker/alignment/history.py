# WTracker - written by Noam Tal Hod (noam.hod@weizmann.ac.il)
"""Where a job's alignment comes from: the chain of alignment layers behind it, read from their headers, and what the
constants hold. Shown above the command card of `wtracker web` (the user, 24 Dec 2026: which alignment iteration is
in use, of which kind, and on what data it is based, also when one job's alignment is the start of another's).

Every alignment layer says in its leading comments how it was made (the writers below keep to these formats):
    alignment iteration N of job J: adopted on D from SRC      `wtracker align adopt --in-place` (and the line
    (the job's alignment before: X)                             below), followed by the header of the fitted layer
    alignment NAME: adopted on D from SRC                       `wtracker align adopt --as NAME`
    written by `wtracker align chips` on D from job J (layers: ...), runs R    the fitted layers
    axes2align = A, references: R
    written by `wtracker align staves` on D from job J, runs R: stave M moved, stave F fixed
    fit: {json}                                                 the fit record (since 24 Dec 2026): step, job, the
                                                                job's iteration, runs, base layer, cuts, ...
    imported from the old X                                     `wtracker import`
    made by `wtracker web` (new job) on D, block by block:      the new-job form, then "  [ALIGNMENT] from X"
    made by `wtracker web` on D for job J: X with WHAT          an alignment edit saved as a new layer
    edited in `wtracker web` on D: WHAT                         an alignment edit saved into the layer
The base of a layer (the one it was made from) is followed until a layer has none, or after MAX_DEPTH.

The four parts of the alignment (the user's words): single-stave (the per-chip dx, dy, dz, theta of `align chips`),
cross-staves (the rigid stave move of `align staves`), tilts (the per-chip tiltx, tilty of `align chips` with tilt
axes) and global (GLOBALIGNMENT, set by hand).
"""
from __future__ import annotations

import json
import os
import re
import time
from pathlib import Path

from .adopt import file_header, is_alignment_layer

PARTS = ("single-stave", "cross-staves", "tilts", "global")
CHIP_PARS = ("dx", "dy", "dz", "theta")
TILT_PARS = ("tiltx", "tilty")
STAVE_PARS = ("deltax", "deltay", "deltaz", "deltathetax", "deltathetay", "deltathetaz")
GLOBAL_PARS = ("global_corr_thetax", "global_corr_thetay", "global_corr_thetaz", "global_corr_dx", "global_corr_dy",
               "global_corr_dz")
MAX_DEPTH = 30

_ADOPT_IN = re.compile(r"alignment iteration (\d+) of job (\S+): adopted on (\S+ \S+) from (.+)$")
_BEFORE = re.compile(r"\(the job's alignment before: (.+)\)$")
_ADOPT_AS = re.compile(r"alignment (\S+): adopted on (\S+ \S+) from (.+)$")
_CHIPS = re.compile(r"written by `wtracker align chips` on (\S+ \S+) from job (\S+) \(layers: ([^)]*)\), runs (.+)$")
_AXES = re.compile(r"axes2align = (\S+), references: (.+)$")
_STAVES = re.compile(r"written by `wtracker align staves` on (\S+ \S+) from job (\S+), runs ([^:]+): stave (\S+) moved, "
                     r"stave (\S+) fixed$")
_FIT = re.compile(r"fit: (\{.*\})$")
_IMPORT = re.compile(r"imported from the old (.+)$")
_NEWJOB = re.compile(r"made by `wtracker web` \(new job\) on (\S+ \S+), block by block:$")
_BLOCK = re.compile(r"\s*\[(ALIGNMENT|GLOBALIGNMENT)\] (.+)$")
_MADE = re.compile(r"made by `wtracker web` on (\S+ \S+) for job (\S+): (\S+) with (.+)$")
_EDIT = re.compile(r"edited in `wtracker web` on (\S+ \S+): (.+)$")


# ------------------------------------------------------------------------------------------------ writing
def fit_record(cfg, step: str, runs, **extra) -> str:
    """The "fit: {json}" header line of a fitted layer: what history() reads back (the job's alignment layer it
    started from, relative to the config folder, and the iteration of the job then)."""
    job = cfg.job
    base = None
    if job is not None:
        al = [p for p in job.layers if is_alignment_layer(p)]
        if al:
            base = os.path.relpath(al[-1], job.path.parent.parent)
    rec = {"step": step, "job": job.name if job else None, "iteration": getattr(job, "alignment_iteration", 0),
           "runs": [int(r) for r in runs], "base": base, "date": time.strftime("%Y-%m-%d %H:%M"),
           "tracks": cfg["alignment_stave_tracks"], "stave_id": cfg["alignment_stave"],
           "cuts": {"cut_chi2dof": list(cfg["cut_chi2dof"]), "cut_maxcls": cfg["cut_maxcls"]},
           "set": {k.split(".", 1)[1]: cfg.values.get(k.split(".", 1)[1]) for k, src in cfg.sources.items()
                   if src == "--set" and k.startswith("CUTS.")}, **extra}
    return "fit: " + json.dumps(rec, separators=(", ", ": "), default=str)


# ------------------------------------------------------------------------------------------------ reading
def axes_parts(axes: str) -> list[str]:
    blocks = re.findall(r"theta|tiltx|tilty|x|y|z", axes or "")
    out = []
    if any(b in ("x", "y", "z", "theta") for b in blocks):
        out.append("single-stave")
    if any(b in TILT_PARS for b in blocks):
        out.append("tilts")
    return out


def edit_parts(what: str) -> list[str]:
    """The parts an editor change touches, from its description (e.g. "ALIGNMENT.misalignment: ALPIDE_1.dx = 0.0")."""
    out = []
    if re.search(r"\.(dx|dy|dz|theta) =", what):
        out.append("single-stave")
    if re.search(r"ALIGNMENT\.(" + "|".join(STAVE_PARS + ("stavepivot",)) + r")\b", what):
        out.append("cross-staves")
    if re.search(r"\.(tiltx|tilty) =", what):
        out.append("tilts")
    if "GLOBALIGNMENT." in what:
        out.append("global")
    return out


def compact_runs(runs) -> str:
    runs = sorted({int(r) for r in runs})
    out, i = [], 0
    while i < len(runs):
        j = i
        while j + 1 < len(runs) and runs[j + 1] == runs[j] + 1:
            j += 1
        out.append(f"{runs[i]}" if j == i else f"{runs[i]},{runs[j]}" if j == i + 1 else f"{runs[i]}-{runs[j]}")
        i = j + 1
    return ",".join(out)


def _runs_of(text: str) -> list[int]:
    return [int(x) for x in re.findall(r"\d+", text)]


def src_iteration(src: str) -> int | None:
    """The iteration a fit output started from, from its folder: .../alignment/iter<N>/<fit>/ -> N, .../alignment/<fit>/ -> 0."""
    parts = Path(src).parts
    if "alignment" not in parts:
        return None
    rest = parts[len(parts) - 1 - parts[::-1].index("alignment") + 1:]
    m = re.fullmatch(r"iter(\d+)", rest[0]) if len(rest) > 2 else None
    return int(m.group(1)) if m else 0


def fit_label(fit: dict) -> str:
    """A fit in words: 'chip fit (xyztheta, reference ALPIDE_0) on runs 1304-1310 of job J at its iteration 1'."""
    if fit["step"] == "staves":
        what = f"stave fit (stave {fit.get('moved', '?')} moved, stave {fit.get('fixed', '?')} fixed, cross-stave tracks)"
    else:
        ref = ", ".join(fit.get("ref") or []) or "none"
        trk = {"single": "single-stave tracks" + (f" of stave {fit['stave_id']}" if fit.get("stave_id", -1) != -1 else ""),
               "cross": "cross-stave tracks"}.get(fit.get("tracks"), "")
        what = f"chip fit ({fit.get('axes', '?')}, reference {ref}" + (f", {trk}" if trk else "") + ")"
    data = f" on runs {compact_runs(fit['runs'])}" if fit.get("runs") else ""
    data += f" of job {fit['job']}" if fit.get("job") else ""
    if fit.get("iteration") is not None:
        data += f" at its iteration {fit['iteration']}"
    cuts = fit.get("set") or {}
    if cuts:
        data += " with " + ", ".join(f"{k} = {v}" for k, v in cuts.items()) + " for the fit"
    return what + data + (f", {fit['date']}" if fit.get("date") else "")


def parse_header(lines: list[str]) -> dict:
    """The facts of one layer header: {"adopt": {...}, "fit": {...}, "made": {...}, "edits": [...], "import": text,
    "base_hint": ...} (only those present)."""
    out: dict = {"edits": []}
    fit: dict = {}
    newjob = None
    for line in lines:
        line = line.rstrip()
        if (m := _ADOPT_IN.match(line)) and "adopt" not in out:
            out["adopt"] = {"iteration": int(m.group(1)), "job": m.group(2), "date": m.group(3), "src": m.group(4)}
        elif (m := _BEFORE.match(line)) and "before" not in out:
            out["before"] = m.group(1)
        elif (m := _ADOPT_AS.match(line)) and "adopt" not in out:
            out["adopt"] = {"name": m.group(1), "date": m.group(2), "src": m.group(3)}
        elif (m := _FIT.match(line)) and "record" not in fit:
            try:
                fit.update(json.loads(m.group(1)))
                fit["record"] = True
            except ValueError:
                pass
        elif (m := _CHIPS.match(line)) and "step" not in fit:
            fit.update(step="chips", date=m.group(1), job=m.group(2), layers=m.group(3), runs=_runs_of(m.group(4)))
        elif (m := _AXES.match(line)) and "axes" not in fit:
            fit.update(axes=m.group(1), ref=[] if m.group(2).strip() == "none" else [x.strip() for x in m.group(2).split(",")])
        elif (m := _STAVES.match(line)) and "step" not in fit:
            fit.update(step="staves", date=m.group(1), job=m.group(2), runs=_runs_of(m.group(3)), moved=m.group(4),
                       fixed=m.group(5))
        elif (m := _IMPORT.match(line)) and "import" not in out:
            out["import"] = m.group(1)
        elif (m := _NEWJOB.match(line)) and "made" not in out:
            newjob = out["made"] = {"date": m.group(1), "blocks": {}}
        elif newjob is not None and (m := _BLOCK.match(line)):
            newjob["blocks"][m.group(1)] = m.group(2)
        elif (m := _MADE.match(line)) and "made" not in out:
            out["made"] = {"date": m.group(1), "job": m.group(2), "src": m.group(3), "what": m.group(4)}
        elif m := _EDIT.match(line):
            out["edits"].append({"date": m.group(1), "what": m.group(2)})
    if fit.get("step"):
        if fit.get("iteration") is None and out.get("adopt", {}).get("src"):
            fit["iteration"] = src_iteration(out["adopt"]["src"])
        out["fit"] = fit
    return out


def _resolve(ref: str | None, config_dir: Path, fit: dict | None = None) -> Path | None:
    """A layer named in a header (relative to the config folder, absolute, or the bare file name of the fit's
    "layers:" list) as a file, or None."""
    if not ref or ref == "no alignment layer":
        return None
    p = Path(ref)
    for q in ([p] if p.is_absolute() else [config_dir / p, config_dir / "alignment" / p]):
        if q.is_file():
            return q
    if fit is not None and re.fullmatch(r"iter\d+\.toml", p.name) and fit.get("job"):
        q = config_dir / "alignment" / fit["job"] / p.name
        return q if q.is_file() else None
    return None


def _base_of(h: dict, config_dir: Path) -> Path | None:
    fit = h.get("fit")
    if fit and fit.get("record"):
        return _resolve(fit.get("base"), config_dir)
    if "before" in h:                                   # in-place adopt: the job's alignment then
        return _resolve(h["before"], config_dir)
    if fit and fit.get("layers"):                       # an older fit header: the last file of its layers
        return _resolve(fit["layers"].split(",")[-1].strip(), config_dir, fit)
    made = h.get("made")
    if made:
        if "src" in made:
            return _resolve(made["src"], config_dir)
        src = made["blocks"].get("ALIGNMENT", "")
        if src.startswith("from "):
            return _resolve(src[5:].strip(), config_dir)
    return None


def _owner(path: Path, config_dir: Path, h: dict) -> tuple[str | None, int | None]:
    """(the job whose alignment the layer is, its iteration there)."""
    rel = path.resolve().relative_to(config_dir.resolve()) if path.resolve().is_relative_to(config_dir.resolve()) else None
    if rel is not None and len(rel.parts) == 3 and rel.parts[0] == "alignment" and (m := re.fullmatch(r"iter(\d+)", rel.stem)):
        return rel.parts[1], int(m.group(1))
    a = h.get("adopt", {})
    if "iteration" in a:
        return a["job"], a["iteration"]
    if "name" in a:
        return a["name"], None
    if h.get("made", {}).get("job"):
        return h["made"]["job"], None
    if (config_dir / "jobs" / f"{path.stem}.toml").is_file():
        return path.stem, None
    return None, None


def _origin(h: dict) -> tuple[str, list[str]]:
    """How the layer was made, in words, and the parts it set itself (a copy sets none)."""
    fit, parts = h.get("fit"), []
    if fit:
        parts = axes_parts(fit.get("axes", "")) if fit["step"] == "chips" else ["cross-staves"]
    if "adopt" in h and fit:
        a = h["adopt"]
        how = (f"iteration {a['iteration']} adopted on {a['date']}" if "iteration" in a else f"adopted on {a['date']}")
        text = f"{how}: the {fit_label(fit)}"
    elif fit:
        text = f"the {fit_label(fit)}"
    elif "adopt" in h:
        text = f"adopted on {h['adopt']['date']} from {h['adopt']['src']}"
    elif "import" in h:
        text, parts = f"imported from the old {h['import']}", list(PARTS)
    elif "made" in h and "blocks" in h["made"]:
        b = h["made"]["blocks"]
        text = f"made with a new job on {h['made']['date']} ({'; '.join(f'[{k}] {v}' for k, v in b.items()) or 'blocks unknown'})"
        parts = [p for p, sec in (("single-stave", "ALIGNMENT"), ("cross-staves", "ALIGNMENT"), ("tilts", "ALIGNMENT"),
                                  ("global", "GLOBALIGNMENT")) if not b.get(sec, "").startswith("from ")]
    elif "made" in h:
        m = h["made"]
        text, parts = f"made in the web editor on {m['date']} for job {m['job']}: {m['src']} with {m['what']}", edit_parts(m["what"])
    else:
        text = "no record of how it was made"
    for e in h["edits"]:
        parts += [p for p in edit_parts(e["what"]) if p not in parts]
    if h["edits"]:
        text += "; edited in the web editor on " + ", ".join(e["date"] for e in h["edits"])
    return text, parts


def history(layer: Path, config_dir: Path) -> list[dict]:
    """The chain of layers behind `layer`, newest first: [{"file" (relative to the config folder), "owner",
    "iteration", "origin" (in words), "parts" (set by this layer itself), "fit" (or None), "edits"}]."""
    config_dir = Path(config_dir)
    out, seen, p = [], set(), Path(layer)
    while p is not None and p.is_file() and p.resolve() not in seen and len(out) < MAX_DEPTH:
        seen.add(p.resolve())
        h = parse_header(file_header(p))
        owner, it = _owner(p, config_dir, h)
        origin, parts = _origin(h)
        try:
            rel = p.resolve().relative_to(config_dir.resolve()).as_posix()
        except ValueError:
            rel = str(p)
        out.append({"file": rel, "owner": owner, "iteration": it, "origin": origin, "parts": parts,
                    "fit": h.get("fit"), "edits": h["edits"]})
        p = _base_of(h, config_dir)
    return out


# ------------------------------------------------------------------------------------------------ the constants
def _nonzero(x) -> bool:
    try:
        return abs(float(x)) > 0
    except (TypeError, ValueError):
        return False


def contents(cfg) -> dict:
    """What the job's constants hold, per part: {part: text}."""
    v, staves = cfg.values, cfg["staves"]
    mis = v.get("misalignment") or {}
    dets = list(cfg["detectors"])
    moved = [d for d in dets if any(_nonzero((mis.get(d) or {}).get(k)) for k in CHIP_PARS)]
    tilted = [d for d in dets if any(_nonzero((mis.get(d) or {}).get(k)) for k in TILT_PARS)]
    out = {"single-stave": (f"{len(moved)} of {len(dets)} chips moved" + (f" (at zero: {', '.join(d for d in dets if d not in moved)})"
                                                                         if moved and len(moved) < len(dets) else "")
                            if moved else "none (all zero)"),
           "tilts": f"{len(tilted)} of {len(dets)} chips tilted" if tilted else "none"}
    if len(staves) < 2:
        out["cross-staves"] = "- (one stave)"
    else:
        mv = sorted({s for k in STAVE_PARS for s, x in (v.get(k) or {}).items() if _nonzero(x)})
        out["cross-staves"] = (f"stave {', '.join(str(s) for s in mv)} moved" if mv else "none (no stave move)")
    g = [k.replace("global_corr_", "") for k in GLOBAL_PARS if _nonzero(v.get(k))]
    out["global"] = f"{', '.join(g)} set" if g else "none"
    return out


def status(job, cfg, config_dir: Path) -> dict:
    """The alignment of a job for the page: {"layer", "iteration" (the job's), "owner", "owner_iteration", "own",
    "problem" (adopt.iteration_problem, or None), "headline", "parts": [{"part", "value", "by"}], "chain": [history
    entries], "overrides": [...]}."""
    from .adopt import alignment_overrides, iteration_problem, iterations
    config_dir = Path(config_dir)
    al = [p for p in job.layers if is_alignment_layer(p)]
    it = getattr(job, "alignment_iteration", 0)
    problem = iteration_problem(job)
    if not al:
        return {"layer": None, "iteration": it, "own": True, "problem": problem, "headline": "no alignment layer (every "
                "constant from the other layers or the defaults)", "parts": [], "chain": [], "overrides": alignment_overrides(job)}
    layer = al[-1]
    chain = history(layer, config_dir)
    top = chain[0] if chain else {"file": str(layer), "owner": None, "iteration": None}
    owner, oit = top["owner"], top["iteration"]
    own = owner in (None, job.name)
    used = {c["iteration"] for c in chain if c["owner"] == job.name and c["iteration"] is not None}
    idle = [n for n in iterations(job) if n >= 1 and n != it and n not in used]
    if problem:
        headline = f"unclear: the job file says iteration {it}, but its layer is {top['file']} (see below)"
    elif own:
        headline = f"iteration {it} of this job" if it else "iteration 0 of this job (its first alignment)"
        if idle:
            headline += (f"; its iteration{'s' if len(idle) > 1 else ''} {', '.join(map(str, idle))} "
                         f"{'are' if len(idle) > 1 else 'is'} kept but not in use")
    else:
        headline = (f"the alignment of job {owner}" + (f" (its iteration {oit})" if oit else "")
                    + f"; this job is at its own iteration {it}")
    have = contents(cfg)
    parts = []
    for part in PARTS:
        by = next((c for c in chain if part in c["parts"]), None)
        value = have.get(part, "")
        empty = value.startswith(("none", "-"))
        parts.append({"part": part, "value": value,
                      "by": (f"{by['file']}: {by['origin']}" if by is not None and not empty else "")})
    return {"layer": top["file"], "iteration": it, "owner": owner, "owner_iteration": oit, "own": own, "problem": problem,
            "headline": headline, "parts": parts, "chain": chain, "overrides": alignment_overrides(job)}
