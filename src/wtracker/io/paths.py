# WTracker - written by Noam Tal Hod (noam.hod@weizmann.ac.il)
"""Where a run's input is, and where its outputs go.

Outputs: <output_root>/<job>/<run folder>/ with the old file names, so the old downstream scripts can read them:
    <stem>_<i>.pkl                         the event store, one stream per worker
    <stem>_multiprocess_histograms.root    the reconstruction histograms (one directory per chip)
    config_used/<stem>_config.pkl          the configuration map used (and config_used/<stem>_config.json)
    config_used/<stem>_analysis.json       the configuration map of the analysis (its cuts made <stem>_alltrks.pkl)
    beam_quality/<stem>_BadTriggers.pkl    the bad-trigger list (E320 beam runs; from the beam-quality step)
    <stem>_noise.root                      the noise scan (from the noise step)
    event_displays/
<stem> is the raw file name without .root (e.g. tree_Run943).

A job that iterates its alignment in place (`wtracker align adopt --in-place`, [job] alignment_iteration = N) keeps
the fits and the combined pages of each iteration apart, in <output_root>/<job>/alignment/iter<N>/ and
<output_root>/<job>/combine/iter<N>/ (iter_dir); its run folders hold the latest reconstruction only, and
stale_alignment() tells when they were made with another alignment than the job's.
"""
from __future__ import annotations

import json
from pathlib import Path

from ..errors import WTrackerError
from ..config.facilities import run_folder
from .runs import facility_of, format_run_number, run_from_file


def find_raw_file(inputfile, file_per_shot=False) -> Path:
    """The raw file. The old reconstruction moved each input into <dir>/run_<N>/, so if the catalog path does not
    exist the file is looked for there."""
    p = Path(inputfile).expanduser()
    if p.exists():
        return p
    if not p.is_absolute():
        raise WTrackerError(f"input file {p} is relative: set data_root (local.toml or WTRACKER_DATA_ROOT)")
    try:
        folder = format_run_number(run_from_file(p.name, file_per_shot), facility_of(str(p)))
    except (ValueError, WTrackerError):
        folder = ""
    q = p.parent / folder / p.name if folder else None
    if q is not None and q.exists():
        return q
    raise WTrackerError(f"input file not found: {p}" + (f" (nor {q})" if q else ""))


class RunPaths:
    def __init__(self, output_root, job_name: str, run: int, raw: Path, digits, hfilesufx: str, inputs_from=()):
        """digits: the facility's run_digits (cfg["run_digits"]): run_<N> padded to (below run 1000, from 1000 on)
        digits; None: run_<N> unpadded."""
        self.raw = Path(raw)
        self.stem = self.raw.name.removesuffix(".root")
        self.folder = run_folder(run, digits) if digits else f"run_{run}"
        self.dir = Path(output_root) / job_name / self.folder
        self.hfilesufx = hfilesufx
        # the run folders of other jobs (the [job] entry inputs_from) where the noise scan and the bad-trigger list are
        # looked for when this job has none of its own
        self.input_dirs = [Path(output_root) / j / self.folder for j in inputs_from]

    def events(self, i) -> Path:
        return self.dir / f"{self.stem}_{i}.pkl"

    def event_files(self) -> list[Path]:
        return sorted(self.dir.glob(f"{self.stem}_[0-9]*.pkl"), key=lambda p: int(p.stem.rsplit("_", 1)[1]))

    @property
    def histograms(self) -> Path:
        return self.dir / f"{self.stem}{self.hfilesufx}.root"

    @property
    def config_used(self) -> Path:
        return self.dir / "config_used" / f"{self.stem}_config.pkl"

    @property
    def analysis_used(self) -> Path:
        return self.dir / "config_used" / f"{self.stem}_analysis.json"

    @property
    def bad_triggers(self) -> Path:
        return self.dir / "beam_quality" / f"{self.stem}_BadTriggers.pkl"

    @property
    def noise(self) -> Path:
        return self.dir / f"{self.stem}_noise.root"

    @property
    def displays(self) -> Path:
        return self.dir / "event_displays"

    def display_page(self, trigger, tag="") -> Path:
        """The page of one event display: tag "" for the reconstruction (all fitted tracks), "offline" for the
        analysis (the selected tracks)."""
        name = self.stem.replace("tree_", "")  # the old names: event_displays/Run943_<trigger>.html
        return self.displays / (f"{name}_{tag}_{trigger}.html" if tag else f"{name}_{trigger}.html")

    def find_input(self, own: Path, legacy_name: str) -> Path | None:
        """An input made by an earlier step: in this run's output folder, else in the same run folder of the jobs of
        inputs_from (in their order), else where the old code put it (read only): next to the raw file, or in the run
        folder next to it (<raw dir>/run_<N>/)."""
        if own.exists():
            return own
        rel = own.relative_to(self.dir)
        for d in self.input_dirs:
            if (d / rel).exists():
                return d / rel
        for old in (self.raw.parent / legacy_name, self.raw.parent / self.folder / legacy_name):
            if old.exists():
                return old
        return None


def iter_dir(base, job) -> Path:
    """base/iter<N>/ for a job at alignment iteration N >= 1 (see the module docstring), else base. Refuses a job
    file whose alignment_iteration and alignment layer disagree (the outputs would go into another iteration's folder)."""
    n = getattr(job, "alignment_iteration", 0) if job is not None else 0
    if job is not None and hasattr(job, "layers") and hasattr(job, "path"):
        from ..alignment.adopt import iteration_problem
        why = iteration_problem(job)
        if why:
            raise WTrackerError(f"job {job.name}: {why}")
    return Path(base) / f"iter{n}" if n else Path(base)


def _plain(v):
    """A value as the reconstruction wrote it into config_used/<stem>_config.json."""
    if isinstance(v, dict):
        return {str(k): _plain(x) for k, x in v.items()}
    if isinstance(v, (list, tuple)):
        return [_plain(x) for x in v]
    if isinstance(v, (str, int, float, bool)) or v is None:
        return v
    return str(v)


def stale_alignment(cfg, paths: RunPaths) -> list[str]:
    """Why the run's outputs do not match cfg's alignment ([] when they do, or when the reconstruction left no record,
    e.g. outputs of the old code): the alignment keys whose value in its reconstruction (config_used/<stem>_config.json)
    differs from cfg's, and an analysis older than the reconstruction. The alignment fits add their result to cfg's
    constants, so on such outputs they would count the earlier iteration twice."""
    from ..config.schema import SCHEMA
    f = paths.config_used.with_suffix(".json")
    if not f.exists():
        return []
    used = json.loads(f.read_text()).get("config", {})
    out = [f"{k.section}.{k.name}" for k in SCHEMA if k.layer == "alignment"
           and json.loads(json.dumps(_plain(cfg.map.get(k.name)))) != used.get(k.name)]
    out = [f"the reconstruction was made with another {', '.join(out)}"] if out else []
    trk = paths.dir / f"{paths.stem}_alltrks.pkl"
    if trk.exists() and trk.stat().st_mtime < f.stat().st_mtime:
        out.append("the analysis is older than the reconstruction")
    return out


# ------------------------------------------------------------------------------------------------ the cuts again
# combine and the alignment fits read the tracks the analysis kept (<stem>_alltrks.pkl) and apply the CUTS of their
# own configuration to them again (the user, 24 Dec 2026), so a cut can be narrowed there without a new analysis, but
# not widened: the tracks it would add back are not in the file.
# the cuts that act in the analysis only (combine cannot apply a change of them)
ANALYSIS_ONLY_CUTS = ("cut_allow_shared_clusters", "cut_allow_shared_clusters_iterative",
                      "cut_allow_multiple_trks_per_tunnel", "cut_bdt", "cut_bdt_model", "cut_bdt_wp")
# switched-on shapes that must stay exactly as they were (no containment test)
_SAME_WHEN_ON = {"cut_spot": ("cut_spot_xcenter", "cut_spot_ycenter", "cut_spot_radius_x", "cut_spot_radius_y"),
                 "cut_RoI_spot": ("cut_RoI_spot_xcenter", "cut_RoI_spot_ycenter", "cut_RoI_spot_radius_x",
                                  "cut_RoI_spot_radius_y", "cut_RoI_spot_theta_deg")}


def write_analysis_record(cfg, paths: "RunPaths") -> None:
    """The configuration of the analysis, next to the reconstruction's (loosened_cuts reads its cuts)."""
    import time
    paths.analysis_used.parent.mkdir(parents=True, exist_ok=True)
    paths.analysis_used.write_text(json.dumps({"job": str(cfg.job.path) if cfg.job else None, "run": cfg.run,
                                               "written": time.strftime("%Y-%m-%d %H:%M:%S"),
                                               "config": _plain(dict(cfg.map))}, indent=1))


def loosened_cuts(cur: dict, used: dict) -> list[str]:
    """The cuts that cur (a configuration map) widens or changes w.r.t. used (the map of the analysis that made the
    track file): [] when cur only narrows them. Keys the record lacks are not compared."""
    cur = json.loads(json.dumps(_plain({k: cur.get(k) for k in used})))
    out = []

    def on(m, k):
        return bool(m.get(k))
    if "cut_chi2dof" in used:
        (a, b), (A, B) = cur["cut_chi2dof"], used["cut_chi2dof"]
        if a < A or b > B:
            out.append(f"CUTS.cut_chi2dof {[a, b]} reaches outside the analysis window {[A, B]}")
    if "cut_maxcls" in used and cur["cut_maxcls"] > used["cut_maxcls"]:
        out.append(f"CUTS.cut_maxcls {cur['cut_maxcls']:g} is above the analysis value {used['cut_maxcls']:g}")
    for k in ANALYSIS_ONLY_CUTS:
        if k in used and cur.get(k) != used[k] and (on(used, "cut_bdt") or on(cur, "cut_bdt") or not k.startswith("cut_bdt_")):
            out.append(f"CUTS.{k} = {cur.get(k)} differs from the analysis value {used[k]} (it acts in the analysis only)")
    if "cut_allow_negative_yz_slope" in used and not used["cut_allow_negative_yz_slope"] and cur["cut_allow_negative_yz_slope"]:
        out.append("CUTS.cut_allow_negative_yz_slope is on, but the analysis removed those tracks")
    for k in ("cut_windowaprtr", "cut_flangeaprtr", "cut_dipoleaprtr", "cut_theta2", "cut_strip", "cut_spot",
              "cut_RoI_spot", "cut_dk_algn", "cut_antidk_algn"):
        if on(used, k) and not on(cur, k):
            out.append(f"CUTS.{k} is off, but the analysis applied it")
    if on(used, "cut_theta2") and on(cur, "cut_theta2") and cur["cut_theta2_max"] > used["cut_theta2_max"]:
        out.append(f"CUTS.cut_theta2_max {cur['cut_theta2_max']:g} is above the analysis value {used['cut_theta2_max']:g}")
    if on(used, "cut_strip") and on(cur, "cut_strip"):
        for ax in ("x", "y"):
            c, w = cur[f"cut_strip_{ax}center"], cur[f"cut_strip_{ax}width"]
            C, W = used[f"cut_strip_{ax}center"], used[f"cut_strip_{ax}width"]
            if c - w < C - W or c + w > C + W:
                out.append(f"the strip in {ax} ({c:g} +- {w:g}) reaches outside the analysis strip ({C:g} +- {W:g})")
    for sw, keys in _SAME_WHEN_ON.items():
        if on(used, sw) and on(cur, sw):
            changed = [k for k in keys if cur.get(k) != used.get(k)]
            if changed:
                out.append(f"CUTS.{', '.join(changed)} changed since the analysis applied {sw}")
    for sw, inside in (("cut_dk_algn", True), ("cut_antidk_algn", False)):
        if on(used, sw) and on(cur, sw):
            if cur["cut_dk_algn_det"] != used["cut_dk_algn_det"]:
                out.append(f"CUTS.cut_dk_algn_det changed since the analysis applied {sw}")
                continue
            for ax in ("x", "y"):
                lo, hi = cur[f"cut_dk_algn_d{ax}min"], cur[f"cut_dk_algn_d{ax}max"]
                LO, HI = used[f"cut_dk_algn_d{ax}min"], used[f"cut_dk_algn_d{ax}max"]
                if (inside and (lo < LO or hi > HI)) or (not inside and (lo > LO or hi < HI)):
                    out.append(f"the {sw} window in {ax} [{lo:g}, {hi:g}] {'reaches outside' if inside else 'does not cover'} "
                               f"the analysis window [{LO:g}, {HI:g}]")
    return out


def cuts_vs_analysis(cfg, paths: "RunPaths") -> tuple[list[str], str | None]:
    """(loosened_cuts of cfg against the run's analysis, the record compared with: "analysis", "reconstruction" for
    an analysis that left no record (made before 24 Dec 2026; the reconstruction's configuration is then the best
    guess) or None without either)."""
    for f, what in ((paths.analysis_used, "analysis"), (paths.config_used.with_suffix(".json"), "reconstruction")):
        if f.exists():
            return loosened_cuts(dict(cfg.map), json.loads(f.read_text()).get("config", {})), what
    return [], None
