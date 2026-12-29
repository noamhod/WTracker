# WTracker - written by Noam Tal Hod (noam.hod@weizmann.ac.il)
"""The ``wtracker`` command line.

    wtracker config import-legacy OLD.txt --name NAME [--setup S --profile P --alignment A --catalog C]
    wtracker config show JOB [--run N] [--set SECTION.key=value ...] [--key K ...] [--sources]
    wtracker config validate JOB [--run RUNS | --all-runs]
    wtracker config docs [--out docs/configuration.md]
    wtracker config allkeys [--out config/keys.toml]
    wtracker runs list JOB
    wtracker runs add JOB --new | --run RUNS [--file F]
    wtracker runs remove JOB --run RUNS [--from-catalog]
    wtracker reco JOB [--run RUNS] [--set SECTION.key=value ...] [--workers K] [--first F] [--nmax N]
    wtracker analyze JOB [--run RUNS] [--set ...] [--no-waves] [--eudaq] [--toys]
    wtracker summary JOB [--run RUNS] [--set ...]
    wtracker noise JOB [--run RUNS] [--set ...] [--nmax N] [--force]
    wtracker combine JOB [--run RUNS] [--name NAME] [--tracks-per-run N] [--set CUTS.key=value ...]
    wtracker align chips JOB [--run RUNS] [--ref ALPIDE_k] [--name NAME] [--tracks-per-run N] [--set ...]
    wtracker align staves JOB [--run RUNS] [--stave 1] [--name NAME] [--sigma MM] [--trim F] [--set ...]
    wtracker align adopt LAYER JOB (--in-place | --as NAME) [--output-root DIR]
    wtracker align rollback JOB --to N [--dry-run] [--output-root DIR]
    wtracker mc GEN.json --job JOB [--out F] [--seed N] [--nevents N]
    wtracker e320 beam-quality JOB [--run RUNS] [--first F] [--last L] [--no-pvs] [--maxocc N] [--hits] [--force]
    wtracker e320 bpms JOB [--run RUNS] [--first F] [--last L]
    wtracker bdt (features | train | test | validate | plot) SPEC [--force]
    wtracker eli sync RAW... --outdir DIR [--detevtlib V] [--refstave 0] [--window MS] [--minrun N] [--force]
    wtracker wlab convert RAW... --outdir DIR [--run N] [--detevtlib V] [--force]
    wtracker displays serve (DIR | JOB [--run RUNS]) [--port P]
    wtracker displays index (DIR | JOB [--run RUNS])
    wtracker displays gif EVENT.html [--out F] [--frames N] [--ms MS] [--scale S] ...
    wtracker web [--port 8765]

JOB is a job file, or the name of one in config/jobs/.
RUNS is a comma-separated list of runs of the job's catalog, with A-B for every run from A to B:
--run 1,2,4-8,11-15,20,21. --run all (and no --run) is the job's run list. See docs/quick_operation.md.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

from . import __version__
from .errors import WTrackerError


def _jsonable(v):
    if isinstance(v, dict):
        return {str(k): _jsonable(x) for k, x in v.items()}
    if isinstance(v, (list, tuple)):
        return [_jsonable(x) for x in v]
    return v


def _job(name) -> str:
    """A job file path, or the name of a job in config/jobs/."""
    p = Path(name)
    if p.exists() or p.suffix == ".toml" or "/" in name:
        return name
    from .settings import REPO
    q = REPO / "config" / "jobs" / f"{name}.toml"
    return str(q) if q.exists() else name


# ----------------------------------------------------------------------------- config
def cmd_import_legacy(a) -> int:
    from .config import legacy
    imp = legacy.import_file(a.old, facility=a.facility)
    root = Path(a.config_root)
    job = legacy.write_imported(imp, root, a.name, setup=a.setup, profile=a.profile, alignment=a.alignment,
                                catalog=a.catalog, runs=_run_numbers(a.runs) if a.runs else None,
                                overwrite=a.overwrite)
    for w in imp.warnings:
        print("WARNING:", w)
    print(f"wrote {job} ({len(imp.runs)} runs in the catalog)")
    from .config import allkeys
    allkeys.refresh(root)
    return 0


def cmd_show(a) -> int:
    from .config import Job, load
    run = a.run
    if run is None:
        run = Job.load(a.job).default_run()
        if run is not None:
            print(f"(resolved for run {run}, the job's first run; --run N for another)", file=sys.stderr)
    cfg = load(a.job, run=run, set_items=a.set, quiet=False)
    from .config.schema import BY_PATH
    from .errors import ConfigError
    keys = []
    for k in a.key or list(cfg):
        k = BY_PATH[k].name if k in BY_PATH else k  # SECTION.key or key
        if k not in cfg:
            raise ConfigError(f"no key {k!r} (see docs/configuration.md)")
        keys.append(k)
    out = {k: _jsonable(cfg[k]) for k in keys}
    if a.sources:
        from .config.schema import BY_NAME
        for k in keys:
            src = cfg.sources.get(BY_NAME[k].path, "derived") if k in BY_NAME else "derived"
            src = src.replace(str(Path(a.job).resolve().parents[2]) + "/", "")
            print(f"{k} = {json.dumps(out[k])}    # {src}")
    else:
        print(json.dumps(out, indent=1))
    return 0


def cmd_validate(a) -> int:
    from .config import Job, load
    job = Job.load(a.job)
    from .config import runspec
    if a.all_runs and a.run:
        raise WTrackerError("--run or --all-runs, not both")
    runs = sorted(job.catalog.runs) if (a.all_runs and job.catalog) else (runspec.select(a.run, job) if (a.run or job.runs) else [None])
    bad = 0
    for run in runs:
        try:
            cfg = load(a.job, run=run)
            print(f"run {run}: OK ({len(cfg)} keys){'; ' + '; '.join(cfg.warnings) if cfg.warnings else ''}")
        except WTrackerError as e:
            bad += 1
            print(f"run {run}: ERROR {e}")
    return 1 if bad else 0


def cmd_allkeys(a) -> int:
    from .config.allkeys import all_keys_toml
    from .settings import REPO
    cdir = Path(a.config_dir) if a.config_dir else REPO / "config"
    out = Path(a.out) if a.out else cdir / "keys.toml"
    out.write_text(all_keys_toml(cdir))
    print(f"wrote {out}")
    return 0


def cmd_docs(a) -> int:
    from .config.docs import reference_markdown
    text = reference_markdown()
    if a.out:
        Path(a.out).write_text(text)
        print(f"wrote {a.out}")
    else:
        print(text)
    return 0


def cmd_runs_list(a) -> int:
    from .config import Job
    job = Job.load(a.job)
    if job.catalog is None:
        print("the job has no run catalog")
        return 1
    for run, e in sorted(job.catalog.runs.items()):
        mark = "*" if run in job.runs else " "
        ov = f"  overrides: {', '.join(f'{s}.{k}' for s, b in e.overrides.items() for k in b)}" if e.overrides else ""
        print(f"{mark} {run:>7}  {e.file}  [{e.first2process}, +{e.nmax2process or 'all'}]  {e.description}{ov}")
    print("(* = in the job's default run list)")
    return 0


def cmd_runs_add(a) -> int:
    from .config import runs_edit
    if a.new:
        found = runs_edit.find_new_runs(a.job)
        if a.run:
            wanted = {r for spec in a.run for r in spec}
            found = [e for e in found if e["run"] in wanted]
        if not found:
            print("no new raw files next to the catalog's files")
            return 0
        entries = found
    elif a.run:
        runs = list(dict.fromkeys(r for spec in a.run for r in spec))
        if a.file and len(runs) > 1:
            raise WTrackerError("--file goes with one run")
        entries = [{"run": r, "file": a.file, "description": a.description} for r in runs]
    else:
        raise WTrackerError("give --run N (with --file F if it is not found by itself) or --new")
    for e in entries:
        e.setdefault("description", a.description)
    runs_edit.add_runs(a.job, entries)
    return 0


def cmd_runs_remove(a) -> int:
    from .config import runs_edit
    from .settings import Settings
    runs = list(dict.fromkeys(r for spec in a.run for r in spec))
    out = Path(a.output_root).expanduser() if a.output_root else Settings.load().output_root
    runs_edit.remove_runs(a.job, runs, from_catalog=a.from_catalog, output_root=out)
    return 0


# ----------------------------------------------------------------------------- processing
def _run_arg(text, allow_all=True):
    """The argparse type of --run: 1,2,4-8 or all (see config/runspec.py)."""
    from .config import runspec
    try:
        return runspec.parse(text, allow_all=allow_all)
    except ValueError as e:
        raise argparse.ArgumentTypeError(str(e))


def _run_numbers(text):
    return _run_arg(text, allow_all=False)


RUNS_HELP = "runs of the job's catalog: 1,2,4-8,11-15 (A-B: every run from A to B) or all (the job's runs, also the default)"


def _runs(a):
    """(cfg, output root) for each run asked for (default: the job's runs)."""
    from .config import Job, load, runspec
    from .settings import Settings
    job = Job.load(a.job)
    runs = runspec.select(a.run, job)   # every run is checked before the first one starts
    if len(runs) > 1:
        print(f"{len(runs)} runs: {runspec.compact(runs)}", file=sys.stderr)
    out = Path(a.output_root).expanduser() if a.output_root else Settings.load().output_root
    for run in runs:
        cfg = load(a.job, run=run, set_items=a.set, first=getattr(a, "first", None), nmax=getattr(a, "nmax", None),
                   quiet=False)
        for w in cfg.warnings:
            print("WARNING:", w)
        yield cfg, out


def cmd_reco(a) -> int:
    from .reco.run import reconstruct
    for cfg, out in _runs(a):
        r = reconstruct(cfg, out, workers=a.workers, verbose=not a.quiet)
        print(f"run {cfg.run}: {r.n_events} entries -> {r.paths.dir}")
    return 0


def cmd_analyze(a) -> int:
    from .analysis.run import analyze
    for cfg, out in _runs(a):
        r = analyze(cfg, out, waves=a.waves, eudaq=a.eudaq, toys=a.toys)
        c = r.counts
        bdt = f", {c['bdt']} pass the BDT" if "bdt" in c else ""
        bfly = f" ({c['butterfly']} in the butterfly)" if cfg["cut_RoI_btrfly"] else ""
        print(f"run {cfg.run}: {r.n_events} events, {c['selected']} selected tracks{bdt}{bfly} "
              f"in {r.seconds:.0f} s -> {r.paths.dir}")
    return 0


def cmd_noise(a) -> int:
    from .reco.noise import add_masked_to_scan, noise_scan
    if a.add_masked:
        for cfg, out in _runs(a):
            print(f"run {cfg.run}: {add_masked_to_scan(cfg, out)}")
        return 0
    for cfg, out in _runs(a):
        r = noise_scan(cfg, out, force=a.force)
        masked = ", ".join(f"{d}: {n}" for d, n in r.masked.items())
        print(f"run {cfg.run}: {r.n_events} events ({r.n_skipped} skipped for DAQ errors) in {r.seconds:.0f} s -> {r.path}")
        print(f"  masked pixels: {masked}")
    return 0


def cmd_align_chips(a) -> int:
    from .alignment.chips import align_chips
    cfgs, out = {}, None
    for cfg, out in _runs(a):
        cfgs[cfg.run] = cfg
    refdet = [d for r in (a.ref or []) for d in r.split(",") if d]
    r = align_chips(cfgs, out, a.name, refdet, tracks_per_run=a.tracks_per_run)
    print(f"{r.n_selected} tracks ({r.n_tracks} collected) in {r.seconds:.0f} s -> {r.outdir}")
    print(f"new alignment layer: {r.layer}")
    print(f"next: wtracker align adopt {r.layer} {a.job} --in-place (or --as <new job name>); then `wtracker reco`, "
          "`wtracker analyze` and `wtracker combine` to see the result")
    return 0


def cmd_combine(a) -> int:
    from .analysis.combine import combine
    cfgs, out = {}, None
    for cfg, out in _runs(a):
        cfgs[cfg.run] = cfg
    r = combine(cfgs, out, a.name, tracks_per_run=a.tracks_per_run)
    print(f"{r.n_selected} tracks drawn ({r.n_passed} of {r.n_read} pass the cuts) from {len(cfgs)} runs "
          f"in {r.seconds:.0f} s -> {r.pdf}")
    return 0


def cmd_align_staves(a) -> int:
    from .alignment.staves import align_staves
    cfgs, out = {}, None
    for cfg, out in _runs(a):
        cfgs[cfg.run] = cfg
    r = align_staves(cfgs, out, a.name, moving_stave=a.stave, sigma=a.sigma, trim=a.trim)
    print(f"{r.n_cross} cross-stave tracks in {r.seconds:.0f} s -> {r.outdir}")
    print(f"new alignment layer: {r.layer}")
    print(f"next: wtracker align adopt {r.layer} {a.job} --in-place (or --as <new job name>)")
    return 0


def cmd_align_adopt(a) -> int:
    from .alignment.adopt import adopt, adopt_in_place
    from .settings import Settings
    out = Path(a.output_root).expanduser() if a.output_root else Settings.load().output_root
    if a.in_place:
        adopt_in_place(a.layer, a.job, out)
        return 0
    adopt(a.layer, a.job, a.name, output_root=out)
    print("re-run `wtracker reco` and `wtracker analyze` with the new job before the next alignment iteration")
    return 0


def cmd_align_rollback(a) -> int:
    from .alignment.adopt import rollback
    from .settings import Settings
    out = Path(a.output_root).expanduser() if a.output_root else Settings.load().output_root
    rollback(a.job, a.to, out, dry_run=a.dry_run)
    return 0


def cmd_e320_beam_quality(a) -> int:
    from .facilities.e320.beam_quality import beam_quality
    for cfg, out in _runs(a):
        r = beam_quality(cfg, out, first=a.first, last=a.last, pvs=not a.no_pvs, fill_hits=a.hits, maxocc=a.maxocc,
                         force=a.force)
        print(f"run {cfg.run}: {r.n_removed} of {r.n_triggers} triggers removed ({r.n_failed} failed a cut, the rest "
              f"precede one) in {r.seconds:.0f} s -> {r.bad_triggers}")
    return 0


def _bdt_out(a):
    from .settings import Settings
    return Path(a.output_root).expanduser() if a.output_root else Settings.load().output_root


def cmd_bdt(a) -> int:
    from .bdt.spec import Spec
    spec = Spec.load(a.spec)
    out = _bdt_out(a)
    if a.cmd == "features":
        from .bdt.train import features
        data = features(spec, out, force=a.force)
        for lab, d in data.items():
            print(f"{lab}: {len(d.trigger)} base tracks in {d.ngood} good triggers ({len(d.trigger) / max(d.ngood, 1):.3f}/trg)")
        return 0
    if a.cmd == "train":
        from .bdt.train import train
        train(spec, out, force_features=a.force)
        print(f"next: wtracker bdt test {a.spec}; wtracker bdt validate {a.spec}; wtracker bdt plot {a.spec}")
        return 0
    from .bdt.report import Evaluation
    ev = Evaluation(spec, out)
    if a.cmd in ("test", "validate"):
        res = ev.test() if a.cmd == "test" else ev.validate()
        print(ev.write(a.cmd, res), end="")
        print(f"-> {ev.outdir / (a.cmd + '.txt')}, {ev.outdir / (a.cmd + '.json')}")
        return 0
    from .bdt.plots import plot
    print(f"-> {plot(ev)}")
    return 0


def cmd_e320_bpms(a) -> int:
    from .facilities.e320.bpms import bpms
    for cfg, out in _runs(a):
        r = bpms(cfg, out, first=a.first, last=a.last)
        print(f"run {cfg.run}: {r.n_triggers} triggers ({r.n_skipped} bad ones skipped) -> {r.path}")
    return 0


def cmd_eli_sync(a) -> int:
    from .facilities.eli.stave_sync import sync_file
    for f in a.inputs:
        sync_file(f, a.outdir, detevtlib=a.detevtlib, refstave=a.refstave, window_ms=a.window, minrun=a.minrun,
                  force=a.force)
    return 0


def cmd_wlab_convert(a) -> int:
    from .facilities.wlab.convert import convert_file
    if a.run is not None and len(a.inputs) > 1:
        raise WTrackerError("--run is for one file (the others take theirs from the file name)")
    for f in a.inputs:
        convert_file(f, a.outdir, run=a.run, detevtlib=a.detevtlib, force=a.force)
    return 0


def cmd_mc(a) -> int:
    from .config import load
    from .settings import Settings
    from .sim.generator import generate
    from .settings import REPO
    gpath = Path(a.gen)
    if not gpath.exists() and (REPO / "config" / "mc" / a.gen).exists():
        gpath = REPO / "config" / "mc" / a.gen
    gen = json.loads(gpath.read_text())
    if a.nevents:
        gen["nevents"] = a.nevents
    from .config import Job
    job = Job.load(a.job)
    run = a.run if a.run is not None else job.default_run()
    cfg = load(a.job, run=run, set_items=a.set)
    out = a.out
    if out is None:   # never next to the real data: below <output_root>/mc/
        root = Path(a.output_root).expanduser() if a.output_root else Settings.load().output_root
        rel = Path(gen["output"])
        out = root / "mc" / (rel.relative_to("data") if rel.parts and rel.parts[0] == "data" else rel)
    path = generate(cfg, gen, out=out, seed=a.seed, base=gpath.parent)
    print(f"MC: {path}\nnext: point the MC job's catalog at this file (an absolute path), then `wtracker reco`")
    return 0


def _display_folders(a):
    """(root, [event_displays folders], title) of `displays serve/index`: a folder, or the runs of a job (--run;
    default: the job's runs), whose folders sit below <output_root>/<job>."""
    d = Path(a.target)
    if d.is_dir():
        if a.run:
            raise WTrackerError("--run goes with a job, not with a folder")
        return d, [d], f"{d.parent.parent.name} / {d.parent.name}" if d.name == "event_displays" else d.name
    from .display.serve import job_folders
    from .settings import Settings
    out = Path(a.output_root).expanduser() if a.output_root else Settings.load().output_root
    return job_folders(_job(a.target), a.run, out)


def cmd_displays_serve(a) -> int:
    from .display.serve import serve
    root, folders, title = _display_folders(a)
    serve(root, a.port, folders=folders, title=title)
    return 0


def cmd_displays_index(a) -> int:
    from .display.browser import write_index
    _, folders, _ = _display_folders(a)
    written = [p for p in (write_index(f, log=print) for f in folders) if p is not None]
    if not written:
        print("no event displays in " + ", ".join(str(f) for f in folders))
    return 0


def cmd_displays_gif(a) -> int:
    from .display.gif import html_to_gif
    html_to_gif(a.html, a.out, nframes=a.frames, ms=a.ms, width=a.width, height=a.height, scale=a.scale,
                colors=a.colors, elev=a.elev)
    return 0


def cmd_web(a) -> int:
    from .settings import REPO, Settings
    from .web.server import serve
    st = Settings.load()
    out = Path(a.output_root).expanduser() if a.output_root else st.output_root
    serve(Path(a.config_dir) if a.config_dir else REPO / "config", out, a.port, data_root=st.data_root)
    return 0


def cmd_summary(a) -> int:
    from .analysis.summary import summarize
    for cfg, out in _runs(a):
        print(f"run {cfg.run}: {summarize(cfg, out)}")
    return 0


# ----------------------------------------------------------------------------- main
def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(prog="wtracker", description=__doc__.split("\n\n")[0],
                                epilog="runs (--run): a comma-separated list with ranges, e.g. --run 1,2,4-8,11-15,20,21 "
                                       "(= 1,2,4,5,6,7,8,11,...,15,20,21), or --run all (the job's run list, also the "
                                       "default). Commands that work on one run (config show, mc, displays serve) take "
                                       "one number.")
    p.add_argument("--version", action="version", version=f"wtracker {__version__}")
    sub = p.add_subparsers(dest="group", required=True)

    pc = sub.add_parser("config", help="inspect, validate and import configurations")
    sc = pc.add_subparsers(dest="cmd", required=True)
    s = sc.add_parser("import-legacy", help="import an old .txt config (the format before WTracker) into layers + catalog + job")
    s.add_argument("old")
    s.add_argument("--name", required=True, help="the job name (and the default name of every file)")
    s.add_argument("--setup"); s.add_argument("--profile"); s.add_argument("--alignment"); s.add_argument("--catalog")
    s.add_argument("--runs", help="the job's default runs, e.g. 53-55,60 (default: every run in the catalog)")
    s.add_argument("--facility", choices=("E320", "ELI-NP"), help="default: from the input-file names, as the old code did")
    s.add_argument("--config-root", default="config")
    s.add_argument("--overwrite", action="store_true", help="replace existing files with different content")
    s.set_defaults(func=cmd_import_legacy)
    s = sc.add_parser("show", help="print the resolved configuration of a job (and run)")
    s.add_argument("job"); s.add_argument("--run", type=int, help="one run (default: the job's first)")
    s.add_argument("--set", action="append", metavar="SECTION.key=value")
    s.add_argument("--key", action="append", help="only these keys")
    s.add_argument("--sources", action="store_true", help="say which file each value comes from")
    s.set_defaults(func=cmd_show)
    s = sc.add_parser("validate", help="check that a job resolves for its runs")
    s.add_argument("job")
    s.add_argument("--run", type=_run_arg, action="append", help=RUNS_HELP)
    s.add_argument("--all-runs", action="store_true", help="every run of the catalog, also those not in the job's list")
    s.set_defaults(func=cmd_validate)
    s = sc.add_parser("docs", help="write the configuration reference (markdown) from the schema")
    s.add_argument("--out")
    s.set_defaults(func=cmd_docs)
    s = sc.add_parser("allkeys", help="write config/keys.toml: every key, with its description and the shipped files that set it")
    s.add_argument("--config-dir", help="the config folder whose files are listed (default: the repository's config/)")
    s.add_argument("--out", help="default: keys.toml in that folder")
    s.set_defaults(func=cmd_allkeys)

    pr = sub.add_parser("runs", help="the run catalogs")
    sr = pr.add_subparsers(dest="cmd", required=True)
    s = sr.add_parser("list", help="list the runs of a job's catalog")
    s.add_argument("job")
    s.set_defaults(func=cmd_runs_list)
    s = sr.add_parser("add", help="add runs to a job and its catalog (e.g. during data taking); the files are backed up first")
    s.add_argument("job")
    s.add_argument("--run", type=_run_numbers, action="append", help="the new runs: 60 or 60-65,70 (with --new: only these)")
    s.add_argument("--file", help="its raw file (default: found next to the catalog's files, or the catalog's file_pattern)")
    s.add_argument("--description", help="default: 'run N, added <date>'")
    s.add_argument("--new", action="store_true", help="every raw file next to the catalog's files whose run is not in the catalog")
    s.set_defaults(func=cmd_runs_add)
    s = sr.add_parser("remove", help="take runs out of a job's run list (and, with --from-catalog, out of its catalog); "
                      "the files are backed up first")
    s.add_argument("job")
    s.add_argument("--run", type=_run_numbers, action="append", required=True, help="the runs: 60 or 60-65,70")
    s.add_argument("--from-catalog", action="store_true", help="also delete their catalog entries (only runs no other "
                   "job lists and without outputs: those were made with the entry)")
    s.add_argument("--output-root", help="where the outputs are looked for (default: local.toml)")
    s.set_defaults(func=cmd_runs_remove)

    s = sub.add_parser("reco", help="reconstruct runs: pixels, clusters, seeds, tracks, histograms (was multiproc_analyzer.py)")
    s.add_argument("job")
    s.add_argument("--run", type=_run_arg, action="append", help=RUNS_HELP)
    s.add_argument("--set", action="append", metavar="SECTION.key=value")
    s.add_argument("--workers", type=int, help="worker processes (default: RUN.nCPU)")
    s.add_argument("--first", type=int, help="first entry (default: RUN.first2process)")
    s.add_argument("--nmax", type=int, help="number of entries, 0 = all (default: RUN.nmax2process)")
    s.add_argument("--output-root", help="default: output_root of local.toml, else WTracker_data/ next to the repo")
    s.add_argument("-q", "--quiet", action="store_true",
                   help="no line per event (by default: pixels, clusters, seeds and tracks of every event with tracks)")
    s.add_argument("-v", "--verbose", action="store_true", help=argparse.SUPPRESS)  # the default since 21 Dec 2026
    s.set_defaults(func=cmd_reco)

    s = sub.add_parser("analyze", help="select tracks, make the analysis plots and the track list (was pickle_analyzer.py)")
    s.add_argument("job")
    s.add_argument("--run", type=_run_arg, action="append", help=RUNS_HELP)
    s.add_argument("--set", action="append", metavar="SECTION.key=value")
    s.add_argument("--first", type=int, help="first TRIGGER number (default: RUN.first2process)")
    s.add_argument("--nmax", type=int, help="number of events, 0 = all (default: RUN.nmax2process)")
    s.add_argument("--no-waves", dest="waves", action="store_false",
                   help="leave the Hough waves and their intersections empty (they are filled by default; the tunnel "
                        "widths always are)")
    s.add_argument("--waves", action="store_true", help=argparse.SUPPRESS)   # the default since 29 Dec 2026
    s.add_argument("--eudaq", action="store_true", help="write the pixels of the selected tracks as a raw-format tree "
                   "(needs RUN.saveprimitive_pixels=true at reco)")
    s.add_argument("--toys", action="store_true", help="the misalignment toys of the angle plots (random, not reproducible)")
    s.add_argument("--output-root", help="default: output_root of local.toml, else WTracker_data/ next to the repo")
    s.set_defaults(func=cmd_analyze)

    s = sub.add_parser("summary", help="a quick look at the reconstruction histograms (was postproc_analyzer.py)")
    s.add_argument("job")
    s.add_argument("--run", type=_run_arg, action="append", help=RUNS_HELP)
    s.add_argument("--set", action="append", metavar="SECTION.key=value")
    s.add_argument("--output-root", help="default: output_root of local.toml, else WTracker_data/ next to the repo")
    s.set_defaults(func=cmd_summary)

    s = sub.add_parser("noise", help="the noise scan of a run, for the pixel mask of the reconstruction (was noise_analyzer.py)")
    s.add_argument("job")
    s.add_argument("--run", type=_run_arg, action="append", help=RUNS_HELP)
    s.add_argument("--set", action="append", metavar="SECTION.key=value")
    s.add_argument("--nmax", type=int, help="number of entries from the first, 0 = all (default: RUN.nmax2process)")
    s.add_argument("--force", action="store_true", help="redo the scan if the noise file exists")
    s.add_argument("--add-masked", action="store_true", help="no scan: add the histograms after the mask (_masked) to "
                   "the existing noise file of each run")
    s.add_argument("--output-root", help="default: output_root of local.toml, else WTracker_data/ next to the repo")
    s.set_defaults(func=cmd_noise)

    s = sub.add_parser("combine", help="the selected tracks of several runs together, with the CUTS applied again (narrower with --set), and their plots "
                       "(the pages of alignment_fitter_multirun.py without the fit)")
    s.add_argument("job")
    s.add_argument("--run", type=_run_arg, action="append", help=RUNS_HELP)
    s.add_argument("--set", action="append", metavar="SECTION.key=value", help="e.g. --set 'CUTS.cut_chi2dof=[0.5, 2]' (a cut narrower than the analysis', for this step only)")
    s.add_argument("--name", default="combined", help="the name of this combination: combine/<name>/ (default: combined)")
    s.add_argument("--tracks-per-run", type=int, default=-1, help="draw this many tracks per run at random (default: all)")
    s.add_argument("--output-root", help="default: output_root of local.toml, else WTracker_data/ next to the repo")
    s.set_defaults(func=cmd_combine)

    pa = sub.add_parser("align", help="the alignment fits")
    sa = pa.add_subparsers(dest="cmd", required=True)
    s = sa.add_parser("chips", help="fit the per-chip constants from the tracks of the analysis step (was alignment_fitter_multirun.py)")
    s.add_argument("job")
    s.add_argument("--run", type=_run_arg, action="append", help=RUNS_HELP)
    s.add_argument("--set", action="append", metavar="SECTION.key=value")
    s.add_argument("--ref", action="append", metavar="ALPIDE_k[,ALPIDE_m]", help="reference chips, not fitted (repeat or comma-separate)")
    s.add_argument("--name", default="chips", help="the name of this fit: alignment/<name>_ref<...>/ (default: chips)")
    s.add_argument("--tracks-per-run", type=int, default=-1, help="draw this many tracks per run at random (>= 10; default: all)")
    s.add_argument("--output-root", help="default: output_root of local.toml, else WTracker_data/ next to the repo")
    s.set_defaults(func=cmd_align_chips)
    s = sa.add_parser("staves", help="fit the rigid move of one stave from the cross-stave tracks (ELI; was stave_alignment_fitter.py)")
    s.add_argument("job")
    s.add_argument("--run", type=_run_arg, action="append", help=RUNS_HELP)
    s.add_argument("--set", action="append", metavar="SECTION.key=value")
    s.add_argument("--name", default="staves", help="the name of this fit: alignment/<name>_stave<N>/ (default: staves)")
    s.add_argument("--stave", type=int, default=1, help="the stave that moves (default 1); the other one is held fixed")
    s.add_argument("--sigma", type=float, default=-1., help="a constant hit error in mm (default: the cluster errors of the alignment)")
    s.add_argument("--trim", type=float, default=0.9, help="also refit with this fraction of the best tracks (default 0.9)")
    s.add_argument("--output-root", help="default: output_root of local.toml, else WTracker_data/ next to the repo")
    s.set_defaults(func=cmd_align_staves)
    s = sa.add_parser("adopt", help="install a fitted alignment layer: as a new job (--as NAME: config/alignment/<name>.toml "
                                    "and config/jobs/<name>.toml) or into the job itself (--in-place: "
                                    "config/alignment/<job>/iter<N>.toml, the job file backed up); no layer is overwritten")
    s.add_argument("layer", help="the <...>_alignment.toml written by `align chips` or `align staves`")
    s.add_argument("job", help="the job the fit was made with (its other layers, catalog and overrides are kept)")
    how = s.add_mutually_exclusive_group(required=True)
    how.add_argument("--as", dest="name", help="the name of the new layer and job")
    how.add_argument("--in-place", action="store_true",
                     help="point the job itself at the new layer, as its next alignment iteration N; its fits and "
                          "combined pages then go into alignment/iter<N>/ and combine/iter<N>/ of its output folder")
    s.add_argument("--output-root", help="default: output_root of local.toml, else WTracker_data/ next to the repo")
    s.set_defaults(func=cmd_align_adopt)
    s = sa.add_parser("rollback", help="set a job back to an earlier alignment iteration, e.g. after a mistake: its "
                                       "alignment layer and alignment_iteration change (the job file backed up first), "
                                       "and the layers and the alignment/ and combine/ outputs of the later iterations "
                                       "are deleted")
    s.add_argument("job", help="the job (adopted into with --in-place)")
    s.add_argument("--to", type=int, required=True, help="the iteration: 0 is the alignment before the first in-place adopt")
    s.add_argument("--dry-run", action="store_true", help="only list what would be changed and deleted")
    s.add_argument("--output-root", help="default: output_root of local.toml, else WTracker_data/ next to the repo")
    s.set_defaults(func=cmd_align_rollback)

    s = sub.add_parser("mc", help="generate a fast-MC raw file in the geometry of a job (was mc_generator.py)")
    s.add_argument("gen", help="the generator configuration (json), a path or a name in config/mc/")
    s.add_argument("--job", required=True, help="the job whose geometry (and DetectorEvent version) is used")
    s.add_argument("--run", type=int, help="the run of the job whose configuration is used (default: its first)")
    s.add_argument("--set", action="append", metavar="SECTION.key=value")
    s.add_argument("--out", help="the output file (default: <output_root>/mc/<the json's output, without data/>)")
    s.add_argument("--seed", type=int, help="the random seed (default: the json's)")
    s.add_argument("--nevents", type=int, help="the number of events (default: the json's)")
    s.add_argument("--output-root", help="default: output_root of local.toml, else WTracker_data/ next to the repo")
    s.set_defaults(func=cmd_mc)

    pb = sub.add_parser("bdt", help="the dark-current BDT: train, test, validate, plot (specs in config/bdt/; the cut is CUTS.cut_bdt)")
    sb = pb.add_subparsers(dest="cmd", required=True)
    for name, hlp in (("features", "the base-selected tracks of every sample of the spec, from their reconstruction "
                                   "(cached in <output_root>/bdt/<name>/features/)"),
                      ("train", "train the fold models (signal vs background) and set the working points -> model.pkl"),
                      ("test", "the tables on the data: AUCs, the tracks kept at every working point (BDT, +chi2/dof, "
                               "+butterfly), the MC-free figure of merit"),
                      ("validate", "the tables with the MC: signal efficiency, closure, data vs MC of the inputs and score"),
                      ("plot", "the inputs, the scores, the ROC curves and the rates at the working points (PDF)")):
        s = sb.add_parser(name, help=hlp)
        s.add_argument("spec", help="a spec name in config/bdt/ or a path")
        if name in ("features", "train"):
            s.add_argument("--force", action="store_true", help="extract the features again (e.g. after a new reco)")
        s.add_argument("--output-root", help="default: output_root of local.toml, else WTracker_data/ next to the repo")
        s.set_defaults(func=cmd_bdt)

    pe = sub.add_parser("e320", help="E320 tools: beam quality (bad-trigger list), BPMs")
    se = pe.add_subparsers(dest="cmd", required=True)
    s = se.add_parser("beam-quality", help="the bad-trigger list of a beam run from the EPICS PVs, before `reco` "
                                           "(was trigger_analyzer_new.py)")
    s.add_argument("job")
    s.add_argument("--run", type=_run_arg, action="append", help=RUNS_HELP)
    s.add_argument("--set", action="append", metavar="SECTION.key=value")
    s.add_argument("--first", type=int, default=0, help="the first entry (default 0)")
    s.add_argument("--last", type=int, help="one past the last entry (default: all)")
    s.add_argument("--no-pvs", action="store_true", help="do not read the PVs: only the --maxocc cut")
    s.add_argument("--maxocc", type=float, help="drop triggers with more fired pixels than this in a chip (default: BEAMQUALITY.maxocc)")
    s.add_argument("--hits", action="store_true", help="also the pixel occupancy maps")
    s.add_argument("--force", action="store_true", help="redo it if the bad-trigger list exists")
    s.add_argument("--output-root", help="default: output_root of local.toml, else WTracker_data/ next to the repo")
    s.set_defaults(func=cmd_e320_beam_quality)
    s = se.add_parser("bpms", help="the charge-weighted beam position at the quadrupole BPMs (was bpms_analyzer.py)")
    s.add_argument("job")
    s.add_argument("--run", type=_run_arg, action="append", help=RUNS_HELP)
    s.add_argument("--set", action="append", metavar="SECTION.key=value")
    s.add_argument("--first", type=int, default=0, help="the first entry (default 0)")
    s.add_argument("--last", type=int, help="one past the last entry (default: all)")
    s.add_argument("--output-root", help="default: output_root of local.toml, else WTracker_data/ next to the repo")
    s.set_defaults(func=cmd_e320_bpms)

    pl = sub.add_parser("eli", help="ELI-NP tools: stave trigger sync")
    sl = pl.add_subparsers(dest="cmd", required=True)
    s = sl.add_parser("sync", help="re-pair the frames of the two staves after the trigger-counter slips, before "
                                   "`noise` and `reco` (was stave_trigger_sync.py)")
    s.add_argument("inputs", nargs="+", metavar="RAW", help="raw run files (each one is synced on its own)")
    s.add_argument("--outdir", required=True, help="the output folder (the file names are kept); not the input folder")
    s.add_argument("--detevtlib", default="20251209", help="the DetectorEvent version of the files (default 20251209)")
    s.add_argument("--refstave", type=int, default=0, help="the stave whose trigger numbers are kept (default 0)")
    s.add_argument("--window", type=float, default=20., help="max time to the nearest reference frame to measure "
                                                             "the offset [ms] (default 20)")
    s.add_argument("--minrun", type=int, default=5, help="a new offset must be seen on this many consecutive "
                                                          "measured frames to count as a slip (default 5)")
    s.add_argument("--force", action="store_true", help="overwrite existing output files")
    s.set_defaults(func=cmd_eli_sync)

    pw = sub.add_parser("wlab", help="Weizmann-lab tools: convert the lab DAQ files")
    sw = pw.add_subparsers(dest="cmd", required=True)
    s = sw.add_parser("convert", help="rewrite the lab DAQ files (telescope_event: planes, no stave) in the DetectorEvent "
                                      "format of the other facilities (one stave, no EPICS frame, no MyTreeMeta), "
                                      "before `noise` and `reco`")
    s.add_argument("inputs", nargs="+", metavar="RAW", help="lab run files (tree_Run<N>.root)")
    s.add_argument("--outdir", required=True, help="the output folder (the file names are kept); not the input folder")
    s.add_argument("--run", type=int, help="the run number (default: from the file name)")
    s.add_argument("--detevtlib", default="20251209", help="the DetectorEvent version to write (default 20251209: "
                                                           "the E320 2026 classes without the EPICS frame; 20260318: "
                                                           "with an empty one)")
    s.add_argument("--force", action="store_true", help="overwrite existing output files")
    s.set_defaults(func=cmd_wlab_convert)

    pd = sub.add_parser("displays", help="tools for the event displays")
    sd = pd.add_subparsers(dest="cmd", required=True)
    s = sd.add_parser("serve", help="serve the displays as one page (the events in a list with filters, the one "
                      "clicked on the right) to a browser or a phone on the local network (was serve_displays.py)")
    s.add_argument("target", help="an event_displays folder, or a job")
    s.add_argument("--run", type=_run_arg, action="append", help="with a job: " + RUNS_HELP)
    s.add_argument("--port", type=int, default=8000)
    s.add_argument("--output-root", help="default: output_root of local.toml, else WTracker_data/ next to the repo")
    s.set_defaults(func=cmd_displays_serve)
    s = sd.add_parser("index", help="write index.html (the same page) into event_displays folders, to open from the "
                      "disk; the reconstruction and the analysis write it themselves")
    s.add_argument("target", help="an event_displays folder, or a job")
    s.add_argument("--run", type=_run_arg, action="append", help="with a job: " + RUNS_HELP)
    s.add_argument("--output-root", help="default: output_root of local.toml, else WTracker_data/ next to the repo")
    s.set_defaults(func=cmd_displays_index)
    s = sd.add_parser("gif", help="a rotating GIF of an event display page (was evtdisp_gif.py; needs kaleido)")
    s.add_argument("html")
    s.add_argument("--out", help="default: next to the html")
    s.add_argument("--frames", type=int, default=36)
    s.add_argument("--ms", type=int, default=80, help="per frame")
    s.add_argument("--width", type=int, default=700)
    s.add_argument("--height", type=int, default=700)
    s.add_argument("--scale", type=float, default=1., help="e.g. 2 for a sharper GIF")
    s.add_argument("--colors", type=int, default=128, help="the GIF palette, 2..256")
    s.add_argument("--elev", type=float, help="camera height (default: the page's)")
    s.set_defaults(func=cmd_displays_gif)

    s = sub.add_parser("web", help="the configuration editor in the browser (http://127.0.0.1:8765)")
    s.add_argument("--port", type=int, default=8765)
    s.add_argument("--config-dir", help="default: config/ of the repository")
    s.add_argument("--output-root", help="default: output_root of local.toml, else WTracker_data/ next to the repo")
    s.set_defaults(func=cmd_web)
    return p


def main(argv=None) -> int:
    a = build_parser().parse_args(argv)
    if getattr(a, "job", None):
        a.job = _job(a.job)
    try:
        return a.func(a)
    except WTrackerError as e:
        print(f"error: {e}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    sys.exit(main())
