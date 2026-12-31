"""Run in a separate process by test_alignment_vs_old.py:

    python -m tests.legacy.align_compare <job file> <runs, comma separated> <workdir> [ref=ALPIDE_k[,..]]
                                         [trksperrun=N] [plotsonly] [staves=N] [KEY=VALUE ...]

The chip alignment fit (`wtracker align chips`) against the old scripts/alignment_fitter_multirun.py, on the track
lists that the old analysis left in the old run folders (<stem>_alltrks.pkl, copied, read only). The old script is
run from a copy in <workdir> whose hard-coded `runs = [...]` line is replaced by the runs asked for. KEY=VALUE: a
config key set in both (old: `KEY = VALUE` in the .txt; new: --set SECTION.KEY=VALUE).
Asserts that the histogram files, the selected-track pickles and the printed constants ("this iteration only" and
"misalignment = ") are identical. staves=N: instead, `wtracker align staves` (stave N moving) against the old
scripts/stave_alignment_fitter.py: its pickle (the fit, its covariance, the trimmed and per-run fits, the chi2/ndof of
every track, the selection flow), the config lines and the histogram file must be identical.
Prints a one-line summary.
"""
from __future__ import annotations

import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

from tests.legacy.oldcode import CONFIG, LEGACY, ensure_root, left_out_sets, old_text

assert ensure_root()

import ROOT  # noqa: E402
from tests.legacy.reco_compare import compare_histograms, hough_names, same, set_old_key  # noqa: E402
from wtracker.alignment.chips import ChipAlignment  # noqa: E402
from wtracker.analysis.combine import Combination  # noqa: E402
from wtracker.analysis.multiplicity import STEP_NAMES  # noqa: E402
from wtracker.config import load  # noqa: E402
from wtracker.config.schema import BY_NAME, BY_PATH, RENAMED  # noqa: E402
from wtracker.io import eventstore  # noqa: E402
from wtracker.io.paths import RunPaths  # noqa: E402
from wtracker.io.runs import facility_of, format_run_number, run_from_file  # noqa: E402


def main():
    job, runs, work = sys.argv[1], [int(r) for r in sys.argv[2].split(",")], Path(sys.argv[3])
    opts = dict(a.split("=", 1) if "=" in a else (a, "1") for a in sys.argv[4:])
    ref = [d for d in opts.pop("ref", "").split(",") if d]
    trksperrun = int(opts.pop("trksperrun", -1))
    plotsonly = opts.pop("plotsonly", "0") == "1"
    staves = opts.pop("staves", None)  # staves=N: the stave alignment with stave N moving, instead of the chips
    assert facility_of(str(work)) is None, f"the work path {work} looks like an E320/ELI path: the old code would be confused"

    # the old layout below <work>/old: empty stand-ins for the raw files (only their names matter) and the
    # track lists copied into their run folders
    raws, stems = {}, {}
    for run in runs:
        cfg0 = load(CONFIG / "jobs" / job, run=run, data_root=LEGACY)
        src = Path(cfg0["inputfile"])
        oldrun = format_run_number(run_from_file(src.name, cfg0["is_file_per_shot"]), facility_of(str(src)))
        realrun = src.parent / oldrun if src.parent.name != oldrun else src.parent
        if not src.exists():
            src = realrun / src.name
        stem = src.name.removesuffix(".root")
        raw = work / "old" / Path(cfg0["inputfile"]).relative_to(LEGACY)
        raw.parent.mkdir(parents=True, exist_ok=True)
        raw.touch()  # an empty stand-in: the old code checks that it exists (and copies it into the run folder)
        (raw.parent / oldrun).mkdir()
        shutil.copy(realrun / f"{stem}_alltrks.pkl", raw.parent / oldrun / f"{stem}_alltrks.pkl")
        raws[run], stems[run] = raw, stem
    assert len({r.parent for r in raws.values()}) == 1, "the old script reads all runs from one data folder"

    text = old_text(job, runs[0])
    text = set_old_key(text, "inputfile", raws[runs[0]])
    sets = left_out_sets(text, cfg0)
    for k, v in opts.items():
        text = set_old_key(text, k, v)
        new = v
        key = BY_NAME.get(k) or next(BY_PATH[n] for o, n in RENAMED.items() if o.split(".")[1] == k)  # old name -> new key
        if key.type == "bool":
            new = {"0": "false", "1": "true"}[v]
        elif key.type == "range":  # old "a b", new [a, b]
            new = "[" + ", ".join(v.split()) + "]"
        sets.append(f"{key.section}.{key.name}={new}")
    conf = work / "old_config.txt"
    conf.write_text(text)

    script = (LEGACY / "scripts" / "alignment_fitter_multirun.py").read_text()
    pat = re.compile(r"^runs = \[.*\]$", re.M)
    assert len(pat.findall(script)) == 1, "the old script's runs line"
    (work / "oldscript").mkdir()
    (work / "oldscript" / "alignment_fitter_multirun.py").write_text(pat.sub(f"runs = {runs!r}", script))
    shutil.copy(LEGACY / "scripts" / "stave_alignment_fitter.py", work / "oldscript" / "stave_alignment_fitter.py")
    env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1",
               PYTHONPATH=os.pathsep.join([str(Path(__file__).parent / "stubs"), str(LEGACY)] + [p for p in sys.path if "root" in p.lower()]))

    # the track lists in the new layout
    cfgs = {}
    for run in runs:
        cfg = load(CONFIG / "jobs" / job, run=run, inputfile=str(raws[run]), set_items=sets)
        p = RunPaths(work / "new", cfg.job.name, run, raws[run], cfg["run_digits"], cfg["hfilesufx"])
        p.dir.mkdir(parents=True)
        shutil.copy(raws[run].parent / format_run_number(run, facility_of(str(raws[run]))) / f"{stems[run]}_alltrks.pkl",
                    p.dir / f"{stems[run]}_alltrks.pkl")
        cfgs[run] = cfg
    if staves is not None:
        compare_staves(work, conf, env, runs, cfgs, int(staves))
    else:
        compare_chips(work, conf, env, cfgs, ref, trksperrun, plotsonly)


def compare_chips(work, conf, env, cfgs, ref, trksperrun, plotsonly):
    args = ["-conf", str(conf), "-runname", "cmp", "-cuts", "c", "-pltonly", "1" if plotsonly else "0"]
    if ref:
        args += ["-ref", ",".join(ref)]
    if trksperrun > 0:
        args += ["-trksperrun", str(trksperrun)]
    r = subprocess.run([sys.executable, "-B", str(work / "oldscript" / "alignment_fitter_multirun.py"), *args],
                       cwd=work, env=env, capture_output=True, text=True)
    (work / "old_align.log").write_text(r.stdout + r.stderr)
    assert r.returncode == 0, f"old alignment failed, see {work / 'old_align.log'}:\n{r.stderr[-3000:]}"
    logf = open(work / "new_align.log", "w")
    log = lambda *x, **k: print(*x, file=logf, **k)  # noqa: E731
    if plotsonly:  # the old -pltonly is `wtracker combine` now
        a = Combination(cfgs, work / "new", "cmp", trksperrun, log=log)
    else:
        a = ChipAlignment(cfgs, work / "new", "cmp", ref, trksperrun, log=log)
    res = a.run()
    logf.close()

    olds = list((work / "alignment").rglob("*_aligment_scan_inputs_*.root"))
    assert len(olds) == 1, olds
    # h_nIntersectionsPerTrack: only the new code draws it in combine (the user, 25 Dec 2026), one entry per track taken;
    # h_mult_*: the multiplicity page (also 25 Dec), from the runs' allplots.root, which this test does not copy
    # and the Hough plots of the analysis, which combine draws too since 29 Dec 2026 (the user)
    hough = tuple(sorted(hough_names(next(iter(cfgs.values())))))
    nh, nfilled = compare_histograms(olds[0], a.root_path, skip_new=("h_nIntersectionsPerTrack", "h_hough_class") + STEP_NAMES + hough)
    fnew = ROOT.TFile(str(a.root_path))
    assert fnew.Get("h_nIntersectionsPerTrack").GetEntries() == fnew.Get("hChi2DoF").GetEntries()
    fnew.Close()
    told = list(eventstore.read_file(olds[0].with_suffix(".pkl")))
    tnew = list(eventstore.read_file(a.tracks_path))
    same(told, tnew, "tracks")
    msg = f"OK alignment: histograms={nh} filled={nfilled} tracks={len(tnew)} selected={res.n_selected}"
    if not plotsonly:
        new_log = (work / "new_align.log").read_text().splitlines()
        for key in ("this iteration only: ", "misalignment = ", "nll: ", "chi2: ", "Parameters: ", "Errors: "):
            o = [ln for ln in r.stdout.splitlines() if ln.startswith(key)]
            n = [ln for ln in new_log if ln.startswith(key)]
            assert len(o) == 1 and o == n, f"{key!r}:\nold {o}\nnew {n}"
        mis = [ln for ln in new_log if ln.startswith("misalignment = ")][0]
        msg += f" constants identical: {mis[:90]}..."
        assert res.layer.exists()
    print(msg)


OLD_CUT_NAMES = {"pass_alignment_selections": "alignment selections", "tilted_butterfly_RoI_cut": "butterfly",
                 "strip_cut": "strip", "spot_cut": "spot"}


def compare_staves(work, conf, env, runs, cfgs, stave):
    from wtracker.alignment.staves import StaveAlignment
    r = subprocess.run([sys.executable, "-B", str(work / "oldscript" / "stave_alignment_fitter.py"), "-conf", str(conf),
                        "-runname", "cmp", "-runs", ",".join(str(x) for x in runs), "-stave", str(stave)],
                       cwd=work, env=env, capture_output=True, text=True)
    (work / "old_staves.log").write_text(r.stdout + r.stderr)
    assert r.returncode == 0, f"old stave alignment failed, see {work / 'old_staves.log'}:\n{r.stderr[-3000:]}"
    logf = open(work / "new_staves.log", "w")
    sa = StaveAlignment(cfgs, work / "new", "cmp", moving_stave=stave, log=lambda *x, **k: print(*x, file=logf, **k))
    res = sa.run()
    logf.close()
    olds = list((work / "alignment").rglob("*_stave_alignment_*.pkl"))
    assert len(olds) == 1, olds
    import pickle
    with open(olds[0], "rb") as f:
        o = pickle.load(f)
    with open(sa.path(".pkl"), "rb") as f:
        n = pickle.load(f)
    for k in ("moving_stave", "pivot", "old", "increment", "cov", "scale", "new", "trimmed", "perrun", "chi2ndof_before",
              "chi2ndof_after", "chi2ndof_single", "chi2ndof_reco", "lines"):
        same(o[k], n[k], k)
    so, sn = dict(o["selection"]), dict(n["selection"])
    for k in ("rejected_cross", "rejected_single"):
        so[k] = {OLD_CUT_NAMES[c]: v for c, v in so[k].items()}
    same(so, sn, "selection")
    assert olds[0].with_name(olds[0].stem + "_config_lines.txt").read_text() == sa.path("_config_lines.txt").read_text()
    nh, nfilled = compare_histograms(olds[0].with_suffix(".root"), sa.path(".root"))
    print(f"OK staves: histograms={nh} filled={nfilled} cross={res.n_cross} single={res.n_single} increment identical: "
          + " ".join(f"{v * 1e3:+.3f}" for v in res.increment))


if __name__ == "__main__":
    main()
