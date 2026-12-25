"""Run in a separate process by test_facilities_vs_old.py (one DetectorEvent version per process):

    python -m tests.legacy.facility_compare beamquality JOB RUN WORKDIR [first=F] [last=L] [maxocc=N] [hits] [nopvs]
    python -m tests.legacy.facility_compare bpms JOB RUN WORKDIR [last=L]
    python -m tests.legacy.facility_compare sync RAW WORKDIR (hours=H | restart) [span=N]
    python -m tests.legacy.facility_compare mc JOB GEN.json WORKDIR [nevents=N]

beamquality: the old scripts/trigger_analyzer_new.py and `wtracker e320 beam-quality` on the same raw file; the
bad-trigger lists must be identical (same numbers, same order), and so must <stem>_trigger_analysis.root (every
graph and histogram).
bpms: the old scripts/bpms_analyzer.py and `wtracker e320 bpms`, with the bad-trigger list of the old run folder;
<stem>_bpms_analysis.root must be identical.
sync: a slice of an ELI raw file (2*span entries around the time H hours after the start, or around the first DAQ
restart) is synced by the old scripts/stave_trigger_sync.py and by `wtracker eli sync`; the summaries must be
identical (but for the file names) and so must the output trees, entry by entry (every field of the events, of the
stave frames and of the chips, every pixel), and the meta trees.
mc: the old scripts/mc_generator.py and `wtracker mc` with the same generator json (from conf/mc/ and config/mc/) and
seed; the output trees must be identical entry by entry (the events with every pixel, the PV map and every truth
branch), and so must the tagged output paths.
Prints a one-line summary.
"""
import os
import pickle
import subprocess
import sys
from pathlib import Path

import numpy as np

from tests.legacy.oldcode import CONFIG, LEGACY, ensure_root, old_text
from tests.legacy.reco_compare import compare_histograms, set_old_key

assert ensure_root()
import ROOT  # noqa: E402

from wtracker.config import load  # noqa: E402
from wtracker.io.runs import facility_of, format_run_number, run_from_file  # noqa: E402


def options(args):
    return {a.split("=", 1)[0]: (a.split("=", 1)[1] if "=" in a else True) for a in args}


def env_for(detevtlib):
    stubs = str(Path(__file__).parent / "stubs")
    return dict(os.environ, PYTHONDONTWRITEBYTECODE="1",
                PYTHONPATH=os.pathsep.join([stubs] + [p for p in sys.path if "root" in p.lower()]),
                DYLD_LIBRARY_PATH=str(LEGACY / "DetectorEvent" / detevtlib),
                LD_LIBRARY_PATH=str(LEGACY / "DetectorEvent" / detevtlib))


def old_layout(job, run, work, copy_bad_triggers=False):
    """The raw file (a symlink) in an old-style data folder under <work>/old, and the old config text pointing at
    it. Returns (cfg of the real run, raw path, old run folder, config path)."""
    cfg0 = load(CONFIG / "jobs" / job, run=run, data_root=LEGACY)
    src = Path(cfg0["inputfile"])
    oldrun = format_run_number(run_from_file(src.name, cfg0["is_file_per_shot"]), facility_of(str(src)))
    if not src.exists():
        src = src.parent / oldrun / src.name
    assert src.exists(), src
    raw = work / "old" / Path(cfg0["inputfile"]).relative_to(LEGACY)
    raw.parent.mkdir(parents=True)
    raw.symlink_to(src.resolve())
    rundir = raw.parent / oldrun
    (rundir / "beam_quality").mkdir(parents=True)
    if copy_bad_triggers:
        real = src.parent / oldrun if src.parent.name != oldrun else src.parent
        stem = raw.name.removesuffix(".root")
        (rundir / "beam_quality" / f"{stem}_BadTriggers.pkl").write_bytes(
            (real / "beam_quality" / f"{stem}_BadTriggers.pkl").read_bytes())
    (work / "DetectorEvent").symlink_to(LEGACY / "DetectorEvent")
    conf = work / "old_config.txt"
    conf.write_text(set_old_key(old_text(job, run), "inputfile", raw))
    return cfg0, raw, rundir, conf


def run_old(script, args, work, detevtlib, log):
    r = subprocess.run([sys.executable, "-B", str(LEGACY / "scripts" / script), *args], cwd=work,
                       env=env_for(detevtlib), capture_output=True, text=True, stdin=subprocess.DEVNULL)
    (work / log).write_text(r.stdout + r.stderr)
    assert r.returncode == 0, f"old {script} failed, see {work / log}:\n{r.stderr[-3000:]}"
    return r.stdout


# ----------------------------------------------------------------------------------------------- beam quality
def beamquality(job, run, work, o):
    from wtracker.facilities.e320.beam_quality import beam_quality
    cfg0, raw, rundir, conf = old_layout(job, run, work)
    args = ["-conf", str(conf), "-pvs", "0" if "nopvs" in o else "1"]
    for k, flag in (("first", "-imin"), ("last", "-imax"), ("maxocc", "-maxocc")):
        if k in o:
            args += [flag, o[k]]
    if "maxocc" not in o:   # the job's BEAMQUALITY.maxocc: what the old script was given on the command line
        mx = load(CONFIG / "jobs" / job, run=run)["maxocc"]
        if mx < 1e7:
            args += ["-maxocc", str(int(mx))]
    if "hits" in o:
        args += ["-hits", "1"]
    run_old("trigger_analyzer_new.py", args, work, cfg0["detevtlib"], "old.log")
    stem = raw.name.removesuffix(".root")
    cfg = load(CONFIG / "jobs" / job, run=run, inputfile=str(raw))
    with open(work / "new.log", "w") as q:
        r = beam_quality(cfg, work / "new", first=int(o.get("first", 0)), last=int(o["last"]) if "last" in o else None,
                         pvs="nopvs" not in o, fill_hits="hits" in o,
                         maxocc=int(o["maxocc"]) if "maxocc" in o else None, log=lambda *a, **k: print(*a, file=q, **k))
    with open(rundir / "beam_quality" / f"{stem}_BadTriggers.pkl", "rb") as f:
        bad_old = pickle.load(f)
    with open(r.bad_triggers, "rb") as f:
        bad_new = pickle.load(f)
    assert bad_old == bad_new, f"bad triggers: {len(bad_old)} old vs {len(bad_new)} new; only old " \
                               f"{sorted(set(bad_old) - set(bad_new))[:10]}, only new {sorted(set(bad_new) - set(bad_old))[:10]}"
    assert all(type(t) is int for t in bad_new)
    nh, nf = compare_histograms(rundir / "beam_quality" / f"{stem}_trigger_analysis.root",
                                r.bad_triggers.parent / f"{stem}_trigger_analysis.root")
    print(f"OK beam quality: triggers={r.n_triggers} removed={len(bad_new)} (failed {r.n_failed}: {r.failed_by}) "
          f"objects={nh} filled={nf}")


# ----------------------------------------------------------------------------------------------- BPMs
def bpms(job, run, work, o):
    from wtracker.facilities.e320.bpms import bpms as new_bpms
    cfg0, raw, rundir, conf = old_layout(job, run, work, copy_bad_triggers=True)
    args = ["-conf", str(conf)] + (["-imax", o["last"]] if "last" in o else [])
    run_old("bpms_analyzer.py", args, work, cfg0["detevtlib"], "old.log")
    stem = raw.name.removesuffix(".root")
    cfg = load(CONFIG / "jobs" / job, run=run, inputfile=str(raw))
    with open(work / "new.log", "w") as q:
        r = new_bpms(cfg, work / "new", last=int(o["last"]) if "last" in o else None,
                     log=lambda *a, **k: print(*a, file=q, **k))
    nh, nf = compare_histograms(rundir / "beam_quality" / f"{stem}_bpms_analysis.root", r.path.with_suffix(".root"))
    print(f"OK bpms: triggers={r.n_triggers} skipped={r.n_skipped} histograms={nh} filled={nf}")


# ----------------------------------------------------------------------------------------------- stave sync
def make_slice(src, out, o):
    fin = ROOT.TFile.Open(str(src))
    t = fin.Get("MyTree")
    n = t.GetEntries()
    t.SetEstimate(n + 1)
    t.Draw("event.ts_begin:event.trg_n", "", "goff")
    ts = np.array(np.frombuffer(t.GetV1(), dtype=np.float64, count=n))
    trg = np.array(np.frombuffer(t.GetV2(), dtype=np.float64, count=n))
    if "restart" in o:
        drops = [i for i in np.flatnonzero(np.diff(trg) < -1e6) if i > 0]   # (entry 0 can have a stray number)
        assert drops, "no DAQ restart in the file"
        centre = int(drops[0]) + 1
    else:
        centre = int(np.argmin(np.abs(ts - (ts.min() + float(o["hours"]) * 3.6e12))))
    span = int(o.get("span", 40000))
    first, last = max(0, centre - span), min(n, centre + span)
    fout = ROOT.TFile(str(out), "RECREATE", "", fin.GetCompressionSettings())
    t.CopyTree("", "", last - first, first).Write()
    fin.Get("MyTreeMeta").CloneTree(-1, "fast").Write()
    fout.Close()
    fin.Close()
    return first, last


def tree_rows(path):
    """Every field of every entry, and the meta tree's entries."""
    f = ROOT.TFile.Open(str(path))
    t = f.Get("MyTree")
    rows = []
    for i in range(t.GetEntries()):
        t.GetEntry(i)
        e = t.event
        frames = []
        for s in e.st_ev_buffer:
            chips = tuple((int(c.chip_id), tuple((int(x), int(y)) for x, y in c.hits)) for c in s.ch_ev_buffer)
            frames.append((int(s.stave_id), int(s.trg_n), int(s.ts_begin), int(s.ts_end), chips))
        rows.append((int(e.trg_n), int(e.ts_begin), int(e.ts_end), int(e.run_number), tuple(frames)))
    nmeta = f.Get("MyTreeMeta").GetEntries()
    f.Close()
    return rows, nmeta


def sync(rawsrc, work, o):
    from wtracker.facilities.eli.stave_sync import sync_file
    from wtracker.io.rootenv import load_detector_event
    detevtlib = "20251209"
    load_detector_event(detevtlib, LEGACY / "DetectorEvent")
    src = Path(rawsrc)
    if not src.is_absolute():
        src = LEGACY / src
    (work / "in").mkdir()
    sl = work / "in" / src.name
    first, last = make_slice(src, sl, o)
    (work / "DetectorEvent").symlink_to(LEGACY / "DetectorEvent")
    run_old("stave_trigger_sync.py", ["-in", str(sl), "-outdir", str(work / "old"), "-detevtlib", detevtlib],
            work, detevtlib, "old.log")
    with open(work / "new.log", "w") as q:
        r = sync_file(str(sl), str(work / "new"), detevtlib=detevtlib, log=lambda *a, **k: print(*a, file=q, **k))
    old_txt = (work / "old" / sl.name.replace(".root", "_sync.txt")).read_text().splitlines()
    new_txt = r.summary.read_text().splitlines()
    assert old_txt[2:] == new_txt[2:], "\n".join(f"old: {a}\nnew: {b}" for a, b in zip(old_txt, new_txt) if a != b)
    rows_old, meta_old = tree_rows(work / "old" / sl.name)
    rows_new, meta_new = tree_rows(r.path)
    assert len(rows_old) == len(rows_new), f"{len(rows_old)} vs {len(rows_new)} events"
    for i, (a, b) in enumerate(zip(rows_old, rows_new)):
        assert a == b, f"entry {i} differs:\nold {a[:4]} {len(a[4])} frames\nnew {b[:4]} {len(b[4])} frames"
    assert meta_old == meta_new
    if r.copied:
        assert (work / "old" / sl.name).read_bytes() == r.path.read_bytes()
    slips = sum(1 for ln in new_txt if "slip at" in ln)
    restarts = next((ln.split(":")[-1].strip() for ln in new_txt if ln.startswith("DAQ restarts")), "?")
    print(f"OK sync: entries {first}-{last} events out={len(rows_new)} slips={slips} restarts={restarts} "
          f"copied={r.copied}: {new_txt[-1]}")


# ----------------------------------------------------------------------------------------------- MC generator
TRUTH = ("t_det", "t_ix", "t_iy", "t_pid", "t_pop", "t_xtrue", "t_ytrue", "t_xsmr", "t_ysmr", "t_E", "t_thx", "t_thy",
         "t_vx", "t_vy", "t_vz")


def mc_rows(path):
    f = ROOT.TFile.Open(str(path))
    t = f.Get("MyTree")
    rows = []
    for i in range(t.GetEntries()):
        t.GetEntry(i)
        e = t.event
        frames = tuple((int(s.stave_id), int(s.trg_n), tuple((int(c.chip_id), tuple((int(x), int(y)) for x, y in c.hits))
                                                            for c in s.ch_ev_buffer)) for s in e.st_ev_buffer)
        pvs = tuple(sorted((str(k), str(v.value)) for k, v in e.ev_epics_frame.pv_map)) if hasattr(e, "ev_epics_frame") else ()
        truth = tuple(tuple(getattr(t, b)) for b in TRUTH)
        rows.append((int(e.trg_n), int(e.run_number), frames, pvs, truth))
    f.Close()
    return rows


# generator configs copied into config/mc/ from the dark-current study under other names
OLD_GEN = {"gen_E320_Jun2026_dk_signal_v5.json": "dkstudy/mc/gen_MC943v5.json",
           "gen_E320_Jun2026_dk_bkg_off.json": "dkstudy/mc/gen_MCBoff.json",
           "gen_E320_Jun2026_dk_bkg_on.json": "dkstudy/mc/gen_MCBon.json"}


def mc(job, genname, work, o):
    import json
    from wtracker.sim.generator import generate
    from wtracker.config import Job
    run = Job.load(CONFIG / "jobs" / job).runs[0]
    cfg = load(CONFIG / "jobs" / job, run=run)
    gold = json.loads((LEGACY / OLD_GEN.get(genname, f"conf/mc/{genname}")).read_text())
    gnew = json.loads((CONFIG / "mc" / genname).read_text())
    gnew.pop("chip_board", None)   # 23 Dec 2026: the E320 generators carry the FR-4 board, which the old one cannot
    gnew.pop("_chip_board_note", None)
    for g in (gold, gnew):
        if "nevents" in o:
            g["nevents"] = int(o["nevents"])
    (work / "gen_old.json").write_text(json.dumps(gold))
    (work / "conf").symlink_to(LEGACY / "conf")
    (work / "DetectorEvent").symlink_to(LEGACY / "DetectorEvent")
    conf = work / "old_config.txt"
    conf.write_text(old_text(job, run))
    rel = "data/mcx/runs/tree_RunX.root"
    out = run_old("mc_generator.py", ["-conf", str(conf), "-gen", str(work / "gen_old.json"), "-out", f"old/{rel}"],
                  work, cfg["detevtlib"], "old.log")
    old_path = work / next(ln.split()[1] for ln in out.splitlines() if ln.startswith("wrote "))
    with open(work / "new.log", "w") as q:
        new_path = Path(generate(cfg, gnew, out=work / "new" / rel, base=CONFIG / "mc", log=lambda *a, **k: print(*a, file=q, **k)))
    assert old_path.relative_to(work / "old") == new_path.relative_to(work / "new"), (old_path, new_path)
    a, b = mc_rows(old_path), mc_rows(new_path)
    assert len(a) == len(b), f"{len(a)} vs {len(b)} events"
    for i, (x, y) in enumerate(zip(a, b)):
        assert x == y, f"event {i} differs"
    npix = sum(len(c[1]) for r in b for s in r[2] for c in s[2])
    print(f"OK mc: {genname} events={len(b)} pixels={npix} truth pixels={sum(len(r[4][0]) for r in b)} -> "
          f"{new_path.relative_to(work / 'new')}")


def main():
    mode = sys.argv[1]
    if mode == "mc":
        work = Path(sys.argv[4])
        assert facility_of(str(work)) is None, work
        mc(sys.argv[2], sys.argv[3], work, options(sys.argv[5:]))
        return
    if mode == "sync":
        work = Path(sys.argv[3])
        assert facility_of(str(work)) is None, work
        sync(sys.argv[2], work, options(sys.argv[4:]))
        return
    job, run, work = sys.argv[2], int(sys.argv[3]), Path(sys.argv[4])
    assert facility_of(str(work)) is None, f"the work path {work} looks like an E320/ELI path"
    {"beamquality": beamquality, "bpms": bpms}[mode](job, run, work, options(sys.argv[5:]))


if __name__ == "__main__":
    main()
