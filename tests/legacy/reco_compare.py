"""Run in a separate process by test_pipeline_vs_old.py (one DetectorEvent version per process):

    python -m tests.legacy.reco_compare <job file> <run> <first> <nmax> <workers> <workdir> [noise] [badtriggers]
                                        [pixels] [analyze] [waves] [eudaq] [noisescan] [displays]

Reconstructs the entries first .. first+nmax-1 of one run twice, in <workdir>:
- with the old scripts/multiproc_analyzer.py (a subprocess, on a copy of the old data layout whose raw file is a
  symlink to the real one, so every old output lands in <workdir>);
- with wtracker.reco.run.reconstruct on the same input;
then asserts that the histogram files (every histogram: type, title, axes, labels, every cell and its error, the
entries and the fit statistics), the event pickles (every attribute of every event) and the configuration pickles
are identical. "noise"/"badtriggers": copy the old run's noise scan / bad-trigger list into the work layout.
"noisescan": instead, make the noise scan of entries 0 .. nmax with the old scripts/noise_analyzer.py and with
wtracker.reco.noise.noise_scan, assert the two files are identical, and reconstruct with them.
"displays": draw the online (and with "analyze" the offline) event displays, and assert that the same HTML files
are written (names only: the drawings themselves are not compared).
"pixels": keep the pixels in the events (RUN.saveprimitive_pixels/clusters on).
"analyze": then run the old scripts/pickle_analyzer.py and wtracker.analysis.run.analyze on the two reco outputs and
assert that <stem>_allplots.root (every histogram and graph) and <stem>_alltrks.pkl (every record) are identical;
"waves"/"eudaq": with the wave histograms / the EUDAQ tree of the selected tracks (needs "pixels"); the summary step
(old scripts/postproc_analyzer.py) is compared with it.
Prints a one-line summary.
"""
import math
import os
import pickle
import re
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np

from tests.legacy.oldcode import CONFIG, HIT_ERROR_KEYS, LEGACY, STRIP_KEYS, ensure_root, left_out_sets, old_text

assert ensure_root()
import ROOT  # noqa: E402

from wtracker.config import load  # noqa: E402
from wtracker.config.resolve import DROPPED_KEYS, NEW_KEYS  # noqa: E402
from wtracker.io import eventstore  # noqa: E402
from wtracker.io.runs import facility_of, format_run_number, run_from_file  # noqa: E402
from wtracker.reco.run import reconstruct  # noqa: E402
from wtracker.analysis.run import analyze  # noqa: E402
from wtracker.analysis.summary import Summary  # noqa: E402
from wtracker.reco.noise import noise_scan  # noqa: E402


def set_old_key(text, key, value):
    pat = re.compile(rf"^(\s*{re.escape(key)}\s*=\s*).*$", re.M)
    assert len(pat.findall(text)) == 1, key
    return pat.sub(lambda m: m.group(1) + str(value), text)


def put_old_key(text, section, key, value):
    """set_old_key, or the key added at the top of [section] when the old text does not have it."""
    if re.search(rf"^\s*{re.escape(key)}\s*=", text, re.M):
        return set_old_key(text, key, value)
    pat = re.compile(rf"^\[{re.escape(section)}\][^\n]*\n", re.M)
    assert len(pat.findall(text)) == 1, section
    return pat.sub(lambda m: m.group(0) + f"{key} = {value}\n", text, count=1)


def old_material(text, values):
    """23 Dec 2026: the E320 setups carry the FR-4 board on the last chip rows (fit_material_extra/rows), which the
    old configs they came from do not: the same values into the old text, in its format."""
    if values.get("fit_material_rows") is None:
        return text
    items = " ".join(f"{it['name']}:{it['thickness_mm']}:{it['X0_mm']}" for it in values["fit_material_extra"] or [])
    text = put_old_key(text, "FIT", "fit_material_extra", items)
    return put_old_key(text, "FIT", "fit_material_rows", " ".join(str(r) for r in values["fit_material_rows"]))


# ------------------------------------------------------------------------------------------------ events
def same(a, b, path="event"):
    if hasattr(type(a), "__slots__") and not isinstance(a, np.ndarray):
        assert type(a).__name__ == type(b).__name__, f"{path}: {type(a).__name__} vs {type(b).__name__}"
        for s in type(a).__slots__:
            assert hasattr(a, s) == hasattr(b, s), f"{path}.{s}"
            if hasattr(a, s):
                same(getattr(a, s), getattr(b, s), f"{path}.{s}")
    elif isinstance(a, dict):
        assert type(b) is dict and list(a.keys()) == list(b.keys()), f"{path}: keys {list(a)[:8]} vs {list(b)[:8]}"
        for k in a:
            same(a[k], b[k], f"{path}[{k!r}]")
    elif isinstance(a, (list, tuple)):
        assert type(a) is type(b) and len(a) == len(b), f"{path}: {type(a).__name__}[{len(a)}] vs {type(b).__name__}[{len(b)}]"
        for k, (x, y) in enumerate(zip(a, b)):
            same(x, y, f"{path}[{k}]")
    elif isinstance(a, np.ndarray):
        assert isinstance(b, np.ndarray) and a.dtype == b.dtype and a.shape == b.shape, f"{path}: array type/shape"
        assert np.array_equal(a, b, equal_nan=True), f"{path}: {a} vs {b}"
    elif hasattr(a, "__dict__"):
        assert type(a).__name__ == type(b).__name__, path
        same(vars(a), vars(b), path)
    else:
        assert type(a).__name__ == type(b).__name__, f"{path}: {type(a).__name__} vs {type(b).__name__}"
        if isinstance(a, float) and math.isnan(a):
            assert math.isnan(b), path
        else:
            assert a == b, f"{path}: {a!r} vs {b!r}"


def _ns_end_fixed(a, b):
    """23 Dec 2026: MyTreeMeta stores run_end in ns in the June 2026 E320 files, and run_start in ns in the ELI ones
    (Dec 2025, Sep 2026). The old code read both as ms: dates tens of millions of years ahead and dur -1 ("Problem
    with Meta tree."); the new one converts them (io.runs.to_ms). Only that difference is let through: an old date
    beyond the year 9999 whose new date is a real one (2000-2100), the other date and the run equal."""
    mo, mn = getattr(a, "meta", None), getattr(b, "meta", None)
    if mo is None or mn is None or not isinstance(mo.start, str) or mo.run != mn.run:
        return
    year = lambda t: int(t.split(",")[0].split("/")[-1])
    fixed = lambda o, n: o == n or (year(o) > 9999 and 2000 <= year(n) <= 2100)
    if (mo.start, mo.end) != (mn.start, mn.end) and fixed(mo.start, mn.start) and fixed(mo.end, mn.end) and mn.dur >= 0:
        mo.start, mo.end, mo.dur = mn.start, mn.end, mn.dur


def compare_events(old_files, new_files, keep_pixels):
    """Event by event. Without RUN.saveprimitive_pixels the new events have no cluster pixel lists (on purpose): the
    old events are compared after dropping theirs, and the clusters must have had pixels before."""
    assert [p.name for p in old_files] == [p.name for p in new_files], (old_files, new_files)
    n = ntrk = 0
    for po, pn in zip(old_files, new_files):
        eo, en = list(eventstore.read_file(po)), list(eventstore.read_file(pn))
        assert len(eo) == len(en), f"{po.name}: {len(eo)} vs {len(en)} events"
        for k, (a, b) in enumerate(zip(eo, en)):
            if not keep_pixels:
                cls = [c for cc in a.clusters.values() for c in cc] + [c for t in a.tracks for c in t.trkcls.values()]
                assert all(len(c.pixels) == c.n > 0 for c in cls), f"{po.name}[{k}]: old cluster without pixels"
                a.drop_cluster_pixels()
            _ns_end_fixed(a, b)
            same(a, b, f"{po.name}[{k}]")
            ntrk += len(a.tracks or [])
        n += len(eo)
    return n, ntrk


# ------------------------------------------------------------------------------------------------ histograms
def _buf(view, n):
    view.reshape((n,))
    return np.array(view, copy=True)


def walk(d, prefix=""):
    out = {}
    for key in d.GetListOfKeys():
        obj = key.ReadObj()
        name = prefix + key.GetName()
        if obj.InheritsFrom("TDirectory"):
            out.update(walk(obj, name + "/"))
        else:
            assert name not in out, f"duplicate key {name}"
            out[name] = obj
    return out


def axis_sig(ax):
    edges = [ax.GetBinLowEdge(i) for i in range(1, ax.GetNbins() + 2)]
    labels = [ax.GetBinLabel(i) for i in range(1, ax.GetNbins() + 1)] if ax.GetLabels() else []
    return ax.GetNbins(), edges, labels, ax.GetTitle()


def compare_graphs(name, a, b):
    n = a.GetN()
    assert n == b.GetN(), f"{name}: {n} vs {b.GetN()} points"
    assert a.GetTitle() == b.GetTitle() and a.GetName() == b.GetName(), name
    for get in ("GetX", "GetY", "GetEXlow", "GetEXhigh", "GetEYlow", "GetEYhigh"):
        va, vb = getattr(a, get)(), getattr(b, get)()
        if not va and not vb:
            continue
        assert np.array_equal(_buf(va, n), _buf(vb, n)), f"{name}: {get}"


def _labels(h):
    ax = h.GetXaxis()
    return {ax.GetBinLabel(i): h.GetBinContent(i) for i in range(1, h.GetNbinsX() + 1) if ax.GetBinLabel(i)}


def compare_cutflow(a, b):
    """A job that leaves out cut-flow stages (CUTS.cuts): every stage it counts counts as in the old run, in the
    old order, and nothing else is filled."""
    la, lb = _labels(a), _labels(b)
    assert list(lb) == [s for s in la if s in lb], f"h_cutflow stages: old {list(la)}, new {list(lb)}"
    for s in lb:
        assert la[s] == lb[s], f"h_cutflow {s}: {la[s]} vs {lb[s]}"
    assert b.GetBinContent(len(lb) + 1) == 0 and b.GetBinContent(0) == 0, "h_cutflow: a bin beyond the stages is filled"
    return a.GetEntries() > 0


def check_masked_noise(path, cfg):
    """The _masked noise histograms (new, 23 Dec 2026) are the scan's with exactly the masked pixels emptied."""
    from wtracker.reco.pixels import load_noise_mask
    masked = load_noise_mask(path, cfg, log=lambda *a, **k: None)
    tf = ROOT.TFile(str(path))
    for det in cfg["detectors"]:
        for kind in ("1D", "2D"):
            h, m = tf.Get(f"h_noisescan_pix_occ_{kind}_{det}"), tf.Get(f"h_noisescan_pix_occ_{kind}_{det}_masked")
            n = h.GetNcells()
            a, b = _buf(h.GetArray(), n).copy(), _buf(m.GetArray(), n)
            h2 = tf.Get(f"h_noisescan_pix_occ_2D_{det}")
            for x, y in masked[det].values():
                a[h2.FindBin(x, y)] = 0
            assert np.array_equal(a, b), f"{det} {kind}: the _masked histogram is not the scan minus the mask"
    tf.Close()


def hough_names(cfg):
    """The Hough plots (analysis.hough_plots), whose ranges follow the detector and the seeding binning since
    29 Dec 2026 (the user): fixed in the old code."""
    return {"hWaves_zx", "hWaves_zy", "hWaves_zx_intersections", "hWaves_zy_intersections"} | \
           {f"h_tunnel_width_{k}_{d}" for d in cfg["detectors"] for k in "xy"}


def compare_histograms(fold, fnew, skip_new=(), rebinned=(), rebinned_filled=True):
    """skip_new: name suffixes of histograms only the new code writes (checked apart). rebinned: names whose binning
    changed on purpose: the same number of fills and the same total content (under- and overflow included) when the
    old code filled them too (rebinned_filled), else only present."""
    to, tn = ROOT.TFile(str(fold)), ROOT.TFile(str(fnew))
    ho, hn = walk(to), walk(tn)
    hn = {k: v for k, v in hn.items() if not k.endswith(tuple(skip_new))} if skip_new else hn
    assert list(ho) == list(hn), f"histogram keys differ: only old {sorted(set(ho) - set(hn))[:10]}, only new {sorted(set(hn) - set(ho))[:10]}"
    nfilled = 0
    for name in ho:
        a, b = ho[name], hn[name]
        assert a.ClassName() == b.ClassName(), f"{name}: {a.ClassName()} vs {b.ClassName()}"
        if name in rebinned:
            if rebinned_filled:
                assert a.GetEntries() == b.GetEntries(), f"{name}: entries {a.GetEntries()} vs {b.GetEntries()}"
                ta, tb = _buf(a.GetArray(), a.GetNcells()).sum(), _buf(b.GetArray(), b.GetNcells()).sum()
                assert ta == tb, f"{name}: total content {ta} vs {tb}"
                nfilled += a.GetEntries() > 0
            continue
        if name.endswith("h_cutflow") and list(_labels(a)) != list(_labels(b)):
            nfilled += compare_cutflow(a, b)
            continue
        if a.InheritsFrom("TGraph"):
            compare_graphs(name, a, b)
            continue
        assert a.GetTitle() == b.GetTitle(), name
        assert a.GetLineColor() == b.GetLineColor() and a.GetMarkerColor() == b.GetMarkerColor(), name
        for ax in ("GetXaxis", "GetYaxis", "GetZaxis"):
            assert axis_sig(getattr(a, ax)()) == axis_sig(getattr(b, ax)()), f"{name}: {ax}"
        n = a.GetNcells()
        ca, cb = _buf(a.GetArray(), n), _buf(b.GetArray(), n)
        if not np.array_equal(ca, cb):
            i = np.flatnonzero(ca != cb)
            raise AssertionError(f"{name}: {len(i)} cells differ, e.g. cell {i[0]}: {ca[i[0]]} vs {cb[i[0]]}")
        sa, sb = a.GetSumw2(), b.GetSumw2()
        assert sa.GetSize() == sb.GetSize(), f"{name}: Sumw2 size {sa.GetSize()} vs {sb.GetSize()}"
        if sa.GetSize():
            assert np.array_equal(_buf(sa.GetArray(), sa.GetSize()), _buf(sb.GetArray(), sb.GetSize())), f"{name}: Sumw2"
        assert a.GetEntries() == b.GetEntries(), f"{name}: entries {a.GetEntries()} vs {b.GetEntries()}"
        st_a, st_b = np.zeros(13), np.zeros(13)
        a.GetStats(st_a)
        b.GetStats(st_b)
        assert np.array_equal(st_a, st_b), f"{name}: stats {st_a} vs {st_b}"
        nfilled += a.GetEntries() > 0
    return len(ho), nfilled


# ------------------------------------------------------------------------------------------------ main
def main():
    job, run, first, nmax, workers, work = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), Path(sys.argv[6])
    extras = set(sys.argv[7:])
    given = [x.split("=", 1)[1] for x in extras if x.startswith("raw=")]   # the raw file of the test, when not the catalog's
    extras -= {f"raw={x}" for x in given}
    cfg0 = load(CONFIG / "jobs" / job, run=run, data_root=LEGACY)
    src = Path(given[0]) if given else Path(cfg0["inputfile"])
    oldrun = format_run_number(run_from_file(src.name, cfg0["is_file_per_shot"]), facility_of(str(src)))
    if not src.exists():
        src = src.parent / oldrun / src.name
    assert src.exists(), src
    assert facility_of(str(work)) is None, f"the work path {work} looks like an E320/ELI path: the old code would be confused"

    # the old layout below <work>/old: <data dir>/runs/<raw> -> the real raw file; the old code copies it into run_<N>/
    rel = Path(cfg0["inputfile"]).relative_to(LEGACY)
    raw = work / "old" / rel
    raw.parent.mkdir(parents=True)
    raw.symlink_to(src.resolve())
    rundir = raw.parent / oldrun
    rundir.mkdir()
    stem = raw.name.removesuffix(".root")
    realrun = src.parent / oldrun if src.parent.name != oldrun else src.parent
    if "noise" in extras:
        shutil.copy(realrun / f"{stem}_noise.root", rundir / f"{stem}_noise.root")
    if "badtriggers" in extras:
        (rundir / "beam_quality").mkdir()
        shutil.copy(realrun / "beam_quality" / f"{stem}_BadTriggers.pkl", rundir / "beam_quality" / f"{stem}_BadTriggers.pkl")
    (work / "DetectorEvent").symlink_to(LEGACY / "DetectorEvent")

    text = old_text(job, run)
    for k in HIT_ERROR_KEYS:
        text = set_old_key(text, k, int(cfg0[k]) if isinstance(cfg0[k], bool) else cfg0[k])
    for k in STRIP_KEYS:
        if k in cfg0.map:
            text = put_old_key(text, "CUTS", k, cfg0[k])
    text = old_material(text, cfg0.values)
    sets = [f"RUN.nCPU={workers}"] + left_out_sets(text, cfg0)
    for k, v in (("inputfile", raw), ("nCPU", workers), ("first2process", first), ("nmax2process", nmax)):
        text = set_old_key(text, k, v)
    if "displays" in extras:
        for k in ("plot_online_evtdisp", "plot_offline_evtdisp"):
            text = set_old_key(text, k, 1)
            sets.append(f"PLOT.{k}=true")
    if "pixels" in extras:  # keep the pixels (and the clusters) in the events, so the pixel lists are compared too
        for k in ("saveprimitive_pixels", "saveprimitive_clusters"):
            text = set_old_key(text, k, 1)
            sets.append(f"RUN.{k}=true")
    conf = work / "old_config.txt"
    conf.write_text(text)
    env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1", PYTHONPATH=os.pathsep.join([str(Path(__file__).parent / "stubs")] + [p for p in sys.path if "root" in p.lower()]),
               DYLD_LIBRARY_PATH=str(LEGACY / "DetectorEvent" / cfg0["detevtlib"]),
               LD_LIBRARY_PATH=str(LEGACY / "DetectorEvent" / cfg0["detevtlib"]))
    if "noisescan" in extras:
        r = subprocess.run([sys.executable, "-B", str(LEGACY / "scripts" / "noise_analyzer.py"), "-conf", str(conf)],
                           cwd=work, env=env, capture_output=True, text=True, stdin=subprocess.DEVNULL)
        (work / "old_noise.log").write_text(r.stdout + r.stderr)
        assert r.returncode == 0, f"old noise scan failed, see {work / 'old_noise.log'}:\n{r.stderr[-3000:]}"
        cfgn = load(CONFIG / "jobs" / job, run=run, inputfile=str(raw), first=first, nmax=nmax, set_items=sets)
        with open(work / "new_noise.log", "w") as qn:
            rn = noise_scan(cfgn, work / "new", log=lambda *a, **k: print(*a, file=qn, **k))
        nn, nnf = compare_histograms(rundir / f"{stem}_noise.root", rn.path, skip_new=("_masked",))
        check_masked_noise(rn.path, cfgn)
        print(f"OK noise: histograms={nn} events={rn.n_events} masked={sum(rn.masked.values())}")
    r = subprocess.run([sys.executable, "-B", str(LEGACY / "scripts" / "multiproc_analyzer.py"), "-conf", str(conf)],
                       cwd=work, env=env, capture_output=True, text=True)
    (work / "old.log").write_text(r.stdout + r.stderr)
    assert r.returncode == 0, f"old reco failed, see {work / 'old.log'}:\n{r.stderr[-3000:]}"
    errs = [ln for ln in r.stdout.splitlines() if ln.startswith("Error:")]
    assert not errs, f"an old worker died: {errs[:3]} (see {work / 'old.log'})"

    # the same with wtracker, on the same input (it finds the noise scan / bad-trigger list in the old run folder)
    cfg = load(CONFIG / "jobs" / job, run=run, inputfile=str(raw), first=first, nmax=nmax, set_items=sets)
    quiet = open(work / "new.log", "w")
    res = reconstruct(cfg, work / "new", workers=workers, log=lambda *a, **k: print(*a, file=quiet, **k))
    quiet.close()

    hname = f"{stem}{cfg['hfilesufx']}.root"
    nh, nfilled = compare_histograms(rundir / hname, res.paths.histograms)
    old_pkls = sorted(rundir.glob(f"{stem}_[0-9]*.pkl"), key=lambda p: int(p.stem.rsplit("_", 1)[1]))
    nev, ntrk = compare_events(old_pkls, res.paths.event_files(), cfg["saveprimitive_pixels"])
    size_old = sum(p.stat().st_size for p in old_pkls)
    size_new = sum(p.stat().st_size for p in res.paths.event_files())
    with open(rundir / "config_used" / f"{stem}_config.pkl", "rb") as f:
        cold = pickle.load(f)
    with open(res.paths.config_used, "rb") as f:
        cnew = pickle.load(f)
    # the new map has the NEW_KEYS more (facility and its properties, ...), the removed keys less (runnums)
    cold = {k: v for k, v in cold.items() if k not in DROPPED_KEYS}
    if cnew["cuts"] != cold["cuts"]:   # cut-flow stages the job leaves out
        assert cnew["cuts"] == [c for c in cold["cuts"] if c in cnew["cuts"]], (cold["cuts"], cnew["cuts"])
        cold["cuts"] = cnew["cuts"]
    assert set(cnew) - set(cold) == NEW_KEYS and not set(cold) - set(cnew), (set(cnew) ^ set(cold))
    for k in cold:
        same(cold[k], cnew[k], f"config[{k!r}]")
    print(f"OK histograms={nh} filled={nfilled} events={nev} tracks={ntrk} files={len(old_pkls)} "
          f"event-file size old={size_old / 1e6:.2f} MB new={size_new / 1e6:.2f} MB")
    if "analyze" in extras:
        compare_analysis(conf, env, work, rundir, stem, cfg, extras)
    if "displays" in extras:
        # the old code also drew a PDF per event; the new one draws only the html page (the user, 25 Dec 2026)
        # and adds index.html, the list to browse them
        old_d = sorted(p.name for p in (rundir / "event_displays").iterdir() if p.suffix != ".pdf")
        new_d = sorted(p.name for p in res.paths.displays.iterdir() if p.name != "index.html")
        assert old_d == new_d, f"event displays: only old {sorted(set(old_d) - set(new_d))[:6]}, only new {sorted(set(new_d) - set(old_d))[:6]}"
        assert any(n.endswith(".html") for n in new_d) and (res.paths.displays / "index.html").exists(), new_d[:6]
        print(f"OK displays: files={len(new_d)}")


def compare_analysis(conf, env, work, rundir, stem, cfg, extras):
    flags = ["-wave", "1" if "waves" in extras else "0", "-eudq", "1" if "eudaq" in extras else "0", "-toys", "0"]
    r = subprocess.run([sys.executable, "-B", str(LEGACY / "scripts" / "pickle_analyzer.py"), "-conf", str(conf), *flags],
                       cwd=work, env=env, capture_output=True, text=True)
    (work / "old_analyze.log").write_text(r.stdout + r.stderr)
    assert r.returncode == 0, f"old analysis failed, see {work / 'old_analyze.log'}:\n{r.stderr[-3000:]}"
    quiet = open(work / "new_analyze.log", "w")
    res = analyze(cfg, work / "new", waves="waves" in extras, eudaq="eudaq" in extras,
                  log=lambda *a, **k: print(*a, file=quiet, **k))
    quiet.close()
    # the Hough plots: new ranges (29 Dec 2026); the old code filled them (and the tunnel widths) only with -wave 1
    nh, nfilled = compare_histograms(rundir / f"{stem}_allplots.root", res.paths.dir / f"{stem}_allplots.root",
                                     skip_new=("h_hough_class",), rebinned=hough_names(cfg),
                                     rebinned_filled="waves" in extras)
    old_t = list(eventstore.read_file(rundir / f"{stem}_alltrks.pkl"))
    new_t = list(eventstore.read_file(res.paths.dir / f"{stem}_alltrks.pkl"))
    for rec in new_t:   # the event's Hough axes, for the tunnel widths of combine (29 Dec 2026)
        assert set(rec.pop("hough_space")) >= {"zx_xbins", "zx_ymax", "zy_xbins", "zy_ymax"}
    if not cfg["saveprimitive_pixels"]:  # the track objects in the records lose their pixel lists like the events
        for rec in old_t:
            for c in rec["track"].trkcls.values():
                assert len(c.pixels) == c.n > 0, "old record cluster without pixels"
                c.pixels = []
    same(old_t, new_t, "alltrks")
    neudaq = 0
    if "eudaq" in extras:
        name = f"tree_with_HT_selected_tracks_only_Run{run_from_file(cfg['inputfile'], cfg['is_file_per_shot'])}.root"
        neudaq = compare_eudaq(work / name, res.paths.dir / name)
    for f in (f"{stem}_allplots.pdf", f"{stem}_multiplicities_vs_triggers.pdf"):
        assert (res.paths.dir / f).stat().st_size > 0, f
    # the summary of the reco histograms
    r = subprocess.run([sys.executable, "-B", str(LEGACY / "scripts" / "postproc_analyzer.py"), "-conf", str(conf)],
                       cwd=work, env=env, capture_output=True, text=True)
    (work / "old_summary.log").write_text(r.stdout + r.stderr)
    assert r.returncode == 0, f"old summary failed, see {work / 'old_summary.log'}:\n{r.stderr[-3000:]}"
    sm = Summary(cfg, res.paths, log=lambda *a, **k: print(*a, file=open(work / "new_summary.log", "a"), **k))
    sm.run()
    ns, _ = compare_histograms(rundir / sm.root_path.name, sm.root_path)
    print(f"OK analysis: histograms={nh} filled={nfilled} track records={len(old_t)} summary histograms={ns}"
          + (f" eudaq entries={neudaq}" if "eudaq" in extras else ""))


def compare_eudaq(fold, fnew):
    """The EUDAQ tree: every pixel of every chip of every stave of every entry."""
    def dump(path):
        f = ROOT.TFile(str(path))
        t = f.Get("MyTree")
        out = []
        for i in range(t.GetEntries()):
            t.GetEntry(i)
            e = t.event
            out.append((e.trg_n, e.ts_begin, e.ts_end,
                        [[(c.chip_id, [(p.ix, p.iy) for p in c.hits]) for c in s.ch_ev_buffer] for s in e.st_ev_buffer]))
        m = f.Get("MyTreeMeta")
        m.GetEntry(0)
        meta = (m.run_meta_data.run_number, m.run_meta_data.run_start, m.run_meta_data.run_end)
        f.Close()
        return out, meta
    a, b = dump(fold), dump(fnew)
    assert a == b, "EUDAQ trees differ"
    return len(a[0])


if __name__ == "__main__":
    main()
