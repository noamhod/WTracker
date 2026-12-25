# WTracker - written by Noam Tal Hod (noam.hod@weizmann.ac.il)
"""E320 beam quality: the bad-trigger list of a beam run, `wtracker e320 beam-quality` (was
scripts/trigger_analyzer_new.py; the selection is unchanged).

Every trigger carries the EPICS process variables (PVs) of the beam line (DetectorEvent 2026 and later:
``event.ev_epics_frame.pv_map``). For each PV group of the [BEAMQUALITY] section (toroids, PMTs, RadMon, BPM charges)
a threshold is set at nsigma standard deviations from the mean of the run, after trimming the fraction frac of the
most extreme triggers on the side that is cut:

    BEAMQUALITY.<pv> = [apply, nsigma, frac],   BEAMQUALITY.<group>_direction = "up" | "down" | "both"

A trigger fails when a PV is beyond its threshold, or when a chip has more than BEAMQUALITY.maxocc fired pixels (the
old scripts took it on the command line; --maxocc overrides it). A failed trigger also removes the trigger before it. The list goes to ``beam_quality/<stem>_BadTriggers.pkl`` in the run's
output folder, where `wtracker reco` and `analyze` read it when RUN.checkbadtriggers is on.

The Feb 2025 files (DetectorEvent 20250223) have no PV map: the PVs are fields of ``event.epics_frame``. Those runs
were analysed by the older scripts/trigger_analyzer.py, which is what this module does when it finds that format:
the fields are read instead of the map (betax, betay, E_img and the DTORT2 camera are not there and stay 0), a
threshold cuts whatever its sign (the newer script ignores a threshold <= 0), and the first trigger keeps its
number. The old script hard-coded its thresholds for runs 502, 503 and 510; for 502 and 503 they are in the
[BEAMQUALITY] overrides of the run catalogs.

Outputs, in <run folder>/beam_quality/:
    <stem>_BadTriggers.pkl              the trigger numbers to drop
    <stem>_trigger_analysis.root/.pdf   every PV and the fired pixels per chip vs trigger, with the thresholds
    <stem>_trigger_analysis_hits.pdf    the pixel occupancy per chip (with --hits)
    <stem>_pvs_vs_hits_<group>.pdf      the toroids, PMTs, BPMs and RadMon next to the fired pixels of the first chip
"""
from __future__ import annotations

import pickle
import time
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from ...errors import WTrackerError
from ...io.paths import RunPaths, find_raw_file
from ...io.raw import RawFile
from ...io.runs import facility_of, human_timestamp_ns

# name in the outputs -> EPICS PV
PVS = {
    "dipole": "LI20:LGPS:3330:BACT",
    "q0act": "LI20:LGPS:3141:BACT",
    "q1act": "LI20:LGPS:3261:BACT",
    "q2act": "LI20:LGPS:3091:BACT",
    "m12": "SIOC:SYS1:ML00:CALCOUT054",
    "m34": "SIOC:SYS1:ML00:CALCOUT055",
    "E_img": "SIOC:SYS1:ML00:CALCOUT051",
    "z_img": "SIOC:SYS1:ML00:CALCOUT053",
    "z_obj": "SIOC:SYS1:ML00:CALCOUT052",
    "xcoract": "LI20:XCOR:3276:BACT",
    "rad": "RADM:LI20:1:CH01:MEAS",
    "toro2040": "TORO:LI20:2040:TMIT_PC",
    "toro2452": "TORO:LI20:2452:TMIT_PC",
    "toro3163": "TORO:LI20:3163:TMIT_PC",
    "toro3255": "TORO:LI20:3255:TMIT_PC",
    "foilm1": "XPS:LI20:MC05:M1.RBV",
    "foilm2": "XPS:LI20:MC05:M2.RBV",
    "yag": "XPS:LI20:MC10:M1.RBV",
    "pmt3060": "PMT:LI20:3060:QDCRAW",
    "pmt3070": "PMT:LI20:3070:QDCRAW",
    "pmt3179": "PMT:LI20:3179:QDCRAW",
    "pmt3350": "PMT:LI20:3350:QDCRAW",
    "pmt3360": "PMT:LI20:3360:QDCRAW",
    "bpm_pb_3156": "BPMS:LI20:3156:TMIT",
    "bpm_q0_3218": "BPMS:LI20:3218:TMIT",
    "bpm_q1_3265": "BPMS:LI20:3265:TMIT",
    "bpm_q2_3315": "BPMS:LI20:3315:TMIT",
    "betax": "SIOC:SYS1:ML00:AO395",
    "betay": "SIOC:SYS1:ML00:AO396",
    "DTORT2_x": "CAMR:LI20:107:X",
    "DTORT2_y": "CAMR:LI20:107:Y",
    "DTORT2_xrms": "CAMR:LI20:107:XRMS",
    "DTORT2_yrms": "CAMR:LI20:107:YRMS",
    "DTORT2_cnts": "CAMR:LI20:107:SUM",
}

# the same names in the older format (DetectorEvent 20250223): name in the outputs -> field of event.epics_frame
OLD_FIELDS = {
    "dipole": "espec_dipole_bact",
    "q0act": "espec_quad0_bact",
    "q1act": "espec_quad1_bact",
    "q2act": "espec_quad2_bact",
    "m12": "mcalc_m12",
    "m34": "mcalc_m34",
    "z_img": "mcalc_z_im",
    "z_obj": "mcalc_z_obj",
    "xcoract": "espec_xcor_bact",
    "rad": "radm_li20_1_ch01_meas",
    "toro2040": "toro_li20_2040_tmit_pc",
    "toro2452": "toro_li20_2452_tmit_pc",
    "toro3163": "toro_li20_3163_tmit_pc",
    "toro3255": "toro_li20_3255_tmit_pc",
    "foilm1": "xps_li20_mc05_m1_rbv",
    "foilm2": "xps_li20_mc05_m2_rbv",
    "yag": "yag_hm_rbv",
    "pmt3060": "pmt_s20_3060",
    "pmt3070": "pmt_s20_3070",
    "pmt3179": "pmt_s20_3179",
    "pmt3350": "pmt_s20_3350",
    "pmt3360": "pmt_s20_3360",
    "bpm_pb_3156": "bpm_pb_3156_tmit",
    "bpm_q0_3218": "bpm_quad0_3218_tmit",
    "bpm_q1_3265": "bpm_quad1_3265_tmit",
    "bpm_q2_3315": "bpm_quad2_3315_tmit",
}

# the cuts, in the order they are tried: (PV name, config key of [apply, nsigma, frac], config key of the direction)
CUTS = [(f"toro{t}", f"toro{t}", "toro_direction") for t in ("2040", "2452", "3163", "3255")] + \
       [(f"pmt{t}", f"pmt{t}", "pmt_direction") for t in ("3060", "3070", "3179", "3350", "3360")] + \
       [("rad", "radmon", "radmon_direction")] + \
       [(b, b, "bpm_direction") for b in ("bpm_pb_3156", "bpm_q0_3218", "bpm_q1_3265", "bpm_q2_3315")]

# the colours of the graphs (ROOT colour indices; kBlack=1, kRed=2, kGreen+1=417, kGreen+2=418, kBlue=4, kOrange+1=801)
COLOURS = {"dt": 1, "dipole": 1, "q0act": 1, "q1act": 2, "q2act": 417, "m12": 1, "m34": 2, "xcoract": 2, "rad": 1,
           "foilm1": 1, "foilm2": 2, "toro2040": 1, "toro2452": 2, "toro3163": 4, "toro3255": 418, "yag": 1,
           "pmt3060": 1, "pmt3070": 2, "pmt3179": 4, "pmt3350": 418, "pmt3360": 801, "bpm_pb_3156": 1,
           "bpm_q0_3218": 1, "bpm_q1_3265": 2, "bpm_q2_3315": 4, "betax": 1, "betay": 2, "DTORT2_x": 1,
           "DTORT2_y": 2, "DTORT2_xrms": 1, "DTORT2_yrms": 2, "DTORT2_cnts": 1}
DET_COLOURS = [1, 2, 4, 418, 801]
# the graphs of the PVs, in the order they are written
GRAPHS = ["dt", "dipole", "q0act", "q1act", "q2act", "m12", "m34", "xcoract", "rad", "foilm1", "foilm2", "toro2040",
          "toro2452", "toro3163", "toro3255", "yag", "pmt3060", "pmt3070", "pmt3179", "pmt3350", "pmt3360",
          "bpm_pb_3156", "bpm_q0_3218", "bpm_q1_3265", "bpm_q2_3315", "betax", "betay", "DTORT2_x", "DTORT2_y",
          "DTORT2_xrms", "DTORT2_yrms", "DTORT2_cnts"]


def trim(arr, direction, frac):
    """The sorted values without the fraction frac at the cut side (both sides: the low side, as the old code)."""
    srt = np.sort(arr)
    ntrim = int(frac * len(arr))
    return srt[:-ntrim] if direction == "up" else srt[ntrim:]


def threshold(name, arr, direction, apply=1, nsigma=3, frac=0., log=print):
    """(down, up) thresholds; a side that is not cut is 0 (and with apply = 0: -1e20, +1e20). A threshold <= 0
    does not cut."""
    if int(apply) == 0:
        return -1e20, +1e20
    arr0 = trim(arr, direction, frac) if frac > 0. else arr.copy()
    avg = np.average(arr0)
    std = np.std(arr0)
    up = dn = 0
    if direction == "down":
        dn = avg - nsigma * std
    elif direction == "up":
        up = avg + nsigma * std
    elif direction == "both":
        dn = avg - nsigma * std
        up = avg + nsigma * std
    else:
        raise WTrackerError(f"BEAMQUALITY: the direction of {name} can be up/down/both, got {direction!r}")
    if direction == "up":
        nremoved = int(np.sum(arr > up))
    elif direction == "down":
        nremoved = int(np.sum(arr < dn))
    else:
        nremoved = int(np.sum((arr < dn) | (arr > up)))
    log(f"Threshold for {name} is: thr_up={up:.3f} thr_dn={dn:.3f} for avg={avg:.3f}, std={std:.5f} and "
        f"nsigma={nsigma}. Triggers removed: {nremoved} ({(nremoved / len(arr)) * 100:.2f}%)")
    return dn, up


@dataclass
class BeamData:
    """What is read from the raw file, one array element per trigger."""
    trg: np.ndarray
    hits: dict                       # detector -> fired pixels per trigger
    pv: dict                         # name -> values (zeros where a trigger has no PVs, or without --pvs)
    times: list                      # the human-readable start time of each trigger
    histos: dict
    old_format: bool = False         # the PVs came from event.epics_frame (Feb 2025, trigger_analyzer.py)


def read(cfg, raw: Path, first: int, last: int, pvs: bool, fill_hits: bool, maxocc: float, log=print) -> BeamData:
    """Entries first .. last-1 of the raw file."""
    from ...io.rootenv import import_root
    ROOT = import_root()
    n = last - first
    dets = list(cfg["detectors"])
    nx, ny = cfg["npix_x"], cfg["npix_y"]
    histos = {f"h_pix_occ_2D_{d}": ROOT.TH2D(f"h_pix_occ_2D_{d}", ";x;y;Hits", nx + 1, -0.5, nx + 0.5, ny + 1, -0.5, ny + 0.5)
              for d in dets}
    histos.update({
        "h_ntrgs": ROOT.TH1D("h_ntrgs", ";;Triggers", 1, 0, 1),
        "h_m34": ROOT.TH1D("h_m34", ";;M_{34} [m]", 1, 0, 1),
        "h_q0act": ROOT.TH1D("h_q0act", ";;Quad0 gradient [kG/m]", 1, 0, 1),
        "h_q1act": ROOT.TH1D("h_q1act", ";;Quad1 gradient [kG/m]", 1, 0, 1),
        "h_q2act": ROOT.TH1D("h_q2act", ";;Quad2 gradient [kG/m]", 1, 0, 1),
        "h_xcoract": ROOT.TH1D("h_xcoract", ";;XCORR gradient [kG*m]", 1, 0, 1),
        "h_time": ROOT.TH1D("h_time", ";Processing time [ms];Triggers", 500, 0, 50),
        "h_radmon": ROOT.TH1D("h_radmon", ";RadMon [mRem/h];Triggers", 500, 0, 10),
    })
    trg = np.zeros(n)
    hits = {d: np.zeros(n) for d in dets}
    pv = {k: np.zeros(n) for k in ["dt"] + list(PVS)}
    times = []
    stvchp2det = cfg["stvchp2det"]
    old = False
    with RawFile(raw, cfg) as f:
        if f.n_events < last:
            raise WTrackerError(f"{raw} has {f.n_events} entries: the last entry asked for is {last - 1}")
        for c, (i, entry) in enumerate(f.entries(first, last - 1)):
            evt = entry.event
            if c == 0:
                old = not hasattr(evt, "ev_epics_frame")
                if old:
                    log("the PVs are fields of epics_frame (DetectorEvent 20250223): the selection of the older "
                        "trigger_analyzer.py")
            ts_bgn = evt.ts_begin
            trg[c] = evt.trg_n
            times.append(human_timestamp_ns(ts_bgn))
            dt = (evt.ts_end - ts_bgn) / 1e6
            pv["dt"][c] = dt
            if pvs and old:
                ef = evt.epics_frame
                for k, fld in OLD_FIELDS.items():
                    pv[k][c] = getattr(ef, fld)
                histos["h_time"].Fill(dt)
                histos["h_radmon"].Fill(pv["rad"][c])
            elif pvs:
                m = evt.ev_epics_frame.pv_map
                if len(m) > 0:
                    for k, name in PVS.items():
                        pv[k][c] = float(str(m[name].value))
                    histos["h_time"].Fill(dt)
                    histos["h_radmon"].Fill(pv["rad"][c])
            stave = evt.st_ev_buffer[0]
            chips = stave.ch_ev_buffer
            for ichip in range(chips.size()):
                det = stvchp2det.get((stave.stave_id, chips[ichip].chip_id))
                if det is None:
                    continue
                h = chips[ichip].hits
                nhits = h.size()
                hits[det][c] = nhits
                if fill_hits and nhits < maxocc:
                    hocc = histos[f"h_pix_occ_2D_{det}"]
                    for ipix in range(nhits):
                        ix, iy = h[ipix]
                        hocc.Fill(ix, iy)
            if c and c % 1000 == 0:
                log(f"   read {c}/{n} triggers")
    if trg[0] != 0 and first == 0 and not old:   # as trigger_analyzer_new.py: the first trigger is numbered 0
        trg[0] = 0
    return BeamData(trg, hits, pv, times, histos, old)


@dataclass
class BeamQualityResult:
    bad_triggers: Path
    n_triggers: int
    n_failed: int                    # triggers that failed a cut
    n_removed: int                   # with the triggers before them
    failed_by: dict = field(default_factory=dict)   # cut -> triggers that failed it first
    seconds: float = 0.


TOROS = ("toro2040", "toro2452", "toro3163", "toro3255")
# the checks of each trigger, in the old order: (label, PV, side); "dn" fails below a positive lower threshold, "up"
# above a positive upper one
CHECKS = [(f"{t} down", t, "dn") for t in TOROS] + [(f"{t} up", t, "up") for t in TOROS] + \
         [(p, p, "up") for p in ("pmt3060", "pmt3070", "pmt3179", "pmt3350", "pmt3360")] + [("radmon", "rad", "up")] + \
         [(b, b, "dn") for b in ("bpm_pb_3156", "bpm_q0_3218", "bpm_q1_3265", "bpm_q2_3315")]


def select(cfg, data: BeamData, maxocc: float, log=print):
    """The cuts. Returns (thresholds {pv: (down, up)}, the failed entries, {trigger: its last failed entry},
    {check: triggers that failed it first}, the final list of trigger numbers)."""
    trg = data.trg
    thr = {}
    for name, key, dkey in CUTS:
        apply, nsigma, frac = cfg[key]
        thr[name] = threshold(name, data.pv[name], cfg[dkey], apply, nsigma, frac, log)
    # which checks cut: trigger_analyzer_new.py skips a threshold <= 0; trigger_analyzer.py (the Feb 2025 format)
    # cuts at any threshold, on the side(s) of the direction only
    dirs = {name: cfg[dkey] for name, _, dkey in CUTS}
    active = {}
    for label, name, side in CHECKS:
        dn, up = thr[name]
        if data.old_format:
            active[label] = dirs[name] in (("down", "both") if side == "dn" else ("up", "both"))
        else:
            active[label] = (dn if side == "dn" else up) > 0
    dets = list(cfg["detectors"])
    failed_idx, failed, removed, failed_by = [], {}, [], {}
    for i in range(len(trg)):
        why = None
        for label, name, side in CHECKS:
            if not active[label]:
                continue
            dn, up = thr[name]
            y = data.pv[name][i]
            if (side == "dn" and y < dn) or (side == "up" and y > up):
                why = label
                break
        if why is None:
            for det in dets:
                if data.hits[det][i] > maxocc:
                    why = "maxocc"
                    break
        if why:
            t = int(trg[i])
            if t not in removed:
                removed.append(t)
            failed_idx.append(i)
            failed[t] = i
            failed_by[why] = failed_by.get(why, 0) + 1
    log(f"Removed triggers: {len(removed)}, which is {len(removed) / len(trg) * 100:.2f}% of the total")
    final = removed.copy()
    for _, i in failed.items():       # the trigger before a failed one goes too
        if i - 1 >= 0:
            t = int(trg[i - 1])
            if t not in final:
                final.append(t)
    log(f"After neighbours removal, removed {len(final)}, which is {len(final) / len(trg) * 100:.2f}% of the total")
    return thr, failed_idx, failed, failed_by, final


def beam_quality(cfg, output_root, first=0, last=None, pvs=True, fill_hits=False, maxocc=None, force=False,
                 log=print) -> BeamQualityResult:
    t0 = time.time()
    if cfg.job is None or cfg.run is None:
        raise WTrackerError("beam-quality needs a job and a run")
    if not cfg["isE320"]:
        raise WTrackerError("beam-quality is an E320 tool (the EPICS PVs of FACET-II)")
    if "toro_direction" not in cfg:
        raise WTrackerError("beam-quality needs the [BEAMQUALITY] windows and directions, which the job leaves out "
                            "(in the profile, or [overrides.BEAMQUALITY] in the run catalog)")
    raw = find_raw_file(cfg["inputfile"], cfg["is_file_per_shot"])
    paths = RunPaths(output_root, cfg.job.name, cfg.run, raw, facility_of(cfg["inputfile"]), cfg["hfilesufx"])
    out = paths.bad_triggers
    if out.exists() and not force:
        raise WTrackerError(f"{out} exists: give --force to redo the beam-quality step")
    out.parent.mkdir(parents=True, exist_ok=True)
    maxocc = cfg["maxocc"] if maxocc is None else maxocc
    log(f"maxocc: {maxocc:g} fired pixels in a chip")
    with RawFile(raw, cfg) as f:
        nent = f.n_events
    last = nent if last is None else last
    log(f"input: {raw}, entries {first} to {last} of {nent}")
    data = read(cfg, raw, first, last, pvs, fill_hits, maxocc, log)
    log(f"beginning:  {data.times[0]}")
    log(f"end of run: {data.times[-1]}")
    thr, failed_idx, failed, failed_by, final = select(cfg, data, maxocc, log)
    with open(out, "wb") as fo:
        pickle.dump(final, fo, protocol=pickle.HIGHEST_PROTOCOL)
    log(f"bad-trigger list: {out}")
    for k in ("m34", "q0act", "q1act", "q2act", "xcoract"):
        data.histos[f"h_{k}"].SetBinContent(1, np.average(data.pv[k]))
    data.histos["h_ntrgs"].SetBinContent(1, len(data.trg))
    stem = out.parent / paths.stem
    graphs = make_graphs(cfg, data, failed_idx, failed)
    write_root(f"{stem}_trigger_analysis.root", graphs, data.histos)
    draw_pages(cfg, data, graphs, thr, f"{stem}_trigger_analysis.pdf", f"{stem}_trigger_analysis_hits.pdf", fill_hits)
    draw_pv_panels(cfg, data, cfg.run, str(stem))
    for k, label in (("dipole", "Dipole"), ("q0act", "Quad_0"), ("q1act", "Quad_1"), ("q2act", "Quad_2"),
                     ("m12", "M_12"), ("m34", "M_34"), ("z_obj", "z_obj"), ("z_img", "z_img"), ("E_img", "E_img"),
                     ("xcoract", "XCORR")):
        log(f"{label + ':':8s} {np.mean(data.pv[k])} +/- {np.std(data.pv[k])}")
    if failed_by:
        log("failed first: " + ", ".join(f"{k}: {v}" for k, v in failed_by.items()))
    return BeamQualityResult(out, len(data.trg), len(failed), len(final), failed_by, time.time() - t0)


# ------------------------------------------------------------------------------------------------------- outputs
def make_graphs(cfg, data: BeamData, failed_idx: list, failed: dict) -> dict:
    from ...io.rootenv import import_root
    ROOT = import_root()
    trg = data.trg
    graphs = {}

    def add(name, y, col=1):
        g = ROOT.TGraph(len(trg), trg, y)
        g.SetName(name)
        g.SetBit(ROOT.TGraph.kIsSortedX)
        g.SetLineColor(col)
        graphs[name] = g
        return g

    fltr = {}
    for det in cfg["detectors"]:
        y = data.hits[det].copy()       # the failed triggers and the ones before them are zeroed
        for i in failed_idx:
            y[i] = 0
        for i in failed.values():
            if i - 1 >= 0:
                y[i - 1] = 0
        fltr[det] = y
    maxhits = max(max(data.hits[d]) for d in cfg["detectors"])
    for det in cfg["detectors"]:
        add(f"hits_vs_trg_{det}", data.hits[det])
        add(f"hits_vs_ent_{det}", data.hits[det])
        add(f"fltr_hits_vs_trg_{det}", fltr[det])
        add(f"fltr_hits_vs_ent_{det}", fltr[det])
    for k in GRAPHS:
        add(k, data.pv[k], COLOURS[k])
    for i, det in enumerate(cfg["detectors"]):
        for pre, what in (("", "fired pixels per trigger;Trigger number;Fired pixels"),
                          ("fltr_", "fired pixels per trigger after filter;Trigger number;Fired pixels after filter")):
            g = graphs[f"{pre}hits_vs_trg_{det}"]
            g.SetTitle(f"{det}: {what}")
            g.SetMaximum(maxhits * 5)
            g.SetMinimum(0.9)
            g.GetXaxis().SetLimits(trg[0], trg[-1])
            g.SetLineColor(DET_COLOURS[i % len(DET_COLOURS)])
    graphs["_maxhits"] = maxhits
    return graphs


def write_root(path, graphs, histos):
    from ...io.rootenv import import_root
    ROOT = import_root()
    f = ROOT.TFile(str(path), "RECREATE")
    if not f or f.IsZombie():
        raise WTrackerError(f"cannot write {path}")
    f.cd()
    for k, g in graphs.items():
        if not k.startswith("_"):
            g.Write()
    for h in histos.values():
        h.Write()
    f.Write()
    f.Close()


def draw_pages(cfg, data: BeamData, graphs, thr, pdf, pdf_hits, fill_hits):
    from ...io.rootenv import import_root
    from ...plotting import set_style
    ROOT = import_root()
    set_style()
    trg = data.trg
    maxhits = graphs["_maxhits"]
    keep = []

    def line(y):
        ln = ROOT.TLine(trg[0], y, trg[-1], y)
        ln.SetLineColor(ROOT.kViolet)
        ln.SetLineStyle(2)
        ln.SetLineWidth(2)
        keep.append(ln)
        return ln

    def page(cname, names, ytitle, labels=None, logy=False, cuts=(), ymin=None, ymax=None, opt="", multi=None):
        """One graph drawn on its own, or several in a TMultiGraph (with a legend when labels are given)."""
        cnv = ROOT.TCanvas(cname, "", 1200, 500)
        keep.append(cnv)
        cnv.SetTicks(1, 1)
        if logy:
            cnv.SetLogy()
        if not (multi or labels):
            frame = graphs[names[0]]
            frame.Draw("al")
        else:
            frame = ROOT.TMultiGraph()
            keep.append(frame)
            for n in names:
                frame.Add(graphs[n])
            if ymin is not None:
                frame.SetMinimum(ymin)
            if ymax is not None:
                frame.SetMaximum(ymax)
            frame.Draw("al")
            if labels:
                leg = ROOT.TLegend(0.4, 0.2, 0.7, 0.5)
                leg.SetFillStyle(4000)
                leg.SetFillColor(0)
                leg.SetTextFont(42)
                leg.SetBorderSize(0)
                keep.append(leg)
                for n, lab in zip(names, labels):
                    leg.AddEntry(graphs[n], lab, "l")
                leg.Draw("same")
        for n in cuts:
            for y in thr[n]:
                ln = line(y)
                ln.SetLineColor(graphs[n].GetLineColor())
                ln.Draw("same")
        frame.SetTitle(f";Trigger number;{ytitle}")
        frame.GetXaxis().SetLimits(trg[0], trg[-1])
        if ymin is not None:
            frame.SetMinimum(ymin)
        if ymax is not None:
            frame.SetMaximum(ymax)
        cnv.RedrawAxis()
        cnv.Update()
        cnv.SaveAs(pdf + opt)

    def hist_page(cname, h, opt=""):
        cnv = ROOT.TCanvas(cname, "", 1200, 500)
        keep.append(cnv)
        cnv.SetTicks(1, 1)
        cnv.SetLogy()
        h.Draw("hist")
        cnv.RedrawAxis()
        cnv.Update()
        cnv.SaveAs(pdf + opt)

    dets = list(cfg["detectors"])
    page("c1", [f"hits_vs_trg_{d}" for d in dets], "Fired pixels", dets, logy=True, ymin=0.9, ymax=maxhits * 5, opt="(")
    page("c2", [f"fltr_hits_vs_trg_{d}" for d in dets], "Fired pixels after filter", dets, logy=True, ymin=0.9,
         ymax=maxhits * 5)
    page("c3", ["dipole"], "Dipole [GeV] (for a 6 mrad deflection at 10 GeV)", multi=True, ymin=0, ymax=13.1)
    page("c3.1", ["xcoract"], "XCORR [kG*m]", multi=True, ymin=0, ymax=13.1)
    page("c4", ["q0act", "q1act", "q2act"], "Quad [kG/m]", ["Quad0", "Quad1", "Quad2"])
    page("c5", ["m12", "m34"], "M_{ij} [m]", ["M12", "M34"])
    toros = ["toro2040", "toro2452", "toro3163", "toro3255"]
    page("c6", toros, "Toroid charge [pC]", [f"Toroid {t[4:]}" for t in toros], cuts=toros)
    pmts = ["pmt3060", "pmt3070", "pmt3179", "pmt3350", "pmt3360"]
    page("c7", pmts, "PMT [counts]", [f"PMT {t[3:]}" for t in pmts], logy=True, cuts=pmts)
    page("c9", ["rad"], "RadMon [mRem/h]", logy=True, cuts=["rad"])
    hist_page("c10", data.histos["h_radmon"])
    page("c11", ["bpm_pb_3156"], "BPM PB [#electrons]", logy=True, cuts=["bpm_pb_3156"])
    bq = ["bpm_q0_3218", "bpm_q1_3265", "bpm_q2_3315"]
    page("c12", bq, "BPM quads [#electrons]", [f"Quad {t[4:]}" for t in bq], logy=True, cuts=bq)
    page("cbeta_xy", ["betax", "betay"], "#beta_{x,y} [cm]", ["#beta(x)", "#beta(y)"])
    page("cdtotr2_xy", ["DTORT2_x", "DTORT2_y"], "DTORT2_{x,y} [mm?]", ["DTORT2(x)", "DTORT2(y)"])
    page("cdtotr2_xyrms", ["DTORT2_xrms", "DTORT2_yrms"], "DTORT2_{RMS(x),RMS(y)} [mm?]",
         ["DTORT2(RMS(x))", "DTORT2(RMS(y))"], logy=True)
    page("DTORT2_cnts", ["DTORT2_cnts"], "DTORT2 counts")
    page("foilm2", ["foilm2"], "Foil x [mm]")
    page("dt", ["dt"], "Processing time [ms]")
    hist_page("time", data.histos["h_time"], opt=")")

    if fill_hits:
        cnv = ROOT.TCanvas("pix_occ_2D_", "", 800, 440 * len(dets))
        cnv.Divide(1, len(dets))
        for i, det in enumerate(dets):
            cnv.cd(i + 1)
            ROOT.gPad.SetTicks(1, 1)
            h = data.histos[f"h_pix_occ_2D_{det}"]
            h.SetTitle(f"{det};x [pixels];y [pixels];Pixels/Trigger")
            h.Scale(1. / len(trg))
            h.Draw("colz")
            ROOT.gPad.RedrawAxis()
        cnv.Update()
        cnv.SaveAs(str(pdf_hits))


def draw_pv_panels(cfg, data: BeamData, run, stem):
    """The PV groups next to the fired pixels of the first chip, one wide page each (matplotlib)."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.backends.backend_pdf import PdfPages
    from matplotlib.ticker import AutoMinorLocator
    det0 = cfg["detectors"][0]
    x = data.trg
    groups = {
        "toroids": ("Toroids", ["toro2040", "toro2452", "toro3163", "toro3255"], "Toroids [pC]", False),
        "pmts": ("PMTs", ["pmt3060", "pmt3070", "pmt3179", "pmt3350", "pmt3360"], "PMTs [counts]", True),
        "bpms": ("BPMs", ["bpm_pb_3156", "bpm_q0_3218", "bpm_q1_3265", "bpm_q2_3315"], "BPMs [#electrons]", True),
        "radmon": ("RadMon", ["rad"], "RadMon [mRem/h]", True),
    }
    for key, (title, names, ytitle, logy) in groups.items():
        with PdfPages(f"{stem}_pvs_vs_hits_{key}.pdf") as pdf:
            fig = plt.figure(figsize=(25, 5), constrained_layout=True)
            ax1 = plt.subplot(111)
            ax2 = ax1.twinx()
            ax1.plot(x, data.hits[det0], linewidth=0.7, color="black", alpha=0.7)
            for i, n in enumerate(names):
                ax2.plot(x, data.pv[n], linewidth=0.7, color="red", alpha=1 - i * 0.15)
            plt.locator_params(axis="x", nbins=10)
            ax1.xaxis.set_minor_locator(AutoMinorLocator(10))
            ax1.yaxis.set_minor_locator(AutoMinorLocator(10))
            ax1.grid(which="major", linestyle="-", linewidth="0.25", color="gray", alpha=0.5)
            ax1.grid(which="minor", linestyle=":", linewidth="0.25", color="gray", alpha=0.3)
            ax1.set_xlim(x[0], x[-1])
            ax1.set_xlabel("EUDAQ BX number", fontsize=18)
            ax1.set_ylabel(f"Fired pixels in {det0}", fontsize=18, color="black")
            ax1.set_yscale("log")
            ax2.set_xlim(x[0], x[-1])
            ax2.set_ylabel(ytitle, fontsize=18, color="red")
            if logy:
                ax2.set_yscale("log")
            ax1.tick_params(axis="both", labelsize=16)
            ax2.tick_params(axis="both", labelsize=16)
            plt.title(f"{title} in Run {run}", fontsize=20, loc="center")
            pdf.savefig(fig)
            plt.close(fig)
