# WTracker - written by Noam Tal Hod (noam.hod@weizmann.ac.il)
"""E320 beam position at the three spectrometer-quadrupole BPMs, `wtracker e320 bpms` (was scripts/bpms_analyzer.py).

For each BPM (3218, 3265, 3315: before quads 0, 1, 2) a 2D histogram of the beam position (x, y) [mm] weighted by
the charge (TMIT, in electrons), divided by the number of triggers and by 6.2415e6 electrons per pC: the charge per
trigger [pC] at each position. The bad triggers of the beam-quality step are skipped (RUN.checkbadtriggers).

The BPM values come from the fixed EPICS fields of the 2025 files (DetectorEvent 20250223, 20250517:
``event.epics_frame.bpm_quad0_3218_x`` ...) or, new, from the PV map of the 2026 files (``BPMS:LI20:3218:X`` ...);
in those, triggers without PVs are not counted.

Outputs, in <run folder>/beam_quality/: <stem>_bpms_analysis.root and .pdf.
"""
from __future__ import annotations

import time
from dataclasses import dataclass
from pathlib import Path

from ...errors import WTrackerError
from ...io import eventstore
from ...io.paths import RunPaths, find_raw_file
from ...io.raw import RawFile
from ...io.runs import facility_of

ELECTRONS_PER_PC = 6.2415e6
BPMS = {"quad0_3218": (0, "3218"), "quad1_3265": (1, "3265"), "quad2_3315": (2, "3315")}


@dataclass
class BpmResult:
    path: Path
    n_triggers: int
    n_skipped: int
    stats: dict                 # bpm -> (mean x, std x, mean y, std y, charge [pC])
    seconds: float


def _values_2025(evt, bpm):
    f = evt.epics_frame
    return (getattr(f, f"bpm_{bpm}_x"), getattr(f, f"bpm_{bpm}_y"), getattr(f, f"bpm_{bpm}_tmit"))


def _values_pvmap(m, num):
    return tuple(float(str(m[f"BPMS:LI20:{num}:{k}"].value)) for k in ("X", "Y", "TMIT"))


def bpms(cfg, output_root, first=0, last=None, log=print) -> BpmResult:
    t0 = time.time()
    from ...io.rootenv import import_root
    from ...plotting import set_style
    ROOT = import_root()
    set_style()
    ROOT.gStyle.SetPadBottomMargin(0.17)
    if cfg.job is None or cfg.run is None:
        raise WTrackerError("bpms needs a job and a run")
    if not cfg["isE320"]:
        raise WTrackerError("bpms is an E320 tool")
    raw = find_raw_file(cfg["inputfile"], cfg["is_file_per_shot"])
    paths = RunPaths(output_root, cfg.job.name, cfg.run, raw, facility_of(cfg["inputfile"]), cfg["hfilesufx"],
                     cfg.job.inputs_from)
    bad = set()
    if cfg["runtype"] == "beam" and cfg["checkbadtriggers"] and not cfg["isMC"]:
        f = paths.find_input(paths.bad_triggers, f"beam_quality/{paths.stem}_BadTriggers.pkl")
        if f is None:
            raise WTrackerError(f"checkbadtriggers is on but there is no bad-trigger list ({paths.bad_triggers}): "
                                "run `wtracker e320 beam-quality` first, or set RUN.checkbadtriggers=false")
        bad = {int(t) for t in eventstore.load(f)}
        log(f"Found {len(bad)} bad triggers in {f}")
    else:
        log("Not removing any triggers")
    histos = {}
    for bpm, (q, num) in BPMS.items():
        histos[bpm] = ROOT.TH2D(f"h_xy_{bpm}", f"Quad_{{{q}}} BPM {num};x [mm];y [mm];Charge per trigger [pC]",
                                100, -1, +1, 100, -1, +1)
    ntrg = nskip = 0
    with RawFile(raw, cfg) as rf:
        last = rf.n_events if last is None else min(last, rf.n_events)
        log(f"input: {raw}, entries {first} to {last} of {rf.n_events}")
        for i, entry in rf.entries(first, last - 1):
            evt = entry.event
            if bad and int(evt.trg_n) in bad:
                nskip += 1
                continue
            if hasattr(evt, "ev_epics_frame"):
                m = evt.ev_epics_frame.pv_map
                if len(m) == 0:
                    continue
                vals = {bpm: _values_pvmap(m, num) for bpm, (_, num) in BPMS.items()}
            else:
                vals = {bpm: _values_2025(evt, bpm) for bpm in BPMS}
            ntrg += 1
            for bpm, (x, y, tmit) in vals.items():
                histos[bpm].Fill(x, y, tmit)
    if ntrg == 0:
        raise WTrackerError("no trigger with BPM values")
    for h in histos.values():
        h.Scale(1. / float(ntrg))
        h.Scale(1. / ELECTRONS_PER_PC)
    out = paths.bad_triggers.parent / f"{paths.stem}_bpms_analysis.pdf"
    out.parent.mkdir(parents=True, exist_ok=True)
    tfo = ROOT.TFile(str(out.with_suffix(".root")), "RECREATE")
    for h in histos.values():
        h.Write()
    tfo.Write()
    tfo.Close()

    cnv = ROOT.TCanvas("c1", "", 1800, 500)
    cnv.Divide(3, 1)
    keep = []
    stats = {}
    for i, (bpm, h) in enumerate(histos.items()):
        cnv.cd(i + 1)
        ROOT.gPad.SetTicks(1, 1)
        h.Draw("colz")
        st = (h.GetMean(1), h.GetStdDev(1), h.GetMean(2), h.GetStdDev(2), h.Integral())
        stats[bpm] = st
        for font, lines in ((22, [(0.88, f"Run {cfg.run}")]),
                            (132, [(0.83, f"#mu_{{x}}={st[0]:.3f} mm, #sigma_{{x}}={st[1]:.3f} mm"),
                                   (0.78, f"#mu_{{y}}={st[2]:.3f} mm, #sigma_{{y}}={st[3]:.3f} mm"),
                                   (0.73, f"Q={st[4]:.1f} pC")])):
            t = ROOT.TLatex()
            t.SetNDC(1)
            t.SetTextAlign(13)
            t.SetTextColor(ROOT.kBlack)
            t.SetTextFont(font)
            t.SetTextSize(0.045)
            for y, txt in lines:
                t.DrawLatex(0.17, y, txt)
            keep.append(t)
        ROOT.gPad.RedrawAxis()
    cnv.Update()
    cnv.SaveAs(str(out))
    for bpm, st in stats.items():
        log(f"{bpm}: mux={st[0]:.3f} mm, sigx={st[1]:.3f} mm, muy={st[2]:.3f} mm, sigy={st[3]:.3f} mm, Q={st[4]:.1f} pC")
    return BpmResult(out, ntrg, nskip, stats, time.time() - t0)
