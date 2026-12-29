# WTracker - written by Noam Tal Hod (noam.hod@weizmann.ac.il)
"""Reading a raw DAQ file (or a simulated / preprocessed one with the same layout).

The file holds the event tree MyTree (one entry per trigger: staves -> chips -> fired pixels, DAQ error flags,
and for E320 the EPICS beam-line readings) and the run metadata tree MyTreeMeta.

    raw = RawFile(path, cfg)            # loads the right DetectorEvent dictionary
    raw.n_events, raw.meta()            # objects.Meta (run number, start, end, duration)
    for i, evt in raw.entries(0, 99):   # evt is the tree, positioned at entry i
        hdr = event_header(evt, cfg)    # trigger, timestamps, EPICS pulse id/parity, magnets, accelerator data
"""
from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Any

from ..errors import WTrackerError
from ..objects import AcceleratorData, Magnets, Meta, pv_float, pvs_empty
from . import rootenv
from .runs import human_timestamp, run_from_file, run_length, to_ms


def is_preprocessed(inputfile) -> bool:
    return "preprocessed" in str(inputfile)


class RawFile:
    def __init__(self, path, cfg, detector_event_root: Path | None = None):
        self.path = Path(path)
        if not self.path.exists():
            raise WTrackerError(f"raw file not found: {self.path}")
        self.cfg = cfg
        self.preprocessed = is_preprocessed(path)
        # the dictionary is always loaded (the fake-MC files use its classes too); the simulated and preprocessed
        # files also need the plain structs
        ROOT = rootenv.load_detector_event(cfg["detevtlib"], detector_event_root)
        if cfg["isMC"] or self.preprocessed:
            rootenv.declare_flat_event(cfg["isMC"])
        self._ROOT = ROOT
        self.tfile = ROOT.TFile(str(self.path), "READ")
        if not self.tfile or self.tfile.IsZombie():
            raise WTrackerError(f"cannot open {self.path}")
        self.tree = self.tfile.Get("MyTree")
        if not self.tree:
            raise WTrackerError(f"{self.path} has no MyTree")
        self.n_events = int(self.tree.GetEntries())

    def meta(self, log=print) -> Meta:
        """Run number, start, end (local time) and duration in hours, from MyTreeMeta. When it cannot be read (or
        there is none, as in the simulated files), the run number from the file name and -1 for what was not read."""
        tmeta = self.tfile.Get("MyTreeMeta")
        run, start, end, dur = -1, -1, -1, -1
        try:
            if not tmeta:
                raise LookupError("no MyTreeMeta")
            n = tmeta.GetEntries()
            tmeta.GetEntry(0)
            run = tmeta.run_meta_data.run_number
            ts_start = to_ms(tmeta.run_meta_data.run_start)
            start = human_timestamp(ts_start)
            if n > 1:
                tmeta.GetEntry(n - 1)
            ts_end = to_ms(tmeta.run_meta_data.run_end)
            end = human_timestamp(ts_end)
            dur = run_length(ts_start, ts_end)
        except Exception:
            log("Problem with Meta tree.")
            run = run_from_file(str(self.path), self.cfg["is_file_per_shot"])
        return Meta(run, start, end, dur)

    def entry(self, i):
        """The tree positioned at entry i."""
        self.tree.GetEntry(i)
        return self.tree

    def entries(self, first=0, last=None):
        """Yields (i, tree) for entries first..last (inclusive; default: to the end)."""
        last = self.n_events - 1 if last is None else min(last, self.n_events - 1)
        for i in range(first, last + 1):
            self.tree.GetEntry(i)
            yield i, self.tree

    def close(self):
        self.tfile.Close()

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        self.close()


@dataclass
class EventHeader:
    trigger: int
    timestamp_begin: Any
    timestamp_end: Any
    epics_pulseid: int = -1
    epics_realpid: int = -1
    epics_parity: int = -1
    epics_shutter: int = -1
    epics_time_s: float = -1
    epics_time_ns: float = -1
    epics_run_num: int = -1
    magnets: Magnets | None = None
    acceleratordata: AcceleratorData | None = None


def event_header(evt, cfg) -> EventHeader:
    """The per-trigger information other than the pixels. For E320: the magnets (older DetectorEvent versions,
    which have epics_frame) and the EPICS PV map (all but 20250223): accelerator readings, the pulse id, the real
    pulse id = round((pulseid-10)/36), its parity and its position in the 20-pulse shutter cycle."""
    e = evt.event
    h = EventHeader(e.trg_n, e.ts_begin, e.ts_end)
    if not cfg["beam_line"]:   # the EPICS accelerator feed: E320 (was: the path names e320; every job agrees)
        return h
    if hasattr(e, "epics_frame"):
        f = e.epics_frame
        h.magnets = Magnets(f.espec_dipole_bact, f.espec_quad0_bact, f.espec_quad1_bact, f.espec_quad2_bact,
                            f.mcalc_m12, f.mcalc_m34, f.mcalc_z_obj, f.mcalc_z_im, f.espec_xcor_bact, cfg=cfg)
    if cfg["detevtlib"] != "20250223":
        pv = e.ev_epics_frame.pv_map
        if pvs_empty(pv):   # no readings (cosmics, no beam): as without the EPICS feed (no accelerator data, -1)
            return h
        h.acceleratordata = AcceleratorData(pv)
        pid = pv_float(pv, 'PATT:SYS1:1:PULSEID')
        if pid == pid:   # a reading (an empty one: the pulse-id fields stay -1)
            h.epics_pulseid = int(pid)
            h.epics_realpid = round((h.epics_pulseid - 10) / 36)
            h.epics_parity = h.epics_realpid % 2
            h.epics_shutter = h.epics_realpid % 20
        ts, tns = pv_float(pv, 'PATT:SYS1:1:SEC'), pv_float(pv, 'PATT:SYS1:1:NSEC')
        h.epics_time_s = ts if ts == ts else -1
        h.epics_time_ns = tns if tns == tns else -1
        rn = pv_float(pv, 'SIOC:SYS1:ML02:AO400')
        h.epics_run_num = int(rn) if rn == rn else -1
    return h
