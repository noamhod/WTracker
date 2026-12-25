"""E320 cosmics runs carry the EPICS PV map with every value empty (no beam): such an event is read as one without the
EPICS feed (no accelerator data, the pulse-id fields -1) instead of failing on float('') (the user's reco of run 1304,
23 Dec 2026); a single empty reading is NaN."""
import math
from types import SimpleNamespace as NS

from wtracker.io.raw import event_header
from wtracker.objects import ACCELERATOR_PVS, AcceleratorData, pv_float, pvs_empty

NAMES = list(ACCELERATOR_PVS.values()) + ["PATT:SYS1:1:PULSEID", "PATT:SYS1:1:SEC", "PATT:SYS1:1:NSEC", "SIOC:SYS1:ML02:AO400"]
CFG = {"inputfile": "data/e320_x/tree_Run1304.root", "detevtlib": "20260318"}


def _evt(values):
    pv = {n: NS(value=values.get(n, "")) for n in NAMES}
    return NS(event=NS(trg_n=7, ts_begin=1, ts_end=2, ev_epics_frame=NS(pv_map=pv)))


def test_all_empty_is_no_epics(monkeypatch):
    monkeypatch.setattr("wtracker.io.raw.facility_of", lambda f: "E320")
    h = event_header(_evt({}), CFG)
    assert h.acceleratordata is None and h.epics_shutter == -1 and h.epics_pulseid == -1 and h.epics_time_s == -1


def test_readings_as_before_and_one_empty_is_nan(monkeypatch):
    monkeypatch.setattr("wtracker.io.raw.facility_of", lambda f: "E320")
    vals = {n: "1.5" for n in NAMES}
    vals.update({"PATT:SYS1:1:PULSEID": "766", "SIOC:SYS1:ML02:AO400": "943", "BPMS:LI20:3156:X": ""})
    h = event_header(_evt(vals), CFG)
    assert h.epics_pulseid == 766 and h.epics_realpid == 21 and h.epics_parity == 1 and h.epics_shutter == 1
    assert h.epics_run_num == 943 and h.epics_time_s == 1.5 and h.acceleratordata.toro2040 == 1.5
    assert math.isnan(h.acceleratordata.bpm_pb_3156_x)
    pv = _evt(vals).event.ev_epics_frame.pv_map
    assert not pvs_empty(pv) and pv_float(pv, "PATT:SYS1:1:PULSEID") == 766.0 and isinstance(AcceleratorData(pv).rad, float)


def test_meta_end_in_ns_is_read_as_ms():
    from wtracker.io.runs import run_length, to_ms
    start, end_ns = 1797712721214, 1797763137445430145   # run 1304: run_start in ms, run_end in ns
    assert to_ms(start) == start and abs(to_ms(end_ns) - 1797763137445.43) < 1e-3
    assert run_length(to_ms(start), to_ms(end_ns)) == 14
