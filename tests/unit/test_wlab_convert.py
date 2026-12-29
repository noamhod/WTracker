# WTracker - written by Noam Tal Hod (noam.hod@weizmann.ac.il)
"""`wtracker wlab convert`: the lab DAQ files (telescope_event) -> DetectorEvent (one stave, no EPICS, no meta)."""
import json
import subprocess
import sys

import numpy as np
import pytest

from wtracker.errors import WTrackerError
from wtracker.facilities.wlab.convert import check, convert_file

# a lab-format file: 3 events; event i has planes 3, 2, ... (4 - i of them), plane record p has p + 1 hits
# (row 500 - h - i, column 1000 - 7p - h); flags: flushed on event 1's first plane, busy transition on all of event 2
MAKE_LAB = r'''
import sys
from wtracker.io.rootenv import import_root
ROOT = import_root()
ROOT.gInterpreter.Declare(r"""
#include <vector>
#include <tuple>
#include "TFile.h"
#include "TTree.h"
class chip_event { public: std::vector<std::tuple<int,int>> hits; bool is_flushed_incomplete; bool is_strobe_extended;
                   bool is_busy_transition; unsigned int plane_id; };
class telescope_event { public: std::vector<chip_event> ch_ev_buffer; unsigned int trg_n; unsigned int event_begin;
                        unsigned int event_end; };
void make_lab(const char* fn) {
    TFile f(fn, "RECREATE");
    TTree t("MyTree", "MyTree");
    telescope_event* e = new telescope_event();
    t.Branch("event", &e);
    for (int i = 0; i < 3; ++i) {
        e->ch_ev_buffer.clear(); e->trg_n = 10 + 2 * i; e->event_begin = 100 * i; e->event_end = 100 * i + 5;
        for (int p = 0; p < 4 - i; ++p) {
            chip_event c; c.plane_id = 3 - p; c.is_flushed_incomplete = (i == 1 && p == 0);
            c.is_strobe_extended = false; c.is_busy_transition = (i == 2);
            for (int h = 0; h <= p; ++h) c.hits.emplace_back(500 - h - i, 1000 - 7 * p - h);
            e->ch_ev_buffer.push_back(c);
        }
        t.Fill();
    }
    t.Write(); f.Close();
}
""")
ROOT.make_lab(sys.argv[1])
'''

READ_OUT = r'''
import json, sys
from wtracker.io.rootenv import load_detector_event
ROOT = load_detector_event("20251209")
f = ROOT.TFile.Open(sys.argv[1])
t = f.Get("MyTree")
out = {"keys": sorted(k.GetName() for k in f.GetListOfKeys()), "class": t.GetBranch("event").GetClassName(), "events": []}
for i in range(t.GetEntries()):
    t.GetEntry(i)
    e = t.event
    out["events"].append({"trg_n": e.trg_n, "ts": [e.ts_begin, e.ts_end], "run": e.run_number, "staves": [
        {"id": s.stave_id, "trg_n": s.trg_n, "ts": [s.ts_begin, s.ts_end], "chips": [
            {"id": c.chip_id, "hits": [[h.first, h.second] for h in c.hits],
             "flags": [c.is_flushed_incomplete, c.is_strobe_extended, c.is_busy_transition, c.is_busy_violation,
                       c.end_of_run, c.overflow, c.timeout, c.header_error, c.decoder_10b8b_error,
                       c.event_oversize_error]} for c in s.ch_ev_buffer]} for s in e.st_ev_buffer]})
print(json.dumps(out))
'''


def _python(code, *args):
    r = subprocess.run([sys.executable, "-B", "-c", code, *map(str, args)], capture_output=True, text=True)
    assert r.returncode == 0, r.stderr[-2000:]
    return r.stdout


@pytest.fixture
def lab_file(tmp_path):
    from wtracker.io.rootenv import detector_event_dir, import_root
    try:
        import_root()
        if not any((detector_event_dir("20251209") / n).exists() for n in ("libtrk_event_dict.dylib", "libtrk_event_dict.so")):
            pytest.skip("DetectorEvent 20251209 is not built")
    except WTrackerError as e:
        pytest.skip(str(e))
    p = tmp_path / "lab" / "tree_Run2588.root"
    p.parent.mkdir()
    _python(MAKE_LAB, p)
    return p


def test_events_planes_hits_and_flags_are_carried_over(lab_file, tmp_path):
    out = convert_file(lab_file, tmp_path / "out", log=lambda *a: None)
    assert out == tmp_path / "out" / "tree_Run2588.root"
    got = json.loads(_python(READ_OUT, out).strip().splitlines()[-1])
    assert got["keys"] == ["MyTree"]                         # no MyTreeMeta
    assert got["class"] == "detector_event"
    assert [e["trg_n"] for e in got["events"]] == [10, 12, 14]
    for i, e in enumerate(got["events"]):
        assert e["ts"] == [100 * i, 100 * i + 5] and e["run"] == 2588
        [st] = e["staves"]                                   # one stave, stave 0, with the event's trigger and times
        assert st["id"] == 0 and st["trg_n"] == e["trg_n"] and st["ts"] == e["ts"]
        assert [c["id"] for c in st["chips"]] == [3 - p for p in range(4 - i)]    # chip_id = plane_id, input order
        for p, c in enumerate(st["chips"]):
            # (row, column) -> (column, row)
            assert c["hits"] == [[1000 - 7 * p - h, 500 - h - i] for h in range(p + 1)]
            assert c["flags"][:3] == [i == 1 and p == 0, False, i == 2]
            assert not any(c["flags"][3:])                   # the flags the lab DAQ does not have


def test_the_run_number_can_be_given(lab_file, tmp_path):
    out = convert_file(lab_file, tmp_path / "out", run=77, log=lambda *a: None)
    assert {e["run"] for e in json.loads(_python(READ_OUT, out).strip().splitlines()[-1])["events"]} == {77}


def test_refuses_the_input_folder_an_existing_output_and_a_name_without_a_run(tmp_path):
    f = tmp_path / "tree_Run5.root"
    f.write_bytes(b"")
    with pytest.raises(WTrackerError, match="must not be the input folder"):
        convert_file(f, tmp_path)
    (tmp_path / "out").mkdir()
    (tmp_path / "out" / "tree_Run5.root").write_bytes(b"")
    with pytest.raises(WTrackerError, match="exists"):
        convert_file(f, tmp_path / "out")
    g = tmp_path / "labdata.root"
    g.write_bytes(b"")
    with pytest.raises(WTrackerError, match="give --run"):
        convert_file(g, tmp_path / "out")


def _flat(rows, cols, nch=(1,), plane=(0,)):
    hits = np.ravel(np.column_stack([rows, cols])).astype(np.int32)
    return {"trg": np.array([1], np.uint32), "tbeg": np.zeros(1, np.uint32), "tend": np.zeros(1, np.uint32),
            "nch": np.array(nch, np.int32), "plane": np.array(plane, np.int32), "flags": np.zeros(len(plane), np.int32),
            "nhit": np.array([len(rows)], np.int32), "hits": hits}


def test_check_wants_row_column_hits_and_consistent_counts():
    check(_flat([0, 511], [0, 1023]), "f")
    with pytest.raises(WTrackerError, match="not \\(row"):
        check(_flat([1023], [5]), "f")                       # (column, row) already: not a lab file
    with pytest.raises(WTrackerError, match="inconsistent"):
        check(_flat([1], [1], nch=(2,)), "f")
