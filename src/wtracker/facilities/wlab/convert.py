# WTracker - written by Noam Tal Hod (noam.hod@weizmann.ac.il)
"""The Weizmann-lab telescope files -> the DetectorEvent format WTracker reads: `wtracker wlab convert`.

The input (the lab DAQ): the tree MyTree, branch "event" of class telescope_event
    telescope_event { vector<chip_event> ch_ev_buffer; unsigned trg_n, event_begin, event_end; }
    chip_event      { vector<tuple<int,int>> hits;  // (row 0-511, column 0-1023)
                      bool is_flushed_incomplete, is_strobe_extended, is_busy_transition; unsigned plane_id; }
one record per plane with hits (zero suppressed), no stave, no EPICS frame and no run-metadata tree.

The output: the E320 files of June 2026 (DetectorEvent 20260318) without the EPICS frame and without the
run-metadata tree MyTreeMeta. By default it is written with the DetectorEvent/20251209 classes (the ELI-NP files),
which are those of 20260318 without the EPICS frame, plus two chip temperatures (written as 0); the jobs then read it
with RUN.detevtlib = "20251209", and plain ROOT with that folder on LD_LIBRARY_PATH. --detevtlib 20260318 writes the
20260318 classes themselves, with an empty EPICS frame.
    MyTree, branch "event" (unsplit, as the ELI-NP files) of class detector_event:
      trg_n, ts_begin, ts_end    the event's trg_n, event_begin, event_end (0 when the DAQ wrote 0)
      run_number                 from the file name (..._Run<N>.root), or --run
      st_ev_buffer               one stave_event: stave_id 0, the same trg_n and timestamps, and in ch_ev_buffer one
                                 chip_event per plane record, in the input's order:
        chip_id                  plane_id
        hits                     (column, row) pairs, as in the E320 and ELI-NP files (the input has (row, column))
        is_flushed_incomplete, is_strobe_extended, is_busy_transition   copied; every other flag false, channel 0
The input is only read. One process cannot hold both chip_event classes (the lab's and DetectorEvent's), nor two
DetectorEvent versions, so the input is read in one child process, handed over as flat arrays, and written in another.
"""
from __future__ import annotations

import multiprocessing
from pathlib import Path

import numpy as np

from ...errors import WTrackerError
from ...io.rootenv import detector_event_dir, import_root, load_detector_event
from ...io.runs import run_from_file

NROWS, NCOLS = 512, 1024          # the ALPIDE: rows (the input's first number), columns (its second)

_READER = r"""
#include <vector>
#include <tuple>
#include "TTree.h"
class chip_event { public:
    std::vector<std::tuple<int,int>> hits;
    bool is_flushed_incomplete; bool is_strobe_extended; bool is_busy_transition;
    unsigned int plane_id; };
class telescope_event { public:
    std::vector<chip_event> ch_ev_buffer;
    unsigned int trg_n; unsigned int event_begin; unsigned int event_end; };
struct wlab_flat { std::vector<unsigned int> trg, tbeg, tend; std::vector<int> nch, plane, flags, nhit, hits; };
wlab_flat wlab_read(TTree* t) {
    wlab_flat o;
    telescope_event* e = nullptr;
    t->SetBranchAddress("event", &e);
    for (Long64_t i = 0; i < t->GetEntries(); ++i) {
        t->GetEntry(i);
        o.trg.push_back(e->trg_n); o.tbeg.push_back(e->event_begin); o.tend.push_back(e->event_end);
        o.nch.push_back(e->ch_ev_buffer.size());
        for (const auto& c : e->ch_ev_buffer) {
            o.plane.push_back(c.plane_id);
            o.flags.push_back(int(c.is_flushed_incomplete) | int(c.is_strobe_extended) << 1 | int(c.is_busy_transition) << 2);
            o.nhit.push_back(c.hits.size());
            for (const auto& h : c.hits) { o.hits.push_back(std::get<0>(h)); o.hits.push_back(std::get<1>(h)); }
        }
    }
    t->ResetBranchAddresses();
    return o;
}
"""

_WRITER = r"""
#include "DetectorEvent.h"   // of the loaded version (load_detector_event puts its folder on the include path)
#include "TFile.h"
#include "TTree.h"
Long64_t wlab_write(const char* fname, unsigned int run, long nev, const unsigned int* trg, const unsigned int* tbeg,
                    const unsigned int* tend, const int* nch, const int* chipid, const int* flags, const int* nhit,
                    const int* hits) {
    TFile f(fname, "RECREATE", "", 101);
    TTree t("MyTree", "MyTree");
    detector_event* ev = new detector_event();
    t.Branch("event", &ev, 32000, 0);
    long ic = 0, ih = 0;
    for (long i = 0; i < nev; ++i) {
        ev->st_ev_buffer.clear();
        stave_event st;
        st.trg_n = trg[i]; st.stave_id = 0; st.ts_begin = tbeg[i]; st.ts_end = tend[i];
        for (int k = 0; k < nch[i]; ++k, ++ic) {
            chip_event c{};
            c.chip_id = chipid[ic]; c.channel = 0;
            c.is_flushed_incomplete = flags[ic] & 1; c.is_strobe_extended = flags[ic] & 2; c.is_busy_transition = flags[ic] & 4;
            for (int j = 0; j < nhit[ic]; ++j, ++ih)   // (row, column) -> (column, row)
                c.hits.emplace_back(std::uint16_t(hits[2 * ih + 1]), std::uint16_t(hits[2 * ih]));
            st.ch_ev_buffer.push_back(c);
        }
        ev->st_ev_buffer.push_back(st);
        ev->trg_n = trg[i]; ev->ts_begin = tbeg[i]; ev->ts_end = tend[i]; ev->run_number = run;
        t.Fill();
    }
    t.Write();
    Long64_t n = t.GetEntries();
    f.Close();
    delete ev;
    return n;
}
"""


def _flat(vec, dtype) -> np.ndarray:
    return np.array(list(vec), dtype=dtype) if vec.size() < 1000 else np.frombuffer(vec.data(), dtype=dtype, count=vec.size()).copy()


def read_input(path: str) -> dict:
    """The input file as flat arrays (run in a child process: it declares the lab's chip_event)."""
    ROOT = import_root()
    ROOT.gErrorIgnoreLevel = ROOT.kError     # "no dictionary for telescope_event": the declaration below is the one used
    ROOT.gInterpreter.Declare(_READER)
    f = ROOT.TFile.Open(path)
    if not f or f.IsZombie():
        raise WTrackerError(f"cannot open {path}")
    t = f.Get("MyTree")
    if not t or not t.GetBranch("event") or t.GetBranch("event").GetClassName() != "telescope_event":
        raise WTrackerError(f"{path}: no MyTree with an 'event' branch of class telescope_event (the lab DAQ format)")
    o = ROOT.wlab_read(t)
    out = {k: _flat(getattr(o, k), np.uint32 if k in ("trg", "tbeg", "tend") else np.int32)
           for k in ("trg", "tbeg", "tend", "nch", "plane", "flags", "nhit", "hits")}
    f.Close()
    return out


def check(d: dict, path) -> None:
    """The arrays are consistent and the hits are (row, column) of an ALPIDE."""
    if d["nch"].sum() != len(d["plane"]) or d["nhit"].sum() * 2 != len(d["hits"]):
        raise WTrackerError(f"{path}: inconsistent event/plane/hit counts")
    rows, cols = d["hits"][0::2], d["hits"][1::2]
    if len(rows) and (rows.min() < 0 or rows.max() >= NROWS or cols.min() < 0 or cols.max() >= NCOLS):
        raise WTrackerError(f"{path}: the hits are not (row 0-{NROWS - 1}, column 0-{NCOLS - 1}): rows "
                            f"{rows.min()}-{rows.max()}, columns {cols.min()}-{cols.max()}")
    if len(d["plane"]) and (d["plane"].min() < 0 or d["plane"].max() > 255):
        raise WTrackerError(f"{path}: plane_id out of the chip_id range 0-255")


def _has_epics(detevtlib: str) -> bool:
    """Whether detector_event of this DetectorEvent version has the EPICS frame (then written empty)."""
    h = detector_event_dir(detevtlib) / "DetectorEvent.h"
    return h.exists() and "ev_epics_frame" in h.read_text()


def write_output(out: str, run: int, d: dict, detevtlib: str) -> int:
    """Write the DetectorEvent file (run in a child process: it loads DetectorEvent `detevtlib`). Returns the entries."""
    ROOT = load_detector_event(detevtlib)
    ROOT.gInterpreter.Declare(_WRITER)
    return int(ROOT.wlab_write(out, int(run), len(d["trg"]), d["trg"], d["tbeg"], d["tend"], d["nch"], d["plane"],
                               d["flags"], d["nhit"], d["hits"]))


def convert_file(fin, outdir, run: int | None = None, detevtlib: str = "20251209", force: bool = False,
                 log=print) -> Path:
    """Convert one lab file into outdir/<same name>. Returns the output path."""
    fin, outdir = Path(fin).expanduser().resolve(), Path(outdir).expanduser().resolve()
    if not fin.is_file():
        raise WTrackerError(f"no file {fin}")
    if outdir == fin.parent:
        raise WTrackerError("the output folder must not be the input folder (the input keeps its name)")
    out = outdir / fin.name
    if out.exists() and not force:
        raise WTrackerError(f"{out} exists (--force to overwrite)")
    if run is None:
        try:
            run = run_from_file(fin.name)
        except ValueError:
            raise WTrackerError(f"no run number in {fin.name} (..._Run<N>.root): give --run") from None
    ctx = multiprocessing.get_context("spawn")
    with ctx.Pool(1) as pool:
        d = pool.apply(read_input, (str(fin),))
    check(d, fin)
    outdir.mkdir(parents=True, exist_ok=True)
    with ctx.Pool(1) as pool:
        n = pool.apply(write_output, (str(out), int(run), d, detevtlib))
    if n != len(d["trg"]):
        raise WTrackerError(f"{out}: wrote {n} events of {len(d['trg'])}")
    planes, counts = np.unique(d["plane"], return_counts=True)
    hits = {int(p): int(d["nhit"][d["plane"] == p].sum()) for p in planes}
    log(f"{fin.name}: {n} events, triggers {d['trg'].min() if n else '-'}-{d['trg'].max() if n else '-'}, run {run}; "
        f"chip_id (= plane_id): records {dict(zip(planes.tolist(), counts.tolist()))}, hits {hits}"
        + ("; the timestamps are all 0" if n and not d["tbeg"].any() and not d["tend"].any() else ""))
    log(f"  -> {out} (DetectorEvent {detevtlib}: stave 0, hits as (column, row), "
        f"{'an empty' if _has_epics(detevtlib) else 'no'} EPICS frame, no MyTreeMeta)")
    return out
