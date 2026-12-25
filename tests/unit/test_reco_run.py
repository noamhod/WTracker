"""The reconstruction driver pieces that the old-vs-new comparison (tests/legacy/test_pipeline_vs_old.py) does not reach:
the entry ranges, the input/output paths, and the event loop on synthetic events (a DAQ error, which no real run in
the comparison has, and a clean event)."""
from types import SimpleNamespace

import pytest

from wtracker.config import load
from wtracker.errors import WTrackerError
from wtracker.io.paths import RunPaths, find_raw_file
from wtracker.reco.run import entry_ranges


def test_entry_ranges_like_the_old_split():
    assert entry_ranges(100, 0, 0, 3) == [list(range(0, 34)), list(range(34, 67)), list(range(67, 100))]
    assert entry_ranges(100, 10, 20, 2) == [list(range(10, 20)), list(range(20, 30))]
    assert entry_ranges(100, 95, 0, 10) == [list(range(95, 100))]  # fewer entries than workers: one range
    assert entry_ranges(100, 0, 500, 1) == [list(range(0, 100))]  # nmax beyond the end: all
    assert entry_ranges(100, 100, 0, 2) == []
    assert all(type(i) is int for r in entry_ranges(10, 0, 0, 3) for i in r)  # numpy ints break TTree::GetEntry


def test_find_raw_file_in_the_old_run_folder(tmp_path):
    d = tmp_path / "data" / "eli_x" / "runs"
    (d / "run_000000053").mkdir(parents=True)
    moved = d / "run_000000053" / "tree_Run53.root"
    moved.write_bytes(b"")
    assert find_raw_file(d / "tree_Run53.root") == moved
    (d / "tree_Run53.root").write_bytes(b"")
    assert find_raw_file(d / "tree_Run53.root") == d / "tree_Run53.root"
    with pytest.raises(WTrackerError, match="not found"):
        find_raw_file(d / "tree_Run54.root")
    with pytest.raises(WTrackerError, match="relative"):
        find_raw_file("data/eli_x/runs/tree_Run99.root")


def test_run_paths(tmp_path):
    raw = tmp_path / "e320_x" / "runs" / "tree_Run943.root"
    p = RunPaths(tmp_path / "out", "myjob", 943, raw, "E320", "_multiprocess_histograms")
    assert p.dir == tmp_path / "out" / "myjob" / "run_0000943"
    assert p.histograms.name == "tree_Run943_multiprocess_histograms.root"
    assert p.events(3).name == "tree_Run943_3.pkl"
    assert p.config_used.parent.name == "config_used" and p.bad_triggers.parent.name == "beam_quality"
    old = raw.parent / "run_0000943" / "beam_quality" / "tree_Run943_BadTriggers.pkl"
    old.parent.mkdir(parents=True)
    old.write_bytes(b"")
    assert p.find_input(p.bad_triggers, "beam_quality/tree_Run943_BadTriggers.pkl") == old  # the old layout
    p.bad_triggers.parent.mkdir(parents=True)
    p.bad_triggers.write_bytes(b"")
    assert p.find_input(p.bad_triggers, "beam_quality/tree_Run943_BadTriggers.pkl") == p.bad_triggers  # own first
    for i in (10, 2, 0):
        p.events(i).write_bytes(b"")
    assert [q.name for q in p.event_files()] == ["tree_Run943_0.pkl", "tree_Run943_2.pkl", "tree_Run943_10.pkl"]


# ------------------------------------------------------------------------------------------------ synthetic events
class Vec(list):
    def size(self):
        return len(self)


class Chip:
    def __init__(self, chip_id, hits, **flags):
        self.chip_id = chip_id
        self.hits = Vec(hits)
        from wtracker.reco.pixels import _DAQ_FLAGS
        for f, _ in _DAQ_FLAGS:
            setattr(self, f, flags.get(f, False))


def raw_event(cfg, hits_of, trg=7, **flags_of):
    """A raw tree entry with the given pixels per detector and DAQ flags {det: {flag: True}}."""
    staves = {}
    for (stv, chp), det in cfg["stvchp2det"].items():
        staves.setdefault(stv, Vec()).append(Chip(chp, hits_of.get(det, []), **flags_of.get(det, {})))
    st = Vec(SimpleNamespace(stave_id=s, ch_ev_buffer=c) for s, c in staves.items())
    return SimpleNamespace(event=SimpleNamespace(trg_n=trg, ts_begin=1., ts_end=2., st_ev_buffer=st))


@pytest.fixture
def rec(cosmics_job):
    from wtracker.io.rootenv import import_root
    try:
        import_root()
    except WTrackerError as e:
        pytest.skip(str(e))
    from wtracker.geometry import Geometry
    from wtracker.reco.pipeline import Reconstruction
    from wtracker.reco.pixels import empty_mask
    cfg = load(cosmics_job, run=53)
    return Reconstruction(cfg, Geometry(cfg), empty_mask(cfg), log=lambda *a, **k: None)


def cutflow(rec):
    h = rec.histos["h_cutflow"]
    return {c: h.GetBinContent(i + 1) for i, c in enumerate(rec.cfg["cuts"]) if h.GetBinContent(i + 1)}


def test_daq_error_event_is_counted_and_stored(rec):
    from wtracker.objects import Meta
    from wtracker.reco.pixels import DAQ_ERRORS
    cfg = rec.cfg
    det = cfg["detectors"][3]
    ev = rec.process(0, raw_event(cfg, {d: [(100, 100)] for d in cfg["detectors"]}, **{det: {"is_busy_violation": True}}),
                     Meta(53, -1, -1, -1))
    assert ev.errors[det] == ["BUSY_VIOLATION"] and all(not e for d, e in ev.errors.items() if d != det)
    b = DAQ_ERRORS.index("BUSY_VIOLATION") + 1
    assert rec.histos["h_errors"].GetBinContent(b) == pytest.approx(1. / len(cfg["detectors"]))
    assert rec.histos["h_errors_" + det].GetBinContent(b) == 1
    assert cutflow(rec) == {"All": 1, "BeamQC": 1}  # stops at the DAQ errors
    assert ev.ntunnels == -1 and ev.npixels == {}  # never got to the pixels


def test_clean_event_goes_through(rec):
    from wtracker.objects import Meta
    cfg = rec.cfg
    ev = rec.process(1, raw_event(cfg, {d: [(500, 250), (501, 250)] for d in cfg["detectors"]}), Meta(53, -1, -1, -1))
    cf = cutflow(rec)
    assert cf["0Err"] == 1 and cf["N_{cls/lyr}>0"] == 1
    assert ev.npixels == {d: 2 for d in cfg["detectors"]} and ev.nclusters == {d: 1 for d in cfg["detectors"]}
    assert rec.histos["h_cls_size_" + cfg["detectors"][0]].GetBinContent(2) == 1  # one cluster of 2 pixels
