"""The facility tools' logic on made-up numbers (no raw files)."""
import numpy as np
import pytest

from wtracker.errors import WTrackerError
from wtracker.facilities.e320.beam_quality import CHECKS, CUTS, PVS, BeamData, select, threshold, trim
from wtracker.facilities.eli.stave_sync import apply_steps, measure_offsets, step_function


def quiet(*a, **k):
    pass


def test_trim_and_threshold():
    a = np.array([1., 2., 3., 4., 100.])
    assert list(trim(a, "up", 0.2)) == [1., 2., 3., 4.]
    assert list(trim(a, "down", 0.2)) == [2., 3., 4., 100.]
    assert threshold("x", a, "up", apply=0, log=quiet) == (-1e20, 1e20)
    dn, up = threshold("x", a, "up", nsigma=2, frac=0.2, log=quiet)
    assert dn == 0 and up == pytest.approx(2.5 + 2 * np.std([1, 2, 3, 4]))
    dn, up = threshold("x", a, "both", nsigma=1, log=quiet)
    assert dn == pytest.approx(a.mean() - a.std()) and up == pytest.approx(a.mean() + a.std())
    with pytest.raises(WTrackerError):
        threshold("x", a, "sideways", log=quiet)


def _data(n, dets=("ALPIDE_0",)):
    rng = np.random.default_rng(1)
    pv = {k: 100 + rng.normal(0, 1, n) for k in ["dt"] + list(PVS)}
    return BeamData(np.arange(n, dtype=float), {d: np.full(n, 5.) for d in dets}, pv, [""] * n, {})


def test_select_cuts_and_neighbours():
    n = 200
    d = _data(n)
    d.pv["toro2040"][50] = 50.       # a low toroid charge
    d.pv["pmt3060"][120] = 1000.     # a PMT spike
    d.hits["ALPIDE_0"][180] = 9999.  # a hot trigger
    cfg = {"detectors": ["ALPIDE_0"], "toro_direction": "both", "pmt_direction": "up", "radmon_direction": "up",
           "bpm_direction": "down"}
    for _, key, _ in CUTS:
        cfg[key] = [0, 3, 0.]
    cfg["toro2040"] = [1, 5, 0.05]
    cfg["pmt3060"] = [1, 5, 0.05]
    thr, failed_idx, failed, failed_by, final = select(cfg, d, maxocc=1000, log=quiet)
    assert failed_idx == [50, 120, 180]
    assert failed_by == {"toro2040 down": 1, "pmt3060": 1, "maxocc": 1}
    assert final == [50, 120, 180, 49, 119, 179]          # the failed ones, then the triggers before them
    assert thr["toro3163"] == (-1e20, 1e20)
    assert [c[0] for c in CHECKS[:8]] == [f"toro{t} {s}" for s in ("down", "up") for t in ("2040", "2452", "3163", "3255")]


def test_slip_step_function():
    # one stave counts one trigger less from t=500 on: the offset steps from 0 to -1
    t = np.arange(1000, dtype=float)
    m = np.where(t < 500, 0., -1.)
    m[100] = 3.                       # an isolated outlier is ignored
    steps = step_function(t, m, minrun=5)
    assert [s[1] for s in steps] == [0., -1.]
    assert steps[1][0] == pytest.approx(499.5)
    off = apply_steps(np.array([0., 499., 500., 999.]), steps)
    assert list(off) == [0, 0, -1, -1]


def test_measure_offsets():
    P = 1e6                           # 1 ms per trigger [ns]
    R = np.array([[0, 0, 0, 10, 10 * P, 0, 1], [1, 0, 0, 20, 20 * P, 0, 1]], dtype=np.int64)
    S = np.array([[0, 1, 1, 12, int(10 * P + 1000), 0, 1], [1, 1, 1, 21, int(30 * P), 0, 1]], dtype=np.int64)
    m = measure_offsets(R, S, P, window_ns=5 * P)
    assert m[0] == 2 and np.isnan(m[1])   # the second frame is 10 ms from the nearest reference frame
