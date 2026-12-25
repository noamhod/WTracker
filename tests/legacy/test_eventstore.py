"""The old event pickles load into wtracker.objects with every attribute intact."""
import itertools
import math
import pickle

import numpy as np
import pytest

from wtracker.io import eventstore

from .oldcode import LEGACY, have_legacy, old

pytestmark = [pytest.mark.legacy, pytest.mark.root,
              pytest.mark.skipif(not have_legacy(), reason="the old code not found (legacy_root in local.toml)")]

D = LEGACY / "data"
STREAMS = [D / "e320_prototype_beam_Jun102026_alignment/runs/run_0000943/tree_Run943_0.pkl",
           D / "e320_mc_misaligned_wbkg/runs/run_0000001/tree_Run1_0.pkl",
           D / "eli_cosmics_Dec2025_synced_wmatmap_2200MeV/runs/run_000000053/tree_Run53_0.pkl"]


def same(a, b, path="event"):
    if hasattr(type(a), "__slots__") and not isinstance(a, (np.ndarray,)):
        assert type(a).__name__ == type(b).__name__, path
        assert type(b).__module__.startswith("wtracker"), f"{path}: {type(b).__module__}"
        for s in type(a).__slots__:
            assert hasattr(a, s) == hasattr(b, s), f"{path}.{s}"
            if hasattr(a, s):
                same(getattr(a, s), getattr(b, s), f"{path}.{s}")
    elif isinstance(a, dict):
        assert a.keys() == b.keys(), path
        for k in a:
            same(a[k], b[k], f"{path}[{k!r}]")
    elif isinstance(a, (list, tuple)):
        assert len(a) == len(b), path
        for k, (x, y) in enumerate(zip(a, b)):
            same(x, y, f"{path}[{k}]")
    elif isinstance(a, np.ndarray):
        assert np.array_equal(a, b, equal_nan=True), path
    elif isinstance(a, float) and math.isnan(a):
        assert math.isnan(b), path
    elif hasattr(a, "__dict__"):
        assert type(a).__name__ == type(b).__name__, path
        same(vars(a), vars(b), path)
    else:
        assert a == b, path


@pytest.mark.parametrize("path", STREAMS, ids=[p.parent.name for p in STREAMS])
def test_old_pickles_load(path):
    if not path.exists():
        pytest.skip(f"{path} not found")
    old("objects")  # the old classes, for the reference reading
    n = 0
    with open(path, "rb") as f1, open(path, "rb") as f2:
        def old_stream(h):
            while True:
                try:
                    obj = pickle.load(h)
                except EOFError:
                    return
                yield from (obj if isinstance(obj, list) else [obj])
        for a, b in itertools.islice(zip(old_stream(f1), eventstore.read_stream(f2)), 200):
            same(a, b)
            n += 1
    assert n > 0
