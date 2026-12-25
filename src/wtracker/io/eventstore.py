# WTracker - written by Noam Tal Hod (noam.hod@weizmann.ac.il)
"""The event store: reconstructed events are pickled one at a time into a stream file (several streams per run,
one per worker). Reading supports both that and the older single-list pickles, and loads the pickles written by
the old code: their classes (tracker_lib.objects.*) are mapped to wtracker.objects, which keeps the
same class and attribute names."""
from __future__ import annotations

import os
import pickle
from pathlib import Path

from .. import objects

_OLD_MODULES = ("tracker_lib.objects", "objects")


class _Unpickler(pickle.Unpickler):
    def find_class(self, module, name):
        if module in _OLD_MODULES and hasattr(objects, name):
            return getattr(objects, name)
        return super().find_class(module, name)


def read_stream(handle):
    """Yields the entries of an open pickle stream until the end of the file."""
    while True:
        try:
            # a new unpickler per entry: each entry was pickled with a fresh memo
            obj = _Unpickler(handle).load()
        except EOFError:
            return
        if isinstance(obj, list):
            yield from obj
        else:
            yield obj


def read_file(path):
    with open(path, "rb") as f:
        yield from read_stream(f)


def load(path):
    """One pickled object (e.g. a saved configuration or a bad-trigger list), with the old classes mapped."""
    with open(path, "rb") as f:
        return _Unpickler(f).load()


class StreamWriter:
    """Appends events to a pickle stream, one at a time (a worker never holds more than one event)."""

    def __init__(self, path):
        self.path = Path(path)
        self.path.parent.mkdir(parents=True, exist_ok=True)
        self._f = open(self.path, "wb")

    def write(self, obj):
        pickle.dump(obj, self._f, protocol=pickle.HIGHEST_PROTOCOL)

    def close(self):
        self._f.close()

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        self.close()


def is_event_stream(path) -> bool:
    """True for an event stream file (not the all-tracks, bad-trigger or config pickles; not empty)."""
    s = str(path)
    if "_alltrks" in s or "_BadTriggers" in s or "_config" in s:
        return False
    return os.path.getsize(s) > 0
