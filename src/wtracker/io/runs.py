# WTracker - written by Noam Tal Hod (noam.hod@weizmann.ac.il)
"""Run numbers, run folder names, facilities and timestamps (old tracker_lib/utils.py)."""
from __future__ import annotations

import datetime
import time

from ..errors import WTrackerError


def facility_of(inputfile: str) -> str | None:
    """"E320" or "ELI" from the input-file path (E320 wins if both appear), as the old code guessed it. Only for what
    the old code made (where it moved the raw files, its run folders); WTracker itself follows RUN.facility."""
    s = str(inputfile)
    if "E320" in s or "e320" in s:
        return "E320"
    if "ELI" in s or "eli" in s:
        return "ELI"
    return None


def format_run_number(run: int, facility: str | None) -> str:
    """The run folder name the old code made: run_ + the zero-padded run number, 7 digits for E320; for ELI 9 digits
    below run 1000 and 10 from 1000 on. "" for an unknown facility. WTracker's own run folders follow run_digits of
    config/facilities.toml (the same numbers for E320 and ELI-NP)."""
    if facility == "E320":
        if run < 0 or run >= 10000000:
            raise WTrackerError(f"run number {run} is not supported for E320")
        return f"run_{run:07d}"
    if facility == "ELI":
        if run < 0 or run >= 10000000000:
            raise WTrackerError(f"run number {run} is not supported for ELI")
        return f"run_{run:09d}" if run < 1000 else f"run_{run:010d}"
    return ""


def run_from_file(name: str, file_per_shot: bool = False) -> int:
    """The run number from a raw-file name, e.g. tree_09_02_2024_21_39_47_Run128.root -> 128.
    With one file per shot (ELI beam: ..._Run1270_10.root) the shot is appended: 127010."""
    words = str(name).split("_")
    word = words[-1] if not file_per_shot else words[-2] + words[-1]
    return int(word.replace("Run", "").replace(".root", ""))


def to_ms(timestamp) -> float:
    """A DAQ timestamp in ms; one in ns (above 1e15, i.e. after 1970 + 31 years in ms) is converted: the Meta tree of
    detevtlib 20260318 (E320 Dec 2026) stores run_start in ms but run_end in ns."""
    return timestamp / 1e6 if timestamp > 1e15 else timestamp


def human_timestamp(timestamp_ms, fmt="%d/%m/%Y, %H:%M:%S") -> str:
    """A DAQ timestamp in ms -> local time."""
    return time.strftime(fmt, time.localtime(timestamp_ms / 1000))


def human_timestamp_ns(timestamp_ns, fmt="%d/%m/%Y, %H:%M:%S") -> str:
    return time.strftime(fmt, time.localtime(timestamp_ns / 1e9))


def run_length(run_start_ms, run_end_ms, unit="hours") -> int:
    """The run length rounded to whole hours (or days)."""
    d = datetime.datetime.fromtimestamp(run_end_ms / 1000) - datetime.datetime.fromtimestamp(run_start_ms / 1000)
    x = {"hours": 3600, "days": 86400}.get(unit, -1)
    return round(d.total_seconds() / x)
