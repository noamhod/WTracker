# WTracker - written by Noam Tal Hod (noam.hod@weizmann.ac.il)
"""The facilities: config/facilities.toml, one table per facility, saying which parts of the code apply to it.

RUN.facility names a table (or one of its aliases). The code asks the facility's properties (beam_line, chip_pads,
...), never its name, so a new facility is one more table. The file is read from the config folder of the job (the
folder holding jobs/, setups/, ...), and from the repository's config/ when that folder has none.
"""
from __future__ import annotations

import tomllib
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path

from ..errors import ConfigError, WTrackerError

FILE = "facilities.toml"
PADS = ("order", "number")
BOARDS = ("always", "cosmics", "never")


@dataclass(frozen=True)
class Facility:
    name: str
    title: str
    aliases: tuple
    beam_line: bool
    chip_pads: str
    chip_grid: tuple
    track_slopes_x: tuple
    track_slopes_y: tuple
    material_layers: bool
    boards_in_displays: str
    wall_page: bool
    run_digits: tuple

    def boards(self, runtype: str) -> bool:
        """Whether the event displays draw the carrier boards for this run type."""
        return self.boards_in_displays == "always" or (self.boards_in_displays == "cosmics" and runtype == "cosmics")


def _pair(name, key, v, kind=float):
    if not (isinstance(v, list) and len(v) == 2 and all(isinstance(x, (int, float)) and not isinstance(x, bool) for x in v)):
        raise ConfigError(f"{FILE} [{name}] {key} must be two numbers, e.g. [{kind(0)}, {kind(1)}]; it is {v!r}")
    return tuple(kind(x) for x in v)


def _facility(name: str, t: dict) -> Facility:
    want = {f for f in Facility.__dataclass_fields__ if f != "name"}
    missing, unknown = sorted(want - set(t)), sorted(set(t) - want)
    if missing or unknown:
        raise ConfigError(f"{FILE} [{name}]: " + "; ".join(([f"missing {', '.join(missing)}"] if missing else []) +
                                                           ([f"unknown {', '.join(unknown)}"] if unknown else [])))
    for k in ("beam_line", "material_layers", "wall_page"):
        if not isinstance(t[k], bool):
            raise ConfigError(f"{FILE} [{name}] {k} must be true or false; it is {t[k]!r}")
    if t["chip_pads"] not in PADS:
        raise ConfigError(f"{FILE} [{name}] chip_pads must be one of {', '.join(PADS)}; it is {t['chip_pads']!r}")
    if t["boards_in_displays"] not in BOARDS:
        raise ConfigError(f"{FILE} [{name}] boards_in_displays must be one of {', '.join(BOARDS)}; it is {t['boards_in_displays']!r}")
    if not (isinstance(t["aliases"], list) and all(isinstance(a, str) for a in t["aliases"])):
        raise ConfigError(f"{FILE} [{name}] aliases must be a list of names")
    grid, digits = _pair(name, "chip_grid", t["chip_grid"], int), _pair(name, "run_digits", t["run_digits"], int)
    if min(grid) < 1 or not 1 <= digits[0] <= digits[1] <= 12:
        raise ConfigError(f"{FILE} [{name}]: chip_grid needs positive numbers, run_digits 1 to 12 (the second >= the first)")
    return Facility(name, str(t["title"]), tuple(t["aliases"]), t["beam_line"], t["chip_pads"], grid,
                    _pair(name, "track_slopes_x", t["track_slopes_x"]), _pair(name, "track_slopes_y", t["track_slopes_y"]),
                    t["material_layers"], t["boards_in_displays"], t["wall_page"], digits)


def path(config_dir=None) -> Path:
    """The facilities file of a config folder; the repository's when the folder has none."""
    from ..settings import REPO
    if config_dir is not None and (Path(config_dir) / FILE).is_file():
        return Path(config_dir) / FILE
    return REPO / "config" / FILE


@lru_cache(maxsize=16)
def _read(p: str, mtime: float) -> dict:
    try:
        doc = tomllib.loads(Path(p).read_text())
    except tomllib.TOMLDecodeError as e:
        raise ConfigError(f"{p}: {e}") from None
    facs = {name: _facility(name, t) for name, t in doc.items() if isinstance(t, dict)}
    seen = {}
    for f in facs.values():
        for n in (f.name, *f.aliases):
            if n in seen and seen[n] != f.name:
                raise ConfigError(f"{p}: the name {n!r} is used by both {seen[n]} and {f.name}")
            seen[n] = f.name
    return facs


def load(config_dir=None) -> dict[str, Facility]:
    """{name: Facility} of the config folder (see path)."""
    p = path(config_dir)
    if not p.is_file():
        raise ConfigError(f"no {FILE} in {p.parent}")
    return _read(str(p), p.stat().st_mtime)


def names(config_dir=None) -> list[str]:
    return list(load(config_dir))


def find(name: str, config_dir=None) -> Facility:
    """The facility called `name` or with `name` among its aliases."""
    facs = load(config_dir)
    for f in facs.values():
        if name == f.name or name in f.aliases:
            return f
    raise ConfigError(f"RUN.facility = {name!r} is not in {path(config_dir)}: one of {', '.join(facs)}"
                      " (or add a table for it there)")


def config_dir_of(job_path) -> Path:
    """The config folder of a job file (config/jobs/x.toml -> config/)."""
    return Path(job_path).resolve().parent.parent


def run_folder(run: int, digits) -> str:
    """run_ + the run number padded to digits = (below run 1000, from run 1000 on) digits."""
    n = digits[0] if run < 1000 else digits[1]
    if run < 0 or run >= 10 ** n:
        raise WTrackerError(f"run number {run} does not fit the {n}-digit run folders of this facility")
    return f"run_{run:0{n}d}"
