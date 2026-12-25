# WTracker - written by Noam Tal Hod (noam.hod@weizmann.ac.il)
"""Backups of the configuration files that the tools change in place (the editor's "save into this job", restoring an
earlier version, adding runs to a catalog and a job): before a file is overwritten, a copy goes to
<config dir>/.backup/<the same relative path, with the time>, e.g. .backup/jobs/eli_beam.20261221-153012.toml.
Nothing is ever removed from there. The folder is not in git: git keeps the history of what is committed, the backups
cover the edits in between.
"""
from __future__ import annotations

import shutil
import time
from pathlib import Path

from ..errors import WTrackerError

LAYER_DIRS = ("jobs", "runs", "profiles", "setups", "alignment", "mc")
STAMP = "%Y%m%d-%H%M%S"


def config_dir_of(path) -> Path:
    """The config folder of a file in it (config/jobs/x.toml -> config/; also one level down, as the alignment
    iterations of a job: config/alignment/<job>/iter2.toml -> config/)."""
    path = Path(path).resolve()
    if path.parent.name in LAYER_DIRS:
        return path.parent.parent
    if path.parent.parent.name in LAYER_DIRS:
        return path.parent.parent.parent
    return path.parent


def backup_dir(path) -> Path:
    path = Path(path).resolve()
    cdir = config_dir_of(path)
    return cdir / ".backup" / path.parent.relative_to(cdir)


def backup(path) -> Path | None:
    """Copy the file into the backup folder (None if it does not exist yet). Returns the copy."""
    path = Path(path)
    if not path.exists():
        return None
    d = backup_dir(path)
    d.mkdir(parents=True, exist_ok=True)
    stamp = time.strftime(STAMP)
    dst = d / f"{path.stem}.{stamp}{path.suffix}"
    i = 2
    while dst.exists():  # two saves in the same second
        dst = d / f"{path.stem}.{stamp}-{i}{path.suffix}"
        i += 1
    shutil.copy2(path, dst)
    return dst


def backups(path) -> list[Path]:
    """The backups of a file, newest first."""
    path = Path(path)
    d = backup_dir(path)
    if not d.is_dir():
        return []
    out = [p for p in d.glob(f"{path.stem}.*{path.suffix}") if p.name[len(path.stem) + 1:][:15].replace("-", "").isdigit()]

    def order(p):   # the time, then the counter of several saves in the same second (x.<time>.toml, x.<time>-2.toml, ...)
        rest = p.name[len(path.stem) + 1:]
        n = rest[15:].removesuffix(path.suffix)
        return rest[:15], int(n[1:]) if n.startswith("-") and n[1:].isdigit() else 1
    return sorted(out, key=order, reverse=True)


def when(backup_path: Path) -> str:
    """'2026-12-21 15:30:12' from a backup's name."""
    s = Path(backup_path).name.split(".")[-2][:15]
    try:
        return time.strftime("%Y-%m-%d %H:%M:%S", time.strptime(s, STAMP))
    except ValueError:
        return s


def find_backup(path, name: str) -> Path:
    """The backup of `path` called `name` (only a name from backups(path) is accepted)."""
    for p in backups(path):
        if p.name == name:
            return p
    raise WTrackerError(f"no backup {name!r} of {Path(path).name}")


def write(path, text: str) -> Path | None:
    """Back the file up, then write the text. Returns the backup (None for a new file)."""
    b = backup(path)
    Path(path).write_text(text)
    return b
