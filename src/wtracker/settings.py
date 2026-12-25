# WTracker - written by Noam Tal Hod (noam.hod@weizmann.ac.il)
"""Machine-local settings: where the raw data is, where the outputs go and (for the comparison tests and the
studies) where the old code is.

Looked up in this order (the first that sets a value wins):
  1. environment variables  WTRACKER_DATA_ROOT, WTRACKER_OUTPUT_ROOT, WTRACKER_LEGACY_ROOT
  2. <repo>/local.toml       (not in git; copy local.example.toml)
  3. ~/.config/wtracker/local.toml
  [paths]
  data_root   = "/path/to/data"       # run-catalog file paths are relative to this
  output_root = "/path/to/outputs"    # every command writes below <output_root>/<job>/...
  legacy_root = "/path/to/old/code"   # optional: the code before WTracker (tests/legacy, studies/, legacy/)
The default output_root is WTracker_data/ NEXT TO the repository (not inside it), so the outputs never mix with the
code and a fresh clone or a deleted checkout leaves them alone.
"""
from __future__ import annotations

import os
from dataclasses import dataclass
from pathlib import Path

from .config import toml_io

REPO = Path(__file__).resolve().parents[2]
DEFAULT_OUTPUT_ROOT = REPO.parent / "WTracker_data"


@dataclass(frozen=True)
class Settings:
    data_root: Path | None
    output_root: Path
    legacy_root: Path | None = None

    @staticmethod
    def load() -> "Settings":
        vals: dict = {}
        for f in (Path.home() / ".config" / "wtracker" / "local.toml", REPO / "local.toml"):
            if f.exists():
                vals.update(toml_io.read(f).get("paths", {}))
        data = os.environ.get("WTRACKER_DATA_ROOT", vals.get("data_root"))
        out = os.environ.get("WTRACKER_OUTPUT_ROOT", vals.get("output_root", str(DEFAULT_OUTPUT_ROOT)))
        old = os.environ.get("WTRACKER_LEGACY_ROOT", vals.get("legacy_root"))
        return Settings(Path(data).expanduser() if data else None, Path(out).expanduser(),
                        Path(old).expanduser() if old else None)
