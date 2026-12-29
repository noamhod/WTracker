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
from .errors import WTrackerError

REPO = Path(__file__).resolve().parents[2]
DEFAULT_OUTPUT_ROOT = REPO.parent / "WTracker_data"
EXAMPLE_PREFIX = "/path/to/"     # the placeholder paths of local.example.toml


@dataclass(frozen=True)
class Settings:
    data_root: Path | None
    output_root: Path
    legacy_root: Path | None = None

    @staticmethod
    def load() -> "Settings":
        vals: dict = {}
        source: dict = {}
        for f in (Path.home() / ".config" / "wtracker" / "local.toml", REPO / "local.toml"):
            if f.exists():
                paths = toml_io.read(f).get("paths", {})
                vals.update(paths)
                source.update({k: str(f) for k in paths})
        for key, env in (("data_root", "WTRACKER_DATA_ROOT"), ("output_root", "WTRACKER_OUTPUT_ROOT"),
                         ("legacy_root", "WTRACKER_LEGACY_ROOT")):
            if env in os.environ:
                vals[key], source[key] = os.environ[env], f"the environment variable {env}"
        for key in ("data_root", "output_root", "legacy_root"):
            if str(vals.get(key, "")).startswith(EXAMPLE_PREFIX):
                raise WTrackerError(f"{key} = \"{vals[key]}\" (in {source[key]}) is still the example path of "
                                    f"local.example.toml: set it to the real folder on this machine (see \"Where the "
                                    f"data goes\" in README.md)")
        data = vals.get("data_root")
        out = vals.get("output_root", str(DEFAULT_OUTPUT_ROOT))
        old = vals.get("legacy_root")
        return Settings(Path(data).expanduser() if data else None, Path(out).expanduser(),
                        Path(old).expanduser() if old else None)
