"""Shared fixtures. Unit tests use only the curated configs in config/ and temporary files;
tests under tests/legacy/ compare with the old code (legacy_root in local.toml) and are skipped without it."""
import os
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[1]

# the tests compare configuration maps with relative input files: ignore a machine-local data_root (local.toml);
# tests that need the data pass data_root explicitly
os.environ["WTRACKER_DATA_ROOT"] = ""


@pytest.fixture
def config_root():
    return REPO / "config"


@pytest.fixture
def cosmics_job(config_root):
    return config_root / "jobs" / "eli_cosmics_dec2025_synced_wmatmap_2200MeV.toml"
