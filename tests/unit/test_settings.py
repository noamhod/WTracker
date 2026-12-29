# WTracker - written by Noam Tal Hod (noam.hod@weizmann.ac.il)
"""The machine-local settings (local.toml): a copy of local.example.toml that was not edited is refused by name."""
import pytest

from wtracker import settings
from wtracker.errors import WTrackerError
from wtracker.settings import Settings

EXAMPLE = (settings.REPO / "local.example.toml").read_text()


@pytest.fixture
def repo(tmp_path, monkeypatch):
    """A repository folder and a home without local settings; no WTRACKER_* variables."""
    monkeypatch.setattr(settings, "REPO", tmp_path / "repo")
    monkeypatch.setattr(settings.Path, "home", lambda: tmp_path / "home")
    for v in ("WTRACKER_DATA_ROOT", "WTRACKER_OUTPUT_ROOT", "WTRACKER_LEGACY_ROOT"):
        monkeypatch.delenv(v, raising=False)
    (tmp_path / "repo").mkdir()
    return tmp_path / "repo"


def test_an_unedited_copy_of_the_example_is_refused_naming_the_file_and_key(repo):
    (repo / "local.toml").write_text(EXAMPLE)
    with pytest.raises(WTrackerError, match=r'data_root = "/path/to/WData/input" \(in .*local\.toml\) is still the '
                                            r'example path'):
        Settings.load()


def test_the_environment_wins_and_is_named(repo, monkeypatch, tmp_path):
    (repo / "local.toml").write_text(EXAMPLE)
    monkeypatch.setenv("WTRACKER_DATA_ROOT", str(tmp_path / "in"))
    with pytest.raises(WTrackerError, match="output_root .* is still the example path"):
        Settings.load()
    monkeypatch.setenv("WTRACKER_OUTPUT_ROOT", "/path/to/out")
    with pytest.raises(WTrackerError, match="the environment variable WTRACKER_OUTPUT_ROOT"):
        Settings.load()
    monkeypatch.setenv("WTRACKER_OUTPUT_ROOT", str(tmp_path / "out"))
    assert Settings.load() == Settings(tmp_path / "in", tmp_path / "out", None)


def test_edited_paths_and_no_file(repo, tmp_path):
    assert Settings.load().output_root == settings.DEFAULT_OUTPUT_ROOT and Settings.load().data_root is None
    (repo / "local.toml").write_text(EXAMPLE.replace("/path/to/WData", str(tmp_path / "WData")))
    assert Settings.load() == Settings(tmp_path / "WData" / "input", tmp_path / "WData" / "output", None)
