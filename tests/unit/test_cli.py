import json

from wtracker.cli import main


def test_show_keys(cosmics_job, capsys):
    assert main(["config", "show", str(cosmics_job), "--run", "53", "--key", "fit_theta2_pMeV", "--key", "facility"]) == 0
    out = json.loads(capsys.readouterr().out)
    assert out == {"fit_theta2_pMeV": 2200.0, "facility": "ELI-NP"}


def test_show_dotted_and_unknown_keys(cosmics_job, capsys):
    assert main(["config", "show", str(cosmics_job), "--run", "53", "--key", "FIT.fit_theta2_pMeV"]) == 0
    assert json.loads(capsys.readouterr().out) == {"fit_theta2_pMeV": 2200.0}
    assert main(["config", "show", str(cosmics_job), "--run", "53", "--key", "nonsense"]) == 2
    assert "no key 'nonsense'" in capsys.readouterr().err


def test_show_sources(cosmics_job, capsys):
    assert main(["config", "show", str(cosmics_job), "--run", "53", "--key", "fit_theta2_pMeV", "--sources",
                 "--set", "FIT.fit_theta2_pMeV=1"]) == 0
    assert "# --set" in capsys.readouterr().out


def test_validate_all_runs(cosmics_job, capsys):
    assert main(["config", "validate", str(cosmics_job), "--all-runs"]) == 0
    assert capsys.readouterr().out.count("OK") == 7


def test_runs_list(cosmics_job, capsys):
    assert main(["runs", "list", str(cosmics_job)]) == 0
    out = capsys.readouterr().out
    assert "tree_Run53" in out or "Run53" in out or " 53 " in out


def test_error_is_reported_not_raised(cosmics_job, capsys):
    assert main(["config", "show", str(cosmics_job), "--run", "999999"]) == 2
    assert "not in the catalog" in capsys.readouterr().err


def test_docs(tmp_path):
    out = tmp_path / "c.md"
    assert main(["config", "docs", "--out", str(out)]) == 0
    text = out.read_text()
    assert "## FIT" in text and "`fit_theta2_pMeV`" in text


def test_default_output_root_is_outside_the_repo(monkeypatch):
    from wtracker.settings import DEFAULT_OUTPUT_ROOT, REPO
    assert DEFAULT_OUTPUT_ROOT.parent == REPO.parent and DEFAULT_OUTPUT_ROOT.name == "WTracker_data"
