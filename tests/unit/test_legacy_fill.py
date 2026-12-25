"""Filling keys that old configs lack: the inserted lines read back, through the old getters, as PRE_KEY_VALUES."""
from wtracker.config import legacy
from wtracker.config.schema import BY_PATH

OLD = """[RUN]
dbg = 0
# ### begin 7
# inputfile = data/x/tree_Run7.root
# ### end 7

[FIT]
fit_method = MLE
"""


def test_missing_and_filled_values_read_back():
    missing = legacy.missing_pre_keys(OLD)
    assert set(missing) == {f"{s}.{n}" for s, n in legacy.PRE_KEY_VALUES}
    text = legacy.filled_template(OLD, missing)
    ini = legacy.LegacyIni(text)
    for path in missing:
        s, n = path.split(".")
        assert legacy.legacy_value(ini, BY_PATH[path]) == legacy.PRE_KEY_VALUES[(s, n)], path
    assert legacy.missing_pre_keys(text) == []
    # existing sections get the keys right after their header; a missing section is appended
    assert text.index("hists_light") < text.index("dbg")
    assert text.index("fit_fixtheta2") < text.index("fit_method")
    assert text.rstrip().splitlines()[-1].startswith("bpm_q2_3315")
    # the run block still expands
    assert "inputfile = data/x/tree_Run7.root" in legacy.per_run_text(text, 7)


def test_keys_a_block_sets_are_not_filled():
    text = OLD.replace("# inputfile", "# [CUTS]\n# cut_antidk_algn = 1\n# inputfile")
    assert "CUTS.cut_antidk_algn" not in legacy.missing_pre_keys(text)


def test_import_records_the_filled_keys():
    imp = legacy.import_text(OLD, "old.txt", facility="E320", fill_missing=True)
    assert set(imp.filled) == {f"{s}.{n}" for s, n in legacy.PRE_KEY_VALUES}
    assert imp.values[("FIT", "fit_theta2_pMeV")] == 2500.0
    assert legacy.import_text(OLD, "old.txt", facility="E320").filled == []
