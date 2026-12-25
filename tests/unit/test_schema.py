"""The schema is the single source of truth for the configuration keys: check that it is consistent."""
from wtracker.config.schema import BY_NAME, BY_PATH, DERIVED_NAMES, LAYERS, REQUIRED, SCHEMA, TYPES


def test_names_are_unique():
    # the old code had one flat namespace (cfg["name"]), so a name may appear in one section only
    assert len(BY_NAME) == len(SCHEMA)
    assert len(BY_PATH) == len(SCHEMA)


def test_every_key_is_documented():
    undocumented = [k.path for k in SCHEMA if len(k.doc) < 10]
    assert not undocumented


def test_types_and_layers():
    for k in SCHEMA:
        assert k.type in TYPES, k
        assert k.layer in LAYERS, k


def test_choices_hold_the_default():
    for k in SCHEMA:
        if k.choices and k.default not in (REQUIRED, None):
            assert k.default in k.choices, k


def test_run_layer_holds_only_per_run_keys():
    assert {k.name for k in SCHEMA if k.layer == "run"} == {"inputfile", "first2process", "nmax2process"}


def test_derived_names_do_not_clash_with_input_keys():
    # derived map entries computed by resolve.build_map must not shadow an input key of another meaning
    clash = set(DERIVED_NAMES) & set(BY_NAME)
    assert not clash, clash


def test_key_groups_by_prefix():
    """The editor's groups inside a section: a common name prefix (antidk with dk; not the section-wide cut_)."""
    from collections import defaultdict
    from wtracker.config.schema import SCHEMA, key_groups
    names = [k.name for k in SCHEMA if k.section == "CUTS"]
    g = key_groups(names)
    groups = defaultdict(list)
    for n in names:
        if g[n]:
            groups[g[n]].append(n)
    assert set(groups) == {"cut_dk*, cut_antidk*", "cut_RoI_spot*", "cut_RoI_btrfly*", "cut_allow*", "cut_bdt*",
                           "cut_theta2*", "cut_spot*", "cut_strip*", "combine*"}
    assert set(groups["combine*"]) == {"combine_stave_tracks", "combine_stave_id", "combine_butterfly", "combine_butterfly_center"}
    assert set(groups["cut_dk*, cut_antidk*"]) == {"cut_dk_algn", "cut_antidk_algn", "cut_dk_algn_det", "cut_dk_algn_dxmin",
                                                  "cut_dk_algn_dxmax", "cut_dk_algn_dymin", "cut_dk_algn_dymax"}
    assert "cut_RoI_spot" in groups["cut_RoI_spot*"] and "cut_RoI_spot" not in groups["cut_RoI_btrfly*"]
    assert g["cut_chi2dof"] is None and g["cuts"] is None
    bq = key_groups([k.name for k in SCHEMA if k.section == "BEAMQUALITY"])
    assert bq["toro2040"] == bq["toro_direction"] == "toro*"
