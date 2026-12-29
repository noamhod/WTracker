import pytest

from wtracker.config.schema import BY_NAME
from wtracker.config.values import from_toml, to_toml
from wtracker.errors import ConfigError


@pytest.mark.parametrize("name,good,expected", [
    ("doVtx", 1, True), ("doVtx", False, False),
    ("nprintout", 20, 20),
    ("fit_theta2_pMeV", 2200, 2200.0),
])
def test_scalars(name, good, expected):
    v = from_toml(BY_NAME[name], good)
    assert v == expected and type(v) is type(expected)


@pytest.mark.parametrize("name,bad", [("doVtx", 2), ("doVtx", "yes"), ("nprintout", 2.5), ("nprintout", True),
                                      ("fit_theta2_pMeV", "2200")])
def test_scalar_type_errors(name, bad):
    with pytest.raises(ConfigError):
        from_toml(BY_NAME[name], bad)


def test_choices():
    with pytest.raises(ConfigError, match="not one of"):
        from_toml(BY_NAME["runtype"], "neutrinos")
    assert from_toml(BY_NAME["runtype"], "cosmics") == "cosmics"


def test_int_keyed_maps_round_trip():
    key = BY_NAME["deltax"]
    v = from_toml(key, {"0": 0.0, "1": 0.79})
    assert v == {0: 0.0, 1: 0.79}
    assert to_toml(key, v) == {"0": 0.0, "1": 0.79}
    with pytest.raises(ConfigError, match="integers"):
        from_toml(key, {"a": 1.0})


def test_every_type_round_trips_through_toml(config_root):
    """Every value in the curated configs survives TOML -> python -> TOML unchanged."""
    from wtracker.config import toml_io
    from wtracker.config.schema import BY_PATH
    seen = set()
    for f in sorted(config_root.glob("*/*.toml")):
        if f.parent.name in ("jobs", "runs", "bdt"):   # bdt: the BDT specs are not configuration layers
            continue
        for section, body in toml_io.read(f).items():
            for name, raw in body.items():
                key = BY_PATH[f"{section}.{name}"]
                assert to_toml(key, from_toml(key, raw)) == raw, (f, key.path)
                seen.add(key.type)
    assert len(seen) >= 10  # most types are exercised
