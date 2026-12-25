import math

from wtracker.config import toml_io


def test_dumps_loads_round_trip():
    doc = {"RUN": {"a": 1, "b": 0.1, "c": "x y", "d": [1.0, 2.5e-07], "e": True, "f": [[1, 2], [3, 4]],
                   "g": {"0": 0.0, "1": -0.8}},
           "FIT": {"m": [{"name": "Si", "thickness_mm": 0.05, "X0_mm": 93.7}]}}
    text = toml_io.dumps(doc, docs={("RUN", "a"): "the a"}, header="title", subtable_keys={("RUN", "g")})
    assert text.startswith("# title")
    assert "# the a\na = 1" in text
    assert "[RUN.g]" in text
    assert toml_io.loads(text) == doc


def test_floats_are_exact():
    for x in (0.1, 1 / 3, 2.5e-07, 0.790544, 1e300, -0.0):
        assert toml_io.loads(f"v = {toml_io.value(x)}")["v"] == x
    assert math.isinf(toml_io.loads(f"v = {toml_io.value(math.inf)}")["v"])


def test_strings_are_escaped():
    s = 'a "quoted" \\ path\twith tab'
    assert toml_io.loads(f"v = {toml_io.value(s)}")["v"] == s
