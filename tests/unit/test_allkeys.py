"""config/keys.toml (user, 23 Dec 2026): one file that lists every key, so one can see whether a key exists
without looking through all the configs."""
import re
import tomllib
from pathlib import Path

from wtracker.config.allkeys import all_keys_toml
from wtracker.config.schema import BY_PATH, SCHEMA
from wtracker.config.values import from_toml

CONFIG = Path(__file__).resolve().parents[2] / "config"


def _listed(text: str) -> list[str]:
    """SECTION.key of every key the file writes: active, commented out (#key = ...) or as a [SECTION.key] table."""
    out, sec = [], None
    for ln in text.splitlines():
        m = re.match(r"^\[([A-Za-z]+)(?:\.(\w+))?\]$", ln)
        if m:
            sec = m.group(1)
            if m.group(2):
                out.append(f"{sec}.{m.group(2)}")
                sec = None   # the lines that follow are the table's entries
            continue
        m = re.match(r"^#?(\w+) = ", ln)
        if m and sec:
            out.append(f"{sec}.{m.group(1)}")
    return out


def test_all_keys_file_lists_every_key_once():
    """Regenerate with `wtracker config allkeys` when this fails after a schema change."""
    listed = _listed((CONFIG / "keys.toml").read_text())
    assert sorted(listed) == sorted(k.path for k in SCHEMA)


def test_all_keys_values_have_the_schema_types():
    doc = tomllib.loads((CONFIG / "keys.toml").read_text())
    n = 0
    for section, body in doc.items():
        for name, v in body.items():
            from_toml(BY_PATH[f"{section}.{name}"], v)
            n += 1
    assert n > 200


def test_all_keys_text_names_the_files():
    """The generator itself: the dipole shows E320 values and says which setups have it."""
    text = all_keys_toml(CONFIG)
    assert sorted(_listed(text)) == sorted(k.path for k in SCHEMA)
    i = text.index("[DIPOLE]")
    setups = sorted(p.stem for p in (CONFIG / "setups").glob("*.toml"))
    with_dipole = [s for s in setups if "[DIPOLE]" in (CONFIG / "setups" / f"{s}.toml").read_text()]
    assert with_dipole == [s for s in setups if s.startswith("e320_")]     # every E320 setup, no ELI one
    assert f"set in setups: e320_* ({len(with_dipole)} of {len(setups)})" in text[i:i + 600]
    from wtracker.config import toml_io
    first = toml_io.read(CONFIG / "setups" / f"{with_dipole[0]}.toml")["DIPOLE"]["fDipoleTesla"]   # the example shown
    assert f"fDipoleTesla = {toml_io.value(first)}" in text[i:i + 900]


def test_refresh_after_a_change(tmp_path):
    """The tools that write config files call allkeys.refresh: written only when it changes, only where it exists."""
    import shutil
    from wtracker.config import allkeys
    d = tmp_path / "config"
    shutil.copytree(CONFIG, d)
    msgs = []
    assert allkeys.refresh(d, msgs.append) is False and msgs == []        # nothing changed
    p = d / "setups" / "e320_jun2026.toml"
    p.write_text(p.read_text().replace("[DIPOLE]", "[DIPOLE]\n# moved", 1).replace("\nfDipoleTesla =", "\n#fDipoleTesla =", 1))
    assert allkeys.refresh(d, msgs.append) is True and msgs == ["updated keys.toml"]
    text = (d / "keys.toml").read_text()
    meta = text[text.index("fDipoleTesla") - 400:text.index("fDipoleTesla")]
    assert "e320_feb2025" in meta and "e320_jun2026," not in meta and "e320_* (" not in meta
    (d / "keys.toml").unlink()
    assert allkeys.refresh(d, msgs.append) is False and not (d / "keys.toml").exists()
