# WTracker - written by Noam Tal Hod (noam.hod@weizmann.ac.il)
"""config/keys.toml: every key of the schema in one TOML file, with what it is and which shipped files set it.

Not a layer: it is there to look up whether a key exists before adding one, and to copy keys from."""
from __future__ import annotations

import textwrap
import tomllib
from pathlib import Path

from .schema import REQUIRED, SCHEMA, SECTIONS
from .toml_io import _key, value

FOLDERS = ("setups", "profiles", "alignment", "runs", "jobs")   # the files whose keys are listed in "set in"
MAX_INLINE = 100    # a longer table is written as a [SECTION.key] sub-table at the end of its section
WIDTH = 116

HEADER = """\
Every key WTracker knows, by section, in the order of the schema (tables written as [SECTION.key] sub-tables come at
the end of their section). Generated from src/wtracker/config/schema.py and the shipped configs - do not edit by
hand. The tools that write config files (`wtracker web`, `runs add`, `align adopt`, `config import-legacy`) update it;
after a schema change or a config edited by hand, run `wtracker config allkeys` (a test checks that it lists every
key).

This is not a layer and no job uses it. Look up here whether a key already exists before adding one, then copy the
keys you need into a setup, profile, alignment layer or job (in the same [SECTION]). Each key has a comment: what it
is; its type, the layer it belongs to, and whether it is required, has a default or may be left out; and which
shipped files set it (folder: files; "e320_*" = all the E320 files of that folder).

The value written is the default. A key without a default shows the value of the first shipped file that sets it
(the comment names the file). "#key = <type>" (commented out) marks a key that has no default and that no shipped
file sets, and the per-run keys, which come from the run catalog."""


def _tables(doc: dict, folder: str) -> list[dict]:
    """The {SECTION: {key: value}} tables a config file sets (run catalogs: their overrides)."""
    if folder == "runs":
        out = [doc.get("overrides", {})]
        out += [r.get("overrides", {}) for r in doc.get("runs", {}).values() if isinstance(r, dict)]
        return out
    return [{s: b for s, b in doc.items() if s not in ("job", "catalog") and isinstance(b, dict)}]


def shipped_values(config_dir: Path) -> tuple[dict, dict]:
    """({folder: [file stems]}, {"SECTION.key": [(folder, stem, value), ...]}) over the shipped config files."""
    files, found = {}, {}
    for folder in FOLDERS:
        paths = sorted((config_dir / folder).glob("*.toml"))
        files[folder] = [p.stem for p in paths]
        for p in paths:
            doc = tomllib.loads(p.read_text())
            seen = set()
            for tables in _tables(doc, folder):
                for section, body in tables.items():
                    for name, v in body.items():
                        path = f"{section}.{name}"
                        if path not in seen:
                            seen.add(path)
                            found.setdefault(path, []).append((folder, p.stem, v))
    return files, found


def _set_in(where: list, files: dict) -> str:
    if not where:
        return "set in no shipped file"
    parts = []
    for folder in FOLDERS:
        stems = [s for f, s, _ in where if f == folder]
        if not stems:
            continue
        allf = files[folder]
        if set(stems) == set(allf):
            parts.append(f"{folder}: all {len(allf)}")
            continue
        for pre in ("e320_", "eli_"):
            group = [s for s in allf if s.startswith(pre)]
            if group and set(stems) == set(group):
                parts.append(f"{folder}: {pre}* ({len(stems)} of {len(allf)})")
                break
        else:
            parts.append(f"{folder}: {', '.join(stems)}")
    return "set in " + "; ".join(parts)


def _status(key) -> str:
    if key.default is REQUIRED:
        return "required"
    if key.default is None:
        return "may be left out"
    text = value(key.default)
    return f"default {text}" if len(text) <= 40 else "has a default"


def _comment(text: str) -> list[str]:
    return ["# " + ln for ln in textwrap.wrap(text, WIDTH - 2)]


def refresh(config_dir, log=print) -> bool:
    """Regenerate <config_dir>/keys.toml after a tool changed a config file (`wtracker web`, `runs add`,
    `align adopt`, `config import-legacy`). Only a folder that has the file gets it, and it is written only when it changes.
    A failure is reported, never raised: the change itself is done."""
    path = Path(config_dir) / "keys.toml"
    if not path.exists():
        return False
    try:
        text = all_keys_toml(Path(config_dir))
        if text == path.read_text():
            return False
        path.write_text(text)
    except Exception as e:  # noqa: BLE001 - the catalog must never undo or block a saved change
        log(f"WARNING: could not update {path}: {e} (run `wtracker config allkeys`)")
        return False
    log(f"updated {path.name}")
    return True


def all_keys_toml(config_dir: Path) -> str:
    files, found = shipped_values(config_dir)
    out = ["# " + ln if ln else "#" for ln in HEADER.splitlines()]
    for sec in SECTIONS:
        out += ["", "", f"# {'=' * (WIDTH - 2)}", f"[{_key(sec)}]"]
        subtables = []
        for k in (k for k in SCHEMA if k.section == sec):
            where = found.get(k.path, [])
            doc = k.doc + (f" One of: {', '.join(k.choices)}." if k.choices else "")
            if k.default is not REQUIRED and k.default is not None:
                v, example = k.default, ""
            elif where:
                v, example = where[0][2], f" The value shown is from config/{where[0][0]}/{where[0][1]}.toml."
            else:
                v, example = None, ""
            block = _comment(doc) + _comment(f"[{k.type}, {k.layer}, {_status(k)}; {_set_in(where, files)}]{example}")
            if v is None or k.layer == "run":
                out += [""] + block + [f"#{_key(k.name)} = <{k.type}>"]
            elif isinstance(v, dict) and len(value(v)) > MAX_INLINE:
                subtables.append((k, v, block))
            else:
                out += [""] + block + [f"{_key(k.name)} = {value(v)}"]
        for k, v, block in subtables:
            out += [""] + block + [f"[{_key(sec)}.{_key(k.name)}]"]
            out += [f"{_key(n)} = {value(x)}" for n, x in v.items()]
    return "\n".join(out).rstrip() + "\n"
