# WTracker - written by Noam Tal Hod (noam.hod@weizmann.ac.il)
"""Reading (tomllib) and writing (a small writer, enough for the config files) of TOML.

The writer emits, per section, first the plain keys (each with its schema doc as a comment) and then
the map-valued keys as sub-tables ``[SECTION.key]``, so that the files stay readable and diff well.
"""
from __future__ import annotations

import json
import math
import re
import textwrap
import tomllib
from pathlib import Path

_BARE = re.compile(r"^[A-Za-z0-9_-]+$")


def read(path) -> dict:
    with open(path, "rb") as f:
        return tomllib.load(f)


def loads(text: str) -> dict:
    return tomllib.loads(text)


def _key(k) -> str:
    k = str(k)
    return k if _BARE.match(k) else json.dumps(k)


def _scalar(v) -> str:
    if isinstance(v, bool):
        return "true" if v else "false"
    if isinstance(v, int):
        return str(v)
    if isinstance(v, float):
        if math.isnan(v):
            return "nan"
        if math.isinf(v):
            return "inf" if v > 0 else "-inf"
        r = repr(v)  # the shortest string that reads back to the same float
        return r
    if isinstance(v, str):
        return json.dumps(v, ensure_ascii=False)
    raise TypeError(f"cannot write {v!r} as a TOML scalar")


def value(v) -> str:
    """Any value as an inline TOML value."""
    if isinstance(v, dict):
        return "{" + ", ".join(f"{_key(k)} = {value(x)}" for k, x in v.items()) + "}"
    if isinstance(v, (list, tuple)):
        return "[" + ", ".join(value(x) for x in v) + "]"
    return _scalar(v)


def _comment(doc: str, width: int = 110) -> list[str]:
    if not doc:
        return []
    return ["# " + line for line in textwrap.wrap(doc, width)]


def dumps(doc: dict, docs: dict | None = None, header: str = "", subtable_keys: set | None = None) -> str:
    """doc = {table: {key: value}} or plain top-level keys; docs = {(table, key): text} for comments.
    subtable_keys: {(table, key)} written as [table.key] sub-tables (their value must be a dict)."""
    docs = docs or {}
    subtable_keys = subtable_keys or set()
    out: list[str] = []
    if header:
        out += ["# " + line if line else "#" for line in header.splitlines()]
        out.append("")
    plain = {k: v for k, v in doc.items() if not isinstance(v, dict)}
    for k, v in plain.items():
        out += _comment(docs.get(("", k), ""))
        out.append(f"{_key(k)} = {value(v)}")
    if plain:
        out.append("")
    for table, body in doc.items():
        if not isinstance(body, dict):
            continue
        out.append(f"[{_key(table)}]")
        subs = []
        for k, v in body.items():
            if (table, k) in subtable_keys and isinstance(v, dict):
                subs.append((k, v))
                continue
            out += _comment(docs.get((table, k), ""))
            out.append(f"{_key(k)} = {value(v)}")
        for k, v in subs:
            out.append("")
            out += _comment(docs.get((table, k), ""))
            out.append(f"[{_key(table)}.{_key(k)}]")
            for kk, vv in v.items():
                out.append(f"{_key(kk)} = {value(vv)}")
        out.append("")
    return "\n".join(out).rstrip() + "\n"


def write(path, doc: dict, **kw) -> None:
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    Path(path).write_text(dumps(doc, **kw))
