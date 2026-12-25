# WTracker - written by Noam Tal Hod (noam.hod@weizmann.ac.il)
"""The configuration reference (docs/configuration.md), generated from the schema."""
from __future__ import annotations

from .schema import LAYERS, SCHEMA, SECTIONS


def _default(key) -> str:
    if key.required:
        return "**required**"
    if key.default is None:
        return "unset (see the description)"
    return f"`{key.default!r}`"


def reference_markdown() -> str:
    out = ["# Configuration reference", "",
           "Generated from `src/wtracker/config/schema.py` by `wtracker config docs` - do not edit by hand.", "",
           "Every key lives in a `[SECTION]` table of a TOML layer file. The *layer* column says where a key normally",
           "lives (`setup`, `profile`, `alignment`; `run` keys come from the run catalog). See `docs/configuration_guide.md`.", ""]
    out.append("Sections: " + ", ".join(f"[{s}](#{s.lower()})" for s in SECTIONS))
    out.append("")
    for sec in SECTIONS:
        out += [f"## {sec}", "", "| key | type | layer | default | description |", "|---|---|---|---|---|"]
        for k in SCHEMA:
            if k.section != sec:
                continue
            doc = k.doc + (f" One of: {', '.join(k.choices)}." if k.choices else "")
            out.append(f"| `{k.name}` | {k.type} | {k.layer} | {_default(k)} | {doc.replace('|', '/')} |")
        out.append("")
    counts = {layer: sum(1 for k in SCHEMA if k.layer == layer) for layer in LAYERS}
    out.append("Keys per layer: " + ", ".join(f"{layer} {n}" for layer, n in counts.items()) + f", total {len(SCHEMA)}.")
    return "\n".join(out) + "\n"
