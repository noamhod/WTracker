# WTracker - written by Noam Tal Hod (noam.hod@weizmann.ac.il)
"""Import of the old ``.txt`` configs (the format before WTracker) (configparser + commented run blocks).

The values are read with the very same getters as the old ``tracker_lib/config.py`` (including the
``eval`` of non-numeric numbers), so that the imported TOML reproduces the old configuration exactly.

Run blocks (``# ### begin N`` ... ``# ### end N``) become entries of a run catalog: each block is expanded
exactly as the old ``scripts/submit_multirun.py`` did, parsed, and whatever differs from the base file
(input file, event range, per-run beam-quality windows, ...) is stored with the run.
"""
from __future__ import annotations

import configparser
import os
import re
from dataclasses import dataclass, field
from pathlib import Path

from ..errors import ConfigError, WTrackerError
from . import toml_io
from .schema import BY_PATH, REMOVED, RENAMED, SCHEMA, Key
from .values import to_toml

RUN_KEYS = ("inputfile", "first2process", "nmax2process")


# ----------------------------------------------------------------------------- the old getters
class LegacyIni:
    """The old getters, verbatim in behaviour, on a configparser."""

    def __init__(self, text: str, strict: bool = True):
        self.cp = configparser.RawConfigParser(strict=strict)
        self.cp.optionxform = str  # preserve case sensitivity
        self.cp.read_string(text)

    def has(self, section, var):
        return self.cp.has_option(section, var)

    def raw(self):
        return {(s, k): v for s in self.cp.sections() for k, v in self.cp.items(s)}

    def getS(self, section, var):
        return str(dict(self.cp.items(section))[var])

    def getF(self, section, var):
        expr = dict(self.cp.items(section))[var]
        if not expr.isnumeric():
            return float(eval(expr))
        return float(expr)

    def getI(self, section, var):
        expr = dict(self.cp.items(section))[var]
        if not expr.isnumeric():
            return int(eval(expr))
        return int(expr)

    def getB(self, section, var):
        return True if int(dict(self.cp.items(section))[var]) == 1 else False

    def getArrS(self, section, var):
        return self.getS(section, var).split(" ")

    def getArrI(self, section, var):
        return [int(x) for x in self.getS(section, var).split(" ")]

    def getArrF(self, section, var):
        return [float(x) for x in self.getS(section, var).split(" ")]

    def getRangeF(self, section, var):
        f = self.getArrF(section, var)
        if len(f) != 2:
            raise ConfigError(f'{var} must be two floats "min max", got "{self.getS(section, var)}"')
        if f[0] >= f[1]:
            raise ConfigError(f'{var} min must be smaller than max, got "{self.getS(section, var)}"')
        return f

    def _pairs(self, section, var):
        return [x.split(":") for x in self.getS(section, var).split(" ")]

    def getMapS2F(self, section, var):
        return {x[0]: float(x[1]) for x in self._pairs(section, var)}

    def getMapI2F(self, section, var):
        return {int(x[0]): float(x[1]) for x in self._pairs(section, var)}

    def getMapS2T(self, section, var):
        out = {}
        for x in self._pairs(section, var):
            s = x[1].split(",")
            out[x[0]] = (int(s[0]), int(s[1]))
        return out

    def getMapI2ArrS(self, section, var):
        return {int(x[0]): x[1].split(",") for x in self._pairs(section, var)}

    def getMapS2ArrF(self, section, var):
        return {x[0]: [float(n) for n in x[1].split(",")] for x in self._pairs(section, var)}

    def getMap2MapF(self, section, var):
        out = {}
        for x in self._pairs(section, var):
            ff = {}
            for ss in x[1].split(","):
                kv = ss.split("=")
                ff[kv[0]] = float(kv[1])
            out[x[0]] = ff
        return out

    def getMaterial(self, section, var):
        out = []
        for it in self.getS(section, var).split():
            name, t, x0 = it.split(":")
            out.append({"name": name, "thickness_mm": float(t), "X0_mm": float(x0)})
        return out

    def getWsArrF(self, section, var):  # whitespace split, as config.py does for these few keys
        return [float(r) for r in self.getS(section, var).split()]


_GETTER = {"bool": "getB", "int": "getI", "float": "getF", "str": "getS", "list[float]": "getArrF",
           "list[int]": "getArrI", "list[str]": "getArrS", "range": "getRangeF", "map[str,float]": "getMapS2F",
           "map[int,float]": "getMapI2F", "map[str,pair]": "getMapS2T", "map[int,list[str]]": "getMapI2ArrS",
           "map[str,list[float]]": "getMapS2ArrF", "map[str,map[str,float]]": "getMap2MapF", "material": "getMaterial"}
_WS_LISTS = {"fit_material_rows", "fit_board_half", "fit_board_hole"}


def legacy_value(ini: LegacyIni, key: Key):
    """The value of one schema key as the old config.py read it (raises KeyError if absent)."""
    if key.name in _WS_LISTS:
        return ini.getWsArrF(key.section, key.name)
    if key.name == "stavepivot":
        return {stv: [float(c) for c in xyz] for stv, xyz in ini.getMapI2ArrS(key.section, key.name).items()}
    return getattr(ini, _GETTER[key.type])(key.section, key.name)


# ----------------------------------------------------------------------------- run blocks
def find_blocks(lines: list[str]) -> dict[int, list[int]]:
    """As submit_multirun.find_blocks: run -> [begin line + 1, end line + 1] (0-based line numbers + 1)."""
    blocks: dict[int, list[int]] = {}
    for iline, line in enumerate(lines):
        if line.startswith("# ### begin "):
            blocks[int(line.split(" ")[-1])] = [iline + 1, 0]
        if line.startswith("# ### end "):
            run = int(line.split(" ")[-1])
            if run not in blocks:
                raise ConfigError(f"Reached end of {run} but did not get its beginning")
            blocks[run][1] = iline + 1
    return blocks


def expand_block(text: str, run: int) -> str:
    """The config of one run, exactly as submit_multirun wrote it (including its off-by-one: the line
    right after '# ### end N' also loses a leading '# ')."""
    lines = text.splitlines(keepends=True)
    blocks = find_blocks(lines)
    if run not in blocks:
        raise ConfigError(f"run {run} has no block")
    b = blocks[run]
    return "".join(line.removeprefix("# ") if (b[0] - 1 <= i <= b[1]) else line for i, line in enumerate(lines))


_LIVE_BEGIN = re.compile(r"^### begin (\d+)\s*$")
_LIVE_END = re.compile(r"^### end (\d+)\s*$")


def normalize_live_blocks(text: str) -> tuple[str, list[int]]:
    """Re-comment the blocks left live by hand ('### begin N' .. '### end N' without the '# '),
    which gives back the template with every block commented. Returns (template, the live runs)."""
    lines = text.splitlines(keepends=True)
    out, live, inside = [], [], None
    for line in lines:
        mb = _LIVE_BEGIN.match(line)
        if inside is None and mb:
            inside = int(mb.group(1))
            live.append(inside)
        if inside is not None:
            out.append("# " + line)
            me = _LIVE_END.match(line)
            if me and int(me.group(1)) == inside:
                inside = None
        else:
            out.append(line)
    if inside is not None:
        raise ConfigError(f"block {inside} has a '### begin' but no '### end'")
    return "".join(out), live


_SECTION = re.compile(r"^\[([^\]]+)\]")
_OPTION = re.compile(r"^([A-Za-z0-9_]+)\s*[=:]")


def per_run_text(text: str, run: int) -> str:
    """The intended config of one run, i.e. what you get by commenting whatever run is live and
    uncommenting the block of this run (as submit_multirun does):
      1. blocks left live by hand are re-commented (the template);
      2. the block of this run is uncommented, exactly as submit_multirun does;
      3. a live section outside the block that the block brings again (e.g. the [BEAMQUALITY] of a run left
         live without block markers) is commented, if the block redefines every key in it;
      4. live lines outside the block that define the same keys as the block are commented (the block wins).
    Without such duplicates (3, 4) the result is exactly submit_multirun's output."""
    template, _ = normalize_live_blocks(text)
    lines = template.splitlines(keepends=True)
    b = find_blocks(lines).get(run)
    if b is None:
        raise ConfigError(f"run {run} has no block")
    inblock = lambda i: b[0] - 1 <= i <= b[1]
    exp = [line.removeprefix("# ") if inblock(i) else line for i, line in enumerate(lines)]
    # 3. the sections the block brings, with the keys it gives them
    blk: dict = {}
    sec = None
    for i, line in enumerate(exp):
        if not inblock(i):
            continue
        ms, mo = _SECTION.match(line), _OPTION.match(line)
        if ms:
            sec = ms.group(1)
            blk.setdefault(sec, set())
        elif mo and sec is not None:
            blk[sec].add(mo.group(1))
    comment = set()
    i = 0
    while i < len(exp):
        ms = _SECTION.match(exp[i])
        if ms and not inblock(i) and ms.group(1) in blk:
            name, members = ms.group(1), [i]
            j = i + 1
            while j < len(exp) and not (not inblock(j) and _SECTION.match(exp[j])):
                mo = _OPTION.match(exp[j])
                if mo and not inblock(j):
                    if mo.group(1) not in blk[name]:
                        raise ConfigError(f"run {run}: the live [{name}] section (line {i + 1}) has {mo.group(1)}, which the block does not redefine")
                    members.append(j)
                j += 1
            comment.update(members)
            i = j
            continue
        i += 1
    exp = ["# " + line if k in comment else line for k, line in enumerate(exp)]
    # 4. the keys the block defines (with the sections now in effect), commented outside the block
    sec, owner, defined = None, [], set()
    for k, line in enumerate(exp):
        ms = _SECTION.match(line)
        if ms:
            sec = ms.group(1)
            owner.append(None)
            continue
        mo = _OPTION.match(line)
        owner.append((sec, mo.group(1)) if mo else None)
        if mo and inblock(k):
            defined.add((sec, mo.group(1)))
    return "".join("# " + line if (not inblock(k) and owner[k] in defined) else line for k, line in enumerate(exp))


def block_description(text: str, run: int) -> str:
    lines = normalize_live_blocks(text)[0].splitlines()
    b = find_blocks([l + "\n" for l in lines])[run]
    for line in lines[b[0]:b[1] - 1]:
        m = re.match(r"^#\s*###\s*(.*\S)\s*$", line)
        if m and not m.group(1).startswith(("begin ", "end ")) and not set(m.group(1)) <= {"#", "-", "=", " "}:
            return m.group(1)
    return ""


def run_from_file(name: str, is_file_per_shot: bool) -> int:
    """As utils.get_run_from_file."""
    words = name.split("_")
    word = words[-1] if not is_file_per_shot else words[-2] + words[-1]
    return int(word.replace("Run", "").replace(".root", ""))


def facility_from_inputfile(inputfile: str) -> str:
    """As the old config.py: E320 wins if both names appear. The old code's ELI is ELI-NP (config/facilities.toml)."""
    if "E320" in inputfile or "e320" in inputfile:
        return "E320"
    if "ELI" in inputfile or "eli" in inputfile:
        return "ELI-NP"
    raise ConfigError(f"cannot tell the facility from the input file {inputfile!r}: give it explicitly")


# ----------------------------------------------------------------------------- keys missing from configs older than the key
_BQ_OFF = [0.0, 5.0, 0.0]
PRE_KEY_VALUES: dict = {
    # The values that reproduce what the code did before each key existed (checked in the history of the old code,
    # 20 Dec 2026). Only used with import_text(fill_missing=True), for old configs the old code can no longer load.
    ("RUN", "hists_light"): False,           # light mode (TH1F/TH2F, big histograms not written) is an opt-in reduction
    ("SEED", "seed_min_layerpairs"): 0,      # 0 = demand all layer pairs, as hough_seeder.py_OK_23122025 always did
    ("SEED", "seed_maxcls_per_layer"): 0,    # 0 = no per-layer cluster cap; no seeder version had a hard-coded one
    ("FIT", "fit_fixtheta2"): False,         # theta2 was a free fit parameter (mle_fit.py_15022026)
    ("FIT", "fit_theta2_pMeV"): 2500.0,      # its starting guess was hard-coded as highland_log_theta_sq(p_MeV=2.5e3)
    ("CUTS", "cut_antidk_algn"): False,      # the anti-dark-current cut did not exist
    ("CUTS", "cut_theta2"): False,           # the theta2 cut did not exist
    ("CUTS", "cut_theta2_max"): 1e-8,        # (inert with cut_theta2 = 0; the value all the user's configs use)
    # [BEAMQUALITY] is read only by trigger_analyzer_new.py, never by the reco. Configs older than the section used the
    # older trigger_analyzer.py (hard-coded thresholds for runs 502, 503, 510 only). All windows off (leading 0),
    # exactly as the user's own later Feb2025 configs set them for run 502:
    ("BEAMQUALITY", "toro_direction"): "both",
    **{("BEAMQUALITY", k): _BQ_OFF for k in ("toro2040", "toro2452", "toro3163", "toro3255")},
    ("BEAMQUALITY", "pmt_direction"): "up",
    **{("BEAMQUALITY", k): _BQ_OFF for k in ("pmt3060", "pmt3070", "pmt3179", "pmt3350", "pmt3360")},
    ("BEAMQUALITY", "radmon_direction"): "up",
    ("BEAMQUALITY", "radmon"): [0.0, 3.0, 0.0],
    ("BEAMQUALITY", "bpm_direction"): "down",
    **{("BEAMQUALITY", k): _BQ_OFF for k in ("bpm_pb_3156", "bpm_q0_3218", "bpm_q1_3265", "bpm_q2_3315")},
}


def _old_format(v) -> str:
    """A value as the old .txt files write it (read back by the old getters)."""
    if isinstance(v, bool):
        return "1" if v else "0"
    if isinstance(v, list):
        return " ".join(_old_format(x) for x in v)
    return str(v) if not isinstance(v, float) else repr(v)


def missing_pre_keys(text: str) -> list:
    """The PRE_KEY_VALUES keys that neither the template nor any run block of this old config sets."""
    template, _ = normalize_live_blocks(text)
    have = set(LegacyIni(template).raw())
    for run in find_blocks(template.splitlines(keepends=True)):
        try:
            have |= set(LegacyIni(per_run_text(text, run)).raw())
        except configparser.Error:
            pass
    return [f"{s}.{n}" for (s, n) in PRE_KEY_VALUES if (s, n) not in have]


def filled_template(text: str, paths: list, values: dict | None = None) -> str:
    """The template (live blocks re-commented) with the given keys added as live lines, right after their live
    [SECTION] header (a missing section is added at the end). values: {(section, name): typed}, default
    PRE_KEY_VALUES."""
    values = PRE_KEY_VALUES if values is None else values
    template, _ = normalize_live_blocks(text)
    lines = template.splitlines(keepends=True)
    if lines and not lines[-1].endswith("\n"):
        lines[-1] += "\n"
    by_section: dict = {}
    for path in paths:
        s, n = path.split(".", 1)
        by_section.setdefault(s, []).append(f"{n} = {_old_format(values[(s, n)])}\n")
    for s in by_section:  # (no inline comments: the old parser keeps them in the value)
        by_section[s].insert(0, "### filled: this config is older than the keys below\n")
    for s, new in by_section.items():
        idx = next((i for i, line in enumerate(lines) if line.strip() == f"[{s}]"), None)
        if idx is None:
            lines += ["\n", f"[{s}]\n"] + new
        else:
            lines[idx + 1:idx + 1] = new
    return "".join(lines)


def reference_values(ref_text: str, paths: list) -> dict:
    """The values of a reference (newer) old config for the given keys: what it sets itself, and for the keys it
    lacks too, its own PRE_KEY_VALUES fill. {(section, name): typed}."""
    ref = filled_template(ref_text, missing_pre_keys(ref_text))
    ini = LegacyIni(ref)
    out = {}
    for path in paths:
        s, n = path.split(".", 1)
        if not ini.has(s, n):
            raise ConfigError(f"the reference config does not set {path} either")
        out[(s, n)] = legacy_value(ini, BY_PATH[path])
    return out


# Keys that the code once read as ONE number for every chip (getF) and now reads per chip (getMapS2F); the old
# reader is still in the old tracker_lib/config.py as a comment.
_SCALAR_TO_PER_CHIP = ("CUTS.cut_RoI_btrfly_xcenter", "CUTS.cut_RoI_btrfly_ycenter")


def upgrade_old_formats(text: str) -> tuple[str, list]:
    """Rewrite values in a format older than the current code: a single RoI centre becomes the same value on
    every chip of `detectors` (what the old getF reader did). Returns (text, the keys rewritten)."""
    template, _ = normalize_live_blocks(text)
    ini = LegacyIni(template)
    dets = next((v.split() for (s, n), v in ini.raw().items() if n == "detectors"), None)
    lines = template.splitlines(keepends=True)
    done = []
    for path in _SCALAR_TO_PER_CHIP:
        sec, name = path.split(".")
        raw = ini.raw().get((sec, name))
        if raw is None or ":" in raw:
            continue
        if not dets:
            raise ConfigError(f"{path} is a single number but the config has no detectors list to spread it over")
        for i, line in enumerate(lines):
            m = re.match(rf"^({re.escape(name)}\s*[=:]\s*)(\S+)\s*$", line)
            if m:
                lines[i] = m.group(1) + " ".join(f"{d}:{m.group(2)}" for d in dets) + "\n"
                done.append(path)
                break
    return "".join(lines), done


# ----------------------------------------------------------------------------- import
@dataclass
class Imported:
    """The result of importing one old config file."""
    source: str
    values: dict                      # (section, name) -> typed value, the base file
    runs: dict = field(default_factory=dict)   # run -> {"file", "first2process", "nmax2process", "description", "overrides": {(s,n): value}}
    facility: str = ""
    warnings: list = field(default_factory=list)
    filled: list = field(default_factory=list)  # "SECTION.key" added for a config older than the key (fill_missing)
    filled_from: str = ""                       # where their values come from: "PRE_KEY_VALUES" or a reference config
    upgraded: list = field(default_factory=list)  # "SECTION.key" rewritten from an older format (upgrade_old_formats)

    def layer_values(self, layer: str) -> dict:
        """{(section, name): typed value} of the keys of one layer."""
        return {sk: v for sk, v in self.values.items() if BY_PATH[f"{sk[0]}.{sk[1]}"].layer == layer}

    def layer_tables(self, layer: str) -> dict:
        """{section: {key: toml value}} of the keys of one layer, in schema order."""
        return tables_of(self.layer_values(layer))


def tables_of(values: dict) -> dict:
    """{(section, name): typed value} -> {section: {key: toml value}}, in schema order."""
    out: dict = {}
    for key in SCHEMA:
        if (key.section, key.name) in values:
            out.setdefault(key.section, {})[key.name] = to_toml(key, values[(key.section, key.name)])
    return out


def _typed(ini: LegacyIni, warnings: list, source: str) -> dict:
    out = {}
    for (section, name), raw in ini.raw().items():
        if name == "saveprimitive" and section == "RUN":
            continue
        key = BY_PATH.get(f"{section}.{name}")
        if (section, name) == ALGN_WINDOW:  # read, compared with the analysis window and dropped (drop_alignment_window)
            out[ALGN_WINDOW] = legacy_value(ini, Key(section, name, "range", "profile", None, ""))
            continue
        if key is None and f"{section}.{name}" in RENAMED:  # an old name: read it as it was, store it under the new one
            new = BY_PATH[RENAMED[f"{section}.{name}"]]
            out[(new.section, new.name)] = legacy_value(ini, Key(section, name, new.type, new.layer, new.default, new.doc, new.choices))
            continue
        if key is None and f"{section}.{name}" in REMOVED:  # every old config has these: dropped without a warning
            continue
        if key is None:
            warnings.append(f"{source}: {section}.{name} is not read by the code - dropped")
            continue
        out[(section, name)] = legacy_value(ini, key)
    if ini.has("RUN", "saveprimitive"):
        if ini.has("RUN", "saveprimitive_pixels") or ini.has("RUN", "saveprimitive_clusters"):
            raise ConfigError("saveprimitive is replaced by saveprimitive_pixels and saveprimitive_clusters - keep only those two")
        sp = ini.getB("RUN", "saveprimitive")
        out[("RUN", "saveprimitive_pixels")] = sp
        out[("RUN", "saveprimitive_clusters")] = sp
    return out


ALGN_WINDOW = ("ALIGNMENT", "chi2dofalgnrange")


def drop_alignment_window(base: dict, runs: dict, warnings: list, source: str) -> None:
    """The old configs give the alignment its own chi2/dof window (chi2dofalgnrange), mostly a repeat of the analysis
    window. It is dropped: combine and the alignment fits apply CUTS.cut_chi2dof (since 24 Dec 2026, no [COMBINE]
    section); a different window is named in a warning, to be given in the combine step."""
    cut = ("CUTS", "cut_chi2dof")

    def eff(entry, k):
        return entry["overrides"].get(k, base.get(k))
    differ = ([] if ALGN_WINDOW not in base or base[ALGN_WINDOW] == base.get(cut) else ["the template"]) \
        + [f"run {r}" for r, e in runs.items() if eff(e, ALGN_WINDOW) is not None and eff(e, ALGN_WINDOW) != eff(e, cut)]
    if differ:
        win = sorted({str(eff(e, ALGN_WINDOW)) for e in runs.values()} | ({str(base[ALGN_WINDOW])} if ALGN_WINDOW in base else set()))
        warnings.append(f"{source}: the alignment window ALIGNMENT.chi2dofalgnrange ({', '.join(win)}) differs from "
                        f"CUTS.cut_chi2dof in {', '.join(differ)}: not kept (combine and the alignment fits apply "
                        "cut_chi2dof; give the narrower window in the combine step)")
    base.pop(ALGN_WINDOW, None)
    for e in runs.values():
        e["overrides"].pop(ALGN_WINDOW, None)


def import_text(text: str, source: str = "<text>", facility: str | None = None, fill_missing: bool = False,
                reference: tuple | None = None) -> Imported:
    """Parse an old config: the base values (the template, every block commented) and one catalog entry
    per run (every block, plus a live run outside the blocks).
    fill_missing: add the keys of PRE_KEY_VALUES that the file does not set (for configs older than those keys),
    with the PRE_KEY_VALUES, or with the values of reference = (its source, its text), a newer old config;
    values in a format older than the code are also upgraded (upgrade_old_formats)."""
    warnings: list = []
    template, live = normalize_live_blocks(text)
    if live:
        warnings.append(f"{source}: block(s) {live} were left live; re-commented to get the template")
    upgraded: list = []
    if fill_missing:
        text, upgraded = upgrade_old_formats(text)
        if upgraded:
            template = text
            warnings.append(f"{source}: rewritten from an older format: {', '.join(upgraded)}")
    filled = missing_pre_keys(text) if fill_missing else []
    filled_from = ""
    if filled:
        values = reference_values(reference[1], filled) if reference else None
        filled_from = reference[0] if reference else "PRE_KEY_VALUES"
        text = filled_template(text, filled, values)
        template = text
        warnings.append(f"{source}: filled {len(filled)} keys older configs lack, from {filled_from}: {', '.join(filled)}")
    base = _typed(LegacyIni(template), warnings, source)
    blocks = find_blocks(template.splitlines(keepends=True))
    runs: dict = {}
    for run in blocks:
        try:
            ini = LegacyIni(per_run_text(text, run))
        except configparser.Error as e:  # the old flow could not run it either
            warnings.append(f"{source}: run {run} left out: its config cannot be parsed ({type(e).__name__}: {str(e).splitlines()[-1]})")
            continue
        vals = _typed(ini, [], source)
        diff = {sk: v for sk, v in vals.items() if sk not in base or base[sk] != v}
        entry = {"file": None, "first2process": 0, "nmax2process": 0, "description": block_description(text, run), "overrides": {}}
        for (s, n), v in diff.items():
            if s == "RUN" and n in RUN_KEYS:
                entry["file" if n == "inputfile" else n] = v
            else:
                entry["overrides"][(s, n)] = v
        for n in RUN_KEYS:  # a run key the block did not change comes from the base
            if ("RUN", n) in base and ("RUN", n) not in diff:
                entry["file" if n == "inputfile" else n] = base[("RUN", n)]
        runs[run] = entry
    if ("RUN", "inputfile") in base:  # a live run outside the blocks
        per_shot = bool(base.get(("RUN", "is_file_per_shot"), False))
        run = run_from_file(base[("RUN", "inputfile")], per_shot)
        if run in runs:
            warnings.append(f"{source}: the live input file is run {run}, which also has a block: the block is used")
        else:
            runs[run] = {"file": base[("RUN", "inputfile")], "first2process": base.get(("RUN", "first2process"), 0),
                         "nmax2process": base.get(("RUN", "nmax2process"), 0), "description": "", "overrides": {}}
    if facility is None:
        files = [base.get(("RUN", "inputfile"))] + [e["file"] for e in runs.values()]
        files = [f for f in files if f]
        if not files:
            raise ConfigError(f"{source}: no input file to tell the facility from: give it explicitly")
        facility = facility_from_inputfile(files[0])
    for n in RUN_KEYS:
        base.pop(("RUN", n), None)
    drop_alignment_window(base, runs, warnings, source)
    base[("RUN", "facility")] = facility
    return Imported(source=source, values=base, runs=runs, facility=facility, warnings=warnings, filled=filled,
                    filled_from=filled_from, upgraded=upgraded)


def import_file(path, facility: str | None = None, fill_missing: bool = False, reference=None) -> Imported:
    """reference: the path of a newer old config to take the missing keys from (with fill_missing)."""
    ref = (str(reference), Path(reference).read_text()) if reference else None
    return import_text(Path(path).read_text(), str(path), facility, fill_missing, ref)


# ----------------------------------------------------------------------------- writing the TOML files
def _docs(tables: dict) -> dict:
    return {(s, k): BY_PATH[f"{s}.{k}"].doc for s, body in tables.items() for k in body}


def _subtables(tables: dict) -> set:
    return {(s, k) for s, body in tables.items() for k, v in body.items()
            if isinstance(v, dict) and BY_PATH[f"{s}.{k}"].type.startswith("map[")}


def layer_text(imp: Imported, layer: str, title: str, values: dict | None = None, source: str | None = None) -> str:
    """The TOML text of one layer: the import's own keys of that layer, or the given values."""
    tables = imp.layer_tables(layer) if values is None else tables_of(values)
    header = f"{title}\nimported from the old {source or imp.source}\nlayer: {layer}  (keys documented in docs/configuration.md)"
    return toml_io.dumps(tables, docs=_docs(tables), header=header, subtable_keys=_subtables(tables))


def split_profile(imp: Imported, profile_base: dict) -> tuple[dict, dict]:
    """This import's profile values that differ from a shared profile: (for the job file, for the catalog).
    A key that some run also overrides goes to the catalog-wide overrides (they rank below the run's own), so the
    run's value still wins; job tables would rank above it."""
    mine = imp.layer_values("profile")
    if set(profile_base) - set(mine):
        raise ConfigError(f"{imp.source}: the shared profile has keys this config does not set: {sorted(set(profile_base) - set(mine))}")
    diff = {sk: v for sk, v in mine.items() if sk not in profile_base or profile_base[sk] != v}
    per_run = {sk for e in imp.runs.values() for sk in e["overrides"]}
    return {sk: v for sk, v in diff.items() if sk not in per_run}, {sk: v for sk, v in diff.items() if sk in per_run}


def catalog_text(imp: Imported, name: str, defaults: dict | None = None) -> str:
    """The catalog: per-run entries; override values shared by every run (when there are 2+) are written once
    as catalog-wide [overrides.SECTION] tables, together with `defaults` (values for the runs that do not
    override a key themselves, see split_profile)."""
    doc: dict = {"catalog": {"name": name, "facility": imp.facility, "source": imp.source}}
    entries = sorted(imp.runs.items())
    common: dict = {}
    if len(entries) > 1:
        first = entries[0][1]["overrides"]
        common = {sk: v for sk, v in first.items() if all(sk in e["overrides"] and e["overrides"][sk] == v for _, e in entries[1:])}
    wide = {**(defaults or {}), **common}  # a key every run overrides alike: its default would never be used
    lines = [toml_io.dumps(doc, header=f"run catalog {name}\nimported from the old {imp.source}").rstrip(), ""]
    if wide:
        lines.append("# for every run below, unless the run says otherwise")
        for s, body in tables_of(wide).items():
            lines.append(f"[overrides.{s}]")
            lines += [f"{k} = {toml_io.value(v)}" for k, v in body.items()]
        lines.append("")
    for run, e in entries:
        lines.append(f"[runs.{run}]")
        r = {"file": e["file"], "first2process": e["first2process"], "nmax2process": e["nmax2process"]}
        if e["description"]:
            r["description"] = e["description"]
        lines += [f"{k} = {toml_io.value(v)}" for k, v in r.items()]
        own = {sk: v for sk, v in e["overrides"].items() if sk not in common}
        for s, body in tables_of(own).items():
            lines.append(f"[runs.{run}.overrides.{s}]")
            lines += [f"{k} = {toml_io.value(v)}" for k, v in body.items()]
        lines.append("")
    return "\n".join(lines).rstrip() + "\n"


def write_imported(imp: Imported, config_root, name: str, setup: str | None = None, profile: str | None = None,
                   alignment: str | None = None, catalog: str | None = None, runs: list | None = None,
                   overwrite: bool = False, profile_base: dict | None = None, profile_source: str | None = None) -> Path:
    """Write the layers, the catalog and a job into config_root/{setups,profiles,alignment,runs,jobs}/.
    An existing file with identical content is reused; a different one is an error unless overwrite.
    profile_base: {(section, name): typed value} shared by several imports (it must hold only keys that this import
    has); the profile file gets those values, and this import's differences go to the job file (or, for keys some
    run also overrides, to the catalog-wide overrides: see split_profile)."""
    root = Path(config_root)
    names = {"setup": setup or name, "profile": profile or name, "alignment": alignment or name}
    paths = {}
    job_ov: dict = {}
    cat_defaults: dict = {}
    for layer, sub in (("setup", "setups"), ("profile", "profiles"), ("alignment", "alignment")):
        p = root / sub / f"{names[layer]}.toml"
        if layer == "profile" and profile_base is not None:
            job_ov, cat_defaults = split_profile(imp, profile_base)
            txt = layer_text(imp, layer, f"{layer} {names[layer]}", profile_base, profile_source)
        else:
            txt = layer_text(imp, layer, f"{layer} {names[layer]}")
        _write_or_reuse(p, txt, overwrite)
        paths[layer] = p
    cat_name = catalog or name
    cp = root / "runs" / f"{cat_name}.toml"
    _write_or_reuse(cp, catalog_text(imp, cat_name, cat_defaults), overwrite)
    meta = {"name": name, "imported_from": imp.source,  # the source: provenance only (the regression tests use it)
            **({"filled_keys": list(imp.filled), "filled_from": imp.filled_from} if imp.filled else {}),
            **({"upgraded_keys": list(imp.upgraded)} if imp.upgraded else {}),
            "layers": [os.path.relpath(paths[l], root / "jobs") for l in ("setup", "profile", "alignment")],
            "catalog": os.path.relpath(cp, root / "jobs"),
            "runs": sorted(runs if runs is not None else imp.runs)}
    tables = tables_of(job_ov)
    header = f"job {name}\nrun with: wtracker <command> <this file> [--run N ...]"
    if imp.filled:
        header += ("\nfilled_keys: the old config predates these keys; they were added with the values of filled_from"
                   "\n(PRE_KEY_VALUES = the behaviour before the keys existed, see wtracker.config.legacy)")
    if imp.upgraded:
        header += "\nupgraded_keys: rewritten from the format older code read (see legacy.upgrade_old_formats)"
    if tables:
        header += f"\nthe [SECTION] tables below override the layers ({sum(len(b) for b in tables.values())} keys)"
    text = toml_io.dumps({"job": meta, **tables}, docs=_docs(tables), header=header, subtable_keys=_subtables(tables))
    jp = root / "jobs" / f"{name}.toml"
    _write_or_reuse(jp, text, overwrite)
    return jp


def _write_or_reuse(path: Path, text: str, overwrite: bool) -> None:
    """Identical content (ignoring the header comment, which names the source) -> keep the file."""
    if path.exists():
        if _strip_header(path.read_text()) == _strip_header(text):
            return
        if not overwrite:
            raise ConfigError(f"{path} exists with different content: choose another name (or overwrite)")
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text)


def _strip_header(text: str) -> str:
    lines = text.splitlines()
    i = 0
    while i < len(lines) and (lines[i].startswith("#") or not lines[i].strip()):
        i += 1
    return "\n".join(lines[i:])


# ----------------------------------------------------------------------------- checking an import before writing it
def check_imported(imp: Imported) -> dict:
    """Resolve every run of an import in memory (no files written): {run: None if OK, else the error text}."""
    from .job import RunEntry, resolve
    layers = [(f"{imp.source} [{layer}]", imp.layer_tables(layer)) for layer in ("setup", "profile", "alignment")]
    out = {}
    for run, e in imp.runs.items():
        ov: dict = {}
        for (s, n), v in e["overrides"].items():
            ov.setdefault(s, {})[n] = to_toml(BY_PATH[f"{s}.{n}"], v)
        entry = RunEntry(run, e["file"], e["first2process"], e["nmax2process"], e["description"], ov)
        try:
            resolve(layers, entry)
            out[run] = None
        except WTrackerError as err:
            out[run] = str(err)
    return out
