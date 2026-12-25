#!/usr/bin/env python
# WTracker - written by Noam Tal Hod (noam.hod@weizmann.ac.il)
"""Import the base configs of the old code into config/ (layers, catalogs, jobs).

    python tools/import_legacy_configs.py [--legacy /path/to/old/code] [--config-root config]

Setups of the same campaign are shared when identical; when two configs of a campaign differ in a setup key
the second gets a numbered variant (e320_jun2026_v2, ...), and the differing keys are printed.
Re-running is safe: identical files are kept.

config/ has been curated by hand since 22 Dec 2026 (the configs not needed were removed, the _alignment suffix was
dropped, the E320 MC moved to the high-chi2/dof alignment, the alignment layers carry their history), so the table
below is the record of the original import, with its original names. Import into an empty folder (--config-root) to
compare; the tool refuses to write into the repository's config/.
"""
from __future__ import annotations

import argparse
import re
from pathlib import Path

from wtracker.config import legacy, toml_io
from wtracker.errors import ConfigError

# old file stem -> (job name, setup campaign)
JOBS = {
    "config_cosmics_data_ELI-NP_Dec_2025_synced_wmatmap_2200MeV": ("eli_cosmics_dec2025_synced_wmatmap_2200MeV", "eli_cosmics_dec2025"),
    "config_cosmics_data_ELI-NP_Dec_2025_synced_wmatmap": ("eli_cosmics_dec2025_synced_wmatmap", "eli_cosmics_dec2025"),
    "config_cosmics_data_ELI-NP_Dec_2025_synced": ("eli_cosmics_dec2025_synced", "eli_cosmics_dec2025"),
    "config_cosmics_data_ELI-NP_Dec_2025_noalignment": ("eli_cosmics_dec2025_noalignment", "eli_cosmics_dec2025"),
    "config_cosmics_data_ELI-NP_Dec_2025_alignmentX": ("eli_cosmics_dec2025_alignmentX", "eli_cosmics_dec2025"),
    "config_beam_data_ELI-NP_Sep17_2026_merged": ("eli_beam_sep2026_merged", "eli_beam_sep2026"),
    "config_beam_data_ELI-NP_Sep17_2026_merge_noalignment": ("eli_beam_sep2026_merged_noalignment", "eli_beam_sep2026"),
    "config_beam_data_ELI-NP_Sep17_2026": ("eli_beam_sep2026_pershot", "eli_beam_sep2026"),
    "config_beam_data_E320_prototype_tracker_Feb2025": ("e320_feb2025", "e320_feb2025"),
    "config_beam_data_E320_prototype_tracker_Feb2025_alignment": ("e320_feb2025_alignment", "e320_feb2025"),
    "config_beam_data_E320_prototype_tracker_Feb2025_alignmentX": ("e320_feb2025_alignmentX", "e320_feb2025"),
    "config_beam_data_E320_prototype_tracker_Feb2025_noalignment": ("e320_feb2025_noalignment", "e320_feb2025"),
    "config_beam_data_E320_prototype_tracker_Feb2025_bkg_alignment": ("e320_feb2025_bkg_alignment", "e320_feb2025"),
    "config_beam_data_E320_prototype_tracker_Feb2025_bkg_alignmentX": ("e320_feb2025_bkg_alignmentX", "e320_feb2025"),
    "config_beam_data_E320_prototype_tracker_Nov2025": ("e320_nov2025", "e320_nov2025"),
    "config_beam_data_E320_prototype_tracker_Mar2026": ("e320_mar2026", "e320_mar2026"),
    "config_beam_data_E320_prototype_tracker_Mar2026_noalignment": ("e320_mar2026_noalignment", "e320_mar2026"),
    "config_beam_data_E320_prototype_tracker_Mar312026": ("e320_mar31_2026", "e320_mar2026"),
    "config_beam_data_E320_prototype_tracker_Jun102026_alignment": ("e320_jun2026_alignment", "e320_jun2026"),
    "config_beam_data_E320_prototype_tracker_Jun102026_alignmentX": ("e320_jun2026_alignmentX", "e320_jun2026"),
    "config_beam_data_E320_prototype_tracker_Jun102026_antidkalignment": ("e320_jun2026_antidkalignment", "e320_jun2026"),
    "config_beam_data_E320_prototype_tracker_Jun102026_noalignment": ("e320_jun2026_noalignment", "e320_jun2026"),
    "config_beam_data_E320_prototype_tracker_Jun102026_noalignment_maxclsperlyr2": ("e320_jun2026_noalignment_maxclsperlyr2", "e320_jun2026"),
    "config_beam_data_E320_prototype_tracker_Jun102026_prealign": ("e320_jun2026_prealign", "e320_jun2026"),
    "config_beam_data_E320_prototype_tracker_Jun102026_darkcurrent": ("e320_jun2026_darkcurrent", "e320_jun2026"),
    "config_beam_data_E320_prototype_tracker_Jun102026_bkg": ("e320_jun2026_bkg", "e320_jun2026"),
    "config_beam_data_E320_prototype_tracker_Jun102026_tests": ("e320_jun2026_tests", "e320_jun2026"),
    "config_beam_data_E320_prototype_tracker_Jun222026_noalignment": ("e320_jun22_2026_noalignment", "e320_jun2026"),
    "config_beam_data_E320_prototype_tracker_Jun242026_noalignment": ("e320_jun24_2026_noalignment", "e320_jun2026"),
    "config_MC_E320_jun2026": ("e320_mc_jun2026", "e320_mc_jun2026"),
    "config_MC_E320_feb2025": ("e320_mc_feb2025", "e320_mc_feb2025"),
    "config_MC_E320_single_population": ("e320_mc_single_population", "e320_mc_jun2026"),
    "config_MC_E320_test": ("e320_mc_test", "e320_mc_jun2026"),
    "config_alignment_test_unbiased": ("e320_alignment_test_unbiased", "e320_jun2026"),
}


# Old configs that predate some keys the code now requires (the old code stops on them). They are imported with
# those keys filled (approved by the user, 20 Dec 2026): None = with the values that reproduce the behaviour before
# the keys existed (legacy.PRE_KEY_VALUES); a stem = with the values of that newer config. Nov2025 follows the
# nearest newer config by date (Mar2026: run 847 after Nov2025's 729), as the user asked; its single-number RoI
# centres are also rewritten in the per-chip format of the newer configs.
FILL_MISSING = {
    "config_beam_data_E320_prototype_tracker_Feb2025": None,
    "config_beam_data_E320_prototype_tracker_Nov2025": "config_beam_data_E320_prototype_tracker_Mar2026",
    "config_beam_data_E320_prototype_tracker_Mar2026": None,
    "config_beam_data_E320_prototype_tracker_Mar2026_noalignment": None,
    "config_beam_data_E320_prototype_tracker_Mar312026": None,
    "config_beam_data_E320_prototype_tracker_Jun222026_noalignment": None,
    "config_beam_data_E320_prototype_tracker_Jun242026_noalignment": None,
}

# job -> the profile it shares (the base profile holds, for every key all of them set, the value most of them use;
# ties go to the first listed, the newest)
PROFILE_GROUP = {
    "eli_cosmics_dec2025": "eli_cosmics", "eli_beam_sep2026": "eli_beam",
    "e320_feb2025": "e320_feb2025", "e320_nov2025": "e320_nov2025", "e320_mar2026": "e320_mar2026",
    "e320_jun2026": "e320_beam_2026", "e320_mc_jun2026": "e320_mc", "e320_mc_feb2025": "e320_mc",
}


def _same_text(p: Path, text: str) -> bool:
    return p.exists() and legacy._strip_header(p.read_text()) == legacy._strip_header(text)


def variant_name(text: str, folder: Path, base: str) -> str:
    """base if its file is new or identical, else the first identical-or-free numbered variant."""
    for i in range(1, 100):
        name = base if i == 1 else f"{base}_v{i}"
        p = folder / f"{name}.toml"
        if not p.exists() or _same_text(p, text):
            return name
    raise ConfigError(f"too many variants of {base}")


def reuse_name(text: str, folder: Path, preferred: str) -> str:
    """The name of an existing file with this content, else preferred."""
    for p in sorted(folder.glob("*.toml")):
        if _same_text(p, text):
            return p.stem
    return preferred


def shared_profile(imps: list) -> dict:
    """{(section, name): value} over the keys every import sets: the most used value (ties: the first)."""
    common = set.intersection(*(set(i.layer_values("profile")) for i in imps))
    base = {}
    for sk in sorted(common):
        vals = [i.layer_values("profile")[sk] for i in imps]
        counts = [sum(1 for w in vals if w == v) for v in vals]
        base[sk] = vals[counts.index(max(counts))]
    return base


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--legacy", default=None, help="the old code (default: legacy_root of local.toml)")
    ap.add_argument("--config-root", required=True, help="an empty folder to import into (not the repository's config/)")
    a = ap.parse_args()
    from wtracker.settings import Settings
    legacy_root = Path(a.legacy) if a.legacy else Settings.load().legacy_root
    if legacy_root is None:
        raise SystemExit("where is the old code? give --legacy or set legacy_root in local.toml")
    root = Path(a.config_root)
    if root.resolve() == (Path(__file__).resolve().parents[1] / "config").resolve():
        raise SystemExit("config/ is curated by hand now: import into another folder")
    left_out, good = [], []
    for stem, (job, campaign) in JOBS.items():
        src = legacy_root / "conf" / f"{stem}.txt"
        try:
            ref = FILL_MISSING.get(stem)
            imp = legacy.import_file(src, fill_missing=stem in FILL_MISSING,
                                     reference=legacy_root / "conf" / f"{ref}.txt" if ref else None)
            if ref:
                imp.filled_from = f"conf/{ref}.txt"
        except Exception as e:
            left_out.append((stem, f"cannot be imported: {e}"))
            continue
        imp.source = f"conf/{stem}.txt"
        bad = {run: err for run, err in legacy.check_imported(imp).items() if err}
        if bad:
            left_out.append((stem, f"{len(bad)}/{len(imp.runs)} runs do not resolve, e.g. run {next(iter(bad))}: {next(iter(bad.values()))[:300]}"))
            continue
        good.append((stem, job, campaign, imp))
    groups: dict = {}
    for stem, job, campaign, imp in good:
        groups.setdefault(PROFILE_GROUP[campaign], []).append(imp)
    bases = {g: shared_profile(imps) for g, imps in groups.items()}
    for stem, job, campaign, imp in good:
        setup = variant_name(legacy.layer_text(imp, "setup", ""), root / "setups", campaign)
        atext = legacy.layer_text(imp, "alignment", "")
        zero = not any(re.search(r"[1-9]", ln.split("=", 1)[1]) for ln in atext.splitlines() if "=" in ln and not ln.startswith("#"))
        alignment = reuse_name(atext, root / "alignment", f"{imp.facility.lower()}_zero" if zero else job)
        group = PROFILE_GROUP[campaign]
        _, cat_defaults = legacy.split_profile(imp, bases[group])
        catalog = reuse_name(legacy.catalog_text(imp, job, cat_defaults), root / "runs", job)
        members = ", ".join(Path(i.source).name for i in groups[group])
        jp = legacy.write_imported(imp, root, job, setup=setup, profile=group, alignment=alignment, catalog=catalog,
                                   profile_base=bases[group], profile_source=f"the common values of {members}")
        n_ov = sum(len(body) for t, body in toml_io.read(jp).items() if t != "job")
        notes = [f"{len(imp.filled)} keys filled from {Path(imp.filled_from).name}"] if imp.filled else []
        notes += [f"{len(imp.upgraded)} keys upgraded"] if imp.upgraded else []
        notes += [f"setup variant {setup}"] if setup != campaign else []
        notes += [f"alignment shared with {alignment}"] if alignment != job else []
        notes += [f"catalog shared with {catalog}"] if catalog != job else []
        print(f"{stem}.txt -> {jp.relative_to(root.parent)}: {len(imp.runs)} runs, {n_ov} keys differ from profile {group}"
              + (f" ({'; '.join(notes)})" if notes else ""))
        for w in imp.warnings:
            if "global_corr_dz" not in w and "were left live" not in w and "filled" not in w:
                print("    note:", re.sub(r"^\S+: ", "", w))
    for stem, why in left_out:
        print(f"LEFT OUT {stem}.txt: {why}")


if __name__ == "__main__":
    main()
