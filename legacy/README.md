# Legacy scripts

Old scripts that the `wtracker` commands replace, kept for reference only. Like `studies/`, they import the OLD library
(`tracker_lib` of the old code) and are not part of the package.

| script | replaced by |
|---|---|
| `generator.py`, `generator_beamonly.py`, `generator_wild_tests.py` (and `bremss.py`, which only they use) | `wtracker mc` (the fast MC of `scripts/mc_generator.py`) |
| `alignment_fitter.py` (one run) | `wtracker align chips` (any number of runs) |
| `trigger_analyzer.py` (the 2025 file format, hard-coded thresholds) | `wtracker e320 beam-quality` (the 2026 format, thresholds from `[BEAMQUALITY]`); the bad-trigger lists of the 2025 runs, made by this script, are read from their old run folders |

Run one from the folder of the old code (`legacy_root` in `local.toml`):
`cd $WTRACKER_LEGACY_ROOT && PYTHONPATH=$PWD python /path/to/WTracker/legacy/<script>.py ...`.
