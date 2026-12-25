<img src="docs/logo.svg" alt="WTracker logo" width="120" align="right">

# WTracker

Track reconstruction, alignment and analysis for the ALPIDE tracker:
- E320 at SLAC FACET-II (5 chips);
- ELI-NP (10 chips on 2 staves), with beam and cosmics.

WTracker is the modular rewrite of the group's earlier tracking code. The old code stays where it is, unchanged,
as the reference: every ported step was tested against it and gives identical results (see
[docs/dev/porting_status.md](docs/dev/porting_status.md)).

**To run the chain: [docs/quick_operation.md](docs/quick_operation.md).** What each step does and which files it
reads and writes: [docs/flow.md](docs/flow.md).

## Install

```bash
python3 -m venv .venv
.venv/bin/pip install -e ".[dev]"
cp local.example.toml local.toml      # then edit the data and output paths
```

ROOT (PyROOT) is needed to read raw data and write histograms: see [docs/install.md](docs/install.md).

## Commands

| command | what | was |
|---|---|---|
| `wtracker e320 beam-quality JOB` | E320: the bad-trigger list from the beam-line PVs | `trigger_analyzer_new.py` |
| `wtracker e320 bpms JOB` | E320: the BPM positions | `bpms_analyzer.py` |
| `wtracker eli sync RAW... --outdir DIR` | ELI: synchronise the trigger counters of the two staves | `stave_trigger_sync.py` |
| `wtracker noise JOB` | the noise scan (the noisy-pixel mask) | `noise_analyzer.py` |
| `wtracker reco JOB` | pixels, clusters, seeds, track fits | `multiproc_analyzer.py` |
| `wtracker summary JOB` | a quick look at the reconstruction histograms | `postproc_analyzer.py` |
| `wtracker analyze JOB` | track selection, analysis plots, the track list | `pickle_analyzer.py` |
| `wtracker runs add JOB --new` | add the new raw files to the job and its catalog (also in `wtracker web`) | (editing configs by hand) |
| `wtracker combine JOB` | several runs together, with the `[CUTS]` applied again (narrower with `--set`), and their plots | `alignment_fitter_multirun.py -pltonly 1` |
| `wtracker align chips JOB` | the per-chip alignment fit, any number of runs | `alignment_fitter_multirun.py` |
| `wtracker align staves JOB` | the stave-to-stave alignment (ELI) | `stave_alignment_fitter.py` |
| `wtracker align adopt LAYER JOB --as NEW` | install a fitted alignment as a new job (`--in-place`: the job's next iteration) | (editing configs by hand) |
| `wtracker align rollback JOB --to N` | set a job back to an earlier alignment iteration, deleting what the later ones made | - |
| `wtracker mc GEN.json --job JOB` | the fast MC | `mc_generator.py` |
| `wtracker bdt train / test / validate / plot SPEC` | E320: the dark-current BDT ([docs/bdt.md](docs/bdt.md)); the cut is `CUTS.cut_bdt` | `studies/darkcurrent/bdt_final.py` |
| `wtracker displays serve / gif` | browse the event displays; rotating GIFs | `serve_displays.py`, `evtdisp_gif.py` |
| `wtracker web` | the configuration editor in the browser | `dashboard.py` (read only) |
| `wtracker config show / validate / docs / import-legacy`, `wtracker runs list` | inspect and check the configuration | |

`JOB` is a job name from `config/jobs/` or a job file. Every processing command takes a run list,
`--run 1,2,4-8,11-15,20,21` (`A-B`: every run from A to B) or `--run all` (the job's runs, also the default; see
[Choosing the runs](docs/quick_operation.md#choosing-the-runs)), and `--set SECTION.key=value`;
`wtracker <command> --help` lists the rest.

## Configuration in one minute

There are no run blocks to comment and uncomment any more. A **job** names its layers and a **run catalog**,
and you choose the runs on the command line:

```
config/
  setups/      geometry of one campaign: chips, staves, offsets, material        (rarely changes)
  profiles/    reconstruction choices: seeding, fit, cuts, plots                  (shared by a campaign's jobs)
  alignment/   alignment constants: per chip, stave moves, global corrections    (one file per alignment)
  runs/        run catalogs: run -> file, event range, per-run overrides
  jobs/        a job = layers + catalog + its own overrides
  mc/          the MC generator configurations
```

A value is taken from, in increasing priority: the layers (in the order the job lists them), the catalog's
overrides (for all its runs, then for the one run), the job's own tables, and `--set SECTION.key=value`.

```bash
wtracker runs list       eli_cosmics_dec2025_synced_wmatmap_2200MeV
wtracker config show     eli_cosmics_dec2025_synced_wmatmap_2200MeV --run 55 --key fit_theta2_pMeV --sources
wtracker config validate e320_jun2026 --all-runs
wtracker web             # then http://127.0.0.1:8765 (how to use it: docs/configuration_guide.md, "The web editor")
```

The editor writes only job files, checks every change against all the job's runs first, and refuses the alignment
constants (they come from `align adopt`). A job with outputs is changed only on confirmation; the usual route is
"save as a new job".

- Concepts and recipes: [docs/configuration_guide.md](docs/configuration_guide.md).
- Every key: [docs/configuration.md](docs/configuration.md), generated from the schema (`wtracker config docs`).

## Tests

```bash
.venv/bin/python -m pytest -m "not slow"   # the fast tests
.venv/bin/python -m pytest tests/unit      # without the old code
.venv/bin/python -m pytest                 # everything, with the comparisons against the old code on raw data (long)
```

`tests/legacy/` compares WTracker with the old code, which it finds at `legacy_root` in `local.toml` (or at
`$WTRACKER_LEGACY_ROOT`). Those tests are skipped without it.

## Layout

```
src/wtracker/        the package: config, io, reco, fitting (incl. the Kalman filter), analysis, alignment,
                     display, sim, facilities (e320, eli), web
DetectorEvent/       the raw-data dictionaries, one folder per DAQ version
config/              the configurations (TOML)
tests/unit/          fast tests, no external data
tests/legacy/        comparisons with the old code
studies/             the studies done with the old code, as sources (not part of the package; see its README)
legacy/              old scripts replaced by commands, kept for reference
tools/               one-off maintenance scripts (e.g. importing the old configs)
docs/                user and developer documentation
```

Contributing: [CONTRIBUTING.md](CONTRIBUTING.md). Design: [docs/architecture.md](docs/architecture.md).
