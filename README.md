<img src="docs/logo.svg" alt="WTracker logo" width="120" align="right">

# WTracker

Track reconstruction, alignment and analysis for the ALPIDE tracker:
- E320 at SLAC FACET-II (5 chips);
- ELI-NP (10 chips on 2 staves), with beam and cosmics;
- WLAB, the Weizmann lab (4 layers stacked vertically, cosmics).

What the code does differently for each facility (the beam line, the layout of the per-chip pages, ...) is a table in
[config/facilities.toml](config/facilities.toml): another facility (e.g. ELI-BL) is one more table there, see
[Facilities](docs/configuration_guide.md#facilities).

WTracker is the modular rewrite of the group's earlier tracking code. The old code stays where it is, unchanged,
as the reference: every ported step was tested against it and gives identical results (see
[docs/dev/porting_status.md](docs/dev/porting_status.md)).

**To run the chain: [docs/quick_operation.md](docs/quick_operation.md).** What each step does and which files it
reads and writes: [docs/flow.md](docs/flow.md).

## Install

```bash
python3 -m venv .venv
.venv/bin/pip install -e ".[dev]"
cp local.example.toml local.toml      # then edit the data and output paths (the /path/to/ examples are refused)
```

ROOT (PyROOT) is needed to read raw data and write histograms: see [docs/install.md](docs/install.md).

### The DetectorEvent libraries (C++)

The raw files hold the DAQ's C++ event classes, so reading them needs the DetectorEvent dictionary of the DAQ version
that wrote them. Its sources are in `DetectorEvent/<version>/`, and each setup names its version (`RUN.detevtlib`):
`20251209` for ELI-NP, `20260318` for E320 in 2026, `20250517` for E320 in Nov 2025, `20250223` for E320 in Feb 2025.
The compiled library is not in git: build each version you need once per machine, and again after a ROOT upgrade
(needs ROOT and cmake):

```bash
tools/build_detector_event.sh 20251209    # = cd DetectorEvent/20251209; mkdir build; cd build; cmake ..; make; cp the library up
```

WTracker loads the version a job names by its absolute path, so it needs nothing more. Plain ROOT (`root`, a
TBrowser, your own macros) finds the classes only through `LD_LIBRARY_PATH`, so for those add the folder of the version
whose files you open, e.g. in `~/.zshrc` or `~/.bashrc`:

```bash
export LD_LIBRARY_PATH=/path/to/WTracker/DetectorEvent/20251209:$LD_LIBRARY_PATH
```

Details, and why only one version at a time: [docs/install.md](docs/install.md#detectorevent-dictionaries).

## Where the data goes

WTracker reads the raw data from one folder, `data_root`, and writes everything it makes into another,
`output_root`. Both are outside the repository and set in `local.toml` (or in the environment variables
`WTRACKER_DATA_ROOT` and `WTRACKER_OUTPUT_ROOT`). The suggested layout keeps them in a `WData/` folder next to the
repository:

```
WTracker/                                  this repository
WData/
  input/                                   data_root: the raw data; the processing steps only read it
    data/
      e320_cosmics_Dec2026/                one folder per campaign (a data-taking period, or an MC sample)
        runs/
          tree_Run1304.root                one raw file per run
          tree_Run1305.root
      eli_beam_Sep17_2026_merged/
        runs/
          tree_Run1270.root
      eli_cosmics_Dec2025_synced_wmatmap_2200MeV/
        runs/
          tree_Run53.root                  the stave-synchronised file (wtracker eli sync)
          tree_Run53_sync.txt              and its summary
  output/                                  output_root: everything WTracker writes
    <job>/                                 one folder per job (config/jobs/<job>.toml)
      run_0001304/                         one folder per run: the reconstruction and analysis outputs, the
                                           noise scan, the bad-trigger list (beam_quality/), the configuration
                                           each step ran with (config_used/), the event displays (event_displays/)
      combine/                             wtracker combine
      alignment/                           the alignment fits
    logs/web/                              the logs of the commands started from wtracker web
    mc/                                    the raw files of the fast MC (wtracker mc; its catalog points here)
    bdt/                                   the BDT models and their plots
```

- **The catalog points to the raw files.** A job's run catalog (`config/runs/<catalog>.toml`) gives each run's
  file relative to `data_root`: `data_dir` with `file_pattern` (e.g. `tree_Run{run}.root`), or a `file` per run.
  The same catalog then works on every machine: only `local.toml` differs. An absolute path works too.
- **The run folder's name follows the facility** (`RUN.facility` of the setup or the job, its `run_digits` in
  `config/facilities.toml`): `run_` and the run number padded to 7 digits for E320 and WLAB; for ELI-NP to 9
  digits, 10 from run 1000 on (as the old code named them). Name the campaign folders after the facility
  (`e320_...`, `eli_...`, `wlab_...`) to keep them apart; WTracker does not read the facility from the path.
- **The run number comes from the file name**, from its end: `..._Run<N>.root`. With one file per shot (ELI beam):
  `..._Run<N>_<shot>.root`.
- **ELI: synchronise the staves first.** `wtracker eli sync RAW... --outdir DIR` writes the synchronised copy of
  each raw file and its `_sync.txt` summary into `DIR`. Make `DIR` a campaign folder below `data/`, and point the
  catalog there; the original files are not changed.
- **WLAB: convert the lab files first.** The lab DAQ writes planes without a stave (`telescope_event`);
  `wtracker wlab convert RAW... --outdir DIR` writes them in the DetectorEvent format (one stave, stave 0, chip_id =
  the plane number, no EPICS frame, no `MyTreeMeta`) into `DIR`, read with `RUN.detevtlib = "20251209"`. As for ELI,
  make `DIR` a campaign folder below `data/` and point the catalog there.
- **New runs:** copy the raw files into the campaign's folder, then `wtracker runs add JOB --new` (or the Runs panel
  of `wtracker web`) adds them to the job and its catalog.
- **A job writes only below `<output_root>/<job>/`.** It looks for the noise scan and the bad-trigger list in its
  own run folders first, then in those of the jobs in its `inputs_from`
  ([Where inputs are found](docs/flow.md#where-inputs-are-found)), so they are made once per run.
- **To move or copy everything** (another machine, another folder): take `WData/` along, keeping the file times
  (`cp -Rp`, `rsync -a`), and set the two paths in `local.toml`. The outputs record absolute paths only as
  information, and `wtracker web` tells what is out of date from the file times, so nothing has to be redone.

## Commands

| command | what | was |
|---|---|---|
| `wtracker e320 beam-quality JOB` | E320: the bad-trigger list from the beam-line PVs | `trigger_analyzer_new.py` |
| `wtracker e320 bpms JOB` | E320: the BPM positions | `bpms_analyzer.py` |
| `wtracker eli sync RAW... --outdir DIR` | ELI-NP: synchronise the trigger counters of the two staves | `stave_trigger_sync.py` |
| `wtracker wlab convert RAW... --outdir DIR` | WLAB: rewrite the lab DAQ files in the DetectorEvent format | (new) |
| `wtracker noise JOB` | the noise scan (the noisy-pixel mask) | `noise_analyzer.py` |
| `wtracker reco JOB` | pixels, clusters, seeds, track fits | `multiproc_analyzer.py` |
| `wtracker summary JOB` | a quick look at the reconstruction histograms | `postproc_analyzer.py` |
| `wtracker analyze JOB` | track selection, analysis plots, the track list | `pickle_analyzer.py` |
| `wtracker runs add JOB --new` | add the new raw files to the job and its catalog (also in `wtracker web`) | (editing configs by hand) |
| `wtracker combine JOB` | several runs together, with the `[CUTS]` applied again (narrower with `--set`), and their plots | `alignment_fitter_multirun.py -pltonly 1` |
| `wtracker align chips JOB` | the per-chip alignment fit, any number of runs | `alignment_fitter_multirun.py` |
| `wtracker align staves JOB` | the stave-to-stave alignment (two staves: ELI-NP) | `stave_alignment_fitter.py` |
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
  facilities.toml  the facilities and what the code does differently for each (beam line, page layout, ...)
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
