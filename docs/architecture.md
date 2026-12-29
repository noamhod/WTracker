# Architecture

The design of the package. Everything below is implemented (December 2026); the order of the port and its tests are in
[dev/porting_status.md](dev/porting_status.md). For running the chain see [quick_operation.md](quick_operation.md),
for the steps and their files [flow.md](flow.md).

## Principles

- **No global state.** The old `Config()` singleton becomes a `Config` object that is passed explicitly, also to
  the worker processes.
- **One definition per thing.** Each key is defined once, in the schema. Each geometry transform, cluster error
  and χ² definition is written once, in the library; scripts never re-implement them. (In the old code, a χ² computed
  with different errors in different scripts was a real source of bugs: see `check_track_errors`.)
- **Small objects with one job each**, composed by a pipeline. The scripts become thin commands.
- **Outputs are never written next to the input data.** Everything goes below
  `<output_root>/<job>/run_<N>/...`; the old `make_run_dirs`, which copied the input into the data tree, is gone.
- **Every port is regression-tested against the old code** on reference runs, before the old behaviour is changed on
  purpose.

## Package layout

```
src/wtracker/
  config/          schema, TOML layers, run catalogs, jobs, the facilities table (facilities.py), legacy import,
                   reference docs
  settings.py      data_root / output_root (default: WTracker_data/ next to the repo)
  cli.py           the `wtracker` command: thin wrappers around the modules below
  geometry.py      chip <-> lab transforms, stave moves, alignment, chip bounds, track points, residuals
  objects.py       Hit, Cls, TrackSeed, Track, Event, ... (same names as the old classes)
  plotting.py      the global ROOT style and the detector canvases
  io/              run names, ROOT + DetectorEvent loading, raw files, the event store (reads the old pickles),
                   input and output paths (with the inputs_from lookup)
  fitting/         material model, scattering covariance, SVD / chi2 / MLE line fits, leave-one-out residuals,
                   cluster errors and the seed fit (track_fit.py), the Kalman filter (kalman.py)
  reco/            pixels and noise mask, clustering, the 4D Hough seeder, selections, histograms, the per-event
                   pipeline, the run driver with its worker processes, the noise scan
  analysis/        the event loop of the analysis, booking, pages, counters, the Kalman pages, the summary, combine
                   (several runs with the CUTS applied again: the input and the pages of the alignment fits)
  alignment/       per-chip fitter (any number of runs), stave fitter, weak-mode priors, closed-form refits, adopt
  display/         event displays (plotly pages), the page to browse them, GIFs, the display server
  sim/             the fast MC generator
  facilities/
    e320/          beam quality (bad-trigger list), BPMs
    eli/           stave trigger synchronisation
    wlab/          the lab DAQ files (telescope_event) -> DetectorEvent
  web/             the configuration editor (stdlib server, one HTML page); the logo and tab icon (logo.svg,
                   favicon.png, made by tools/make_logo.py; branding.py puts them into every page)
studies/           the studies done with the old code, as sources (ported when next used)
legacy/            old scripts replaced by commands, kept for reference
```

## Commands

The command names replace the scripts. Every command takes a job and the runs (`--run N`, repeated; default: the
job's runs); that replaces the comment/uncomment workflow and `submit_multirun.py`.

| old script | new command |
|---|---|
| `noise_analyzer.py` | `wtracker noise JOB` |
| `trigger_analyzer_new.py`, `bpms_analyzer.py` (E320) | `wtracker e320 beam-quality JOB`, `wtracker e320 bpms JOB` |
| `stave_trigger_sync.py` (ELI) | `wtracker eli sync RAW... --outdir DIR` |
| `multiproc_analyzer.py` | `wtracker reco JOB [--workers K]` |
| `pickle_analyzer.py` | `wtracker analyze JOB` |
| `postproc_analyzer.py` | `wtracker summary JOB` |
| `alignment_fitter_multirun.py` | `wtracker combine JOB` (the plots), `wtracker align chips JOB` (the fit), then `wtracker align adopt` |
| `stave_alignment_fitter.py` | `wtracker align staves JOB`, then `wtracker align adopt` |
| `mc_generator.py` | `wtracker mc GEN.json --job JOB` |
| `evtdisp_gif.py`, `serve_displays.py` | `wtracker displays gif / serve` |
| `submit_multirun.py` | not needed: `--run` on every command |
| `dashboard.py` | `wtracker web` |

The alignment commands write a **new** alignment layer into their output folder, and `align adopt` installs it,
either as the job's next alignment iteration (`--in-place`: `config/alignment/<job>/iter<N>.toml`, the job file
backed up and pointed at it) or as a new layer and a new job (`--as NEW`); an existing alignment file is never
edited, so each result stays reproducible.

## Data flow

```
raw tree (EUDAQ)  ->  pixels (noise mask)  ->  clusters  ->  Hough seeds  ->  χ² fit  ->  [Kalman]  ->  selections
                                                                                       |
                                                               event store (per run, in the output tree)
                                                                                       |
                                    histograms, displays, summaries   <-  analyze   <-+->  alignment fits -> new alignment file
```

E320 runs also pass the beam-quality selection (toroids, PMTs, radiation monitor, BPMs) before the
reconstruction. ELI runs need the two staves' events merged on their trigger counter first.

## Kalman filter

`FIT.fit_kalman = 1` refits every track after the main fit (`fitting/kalman.py`):
- **State:** position and slope, for x and y separately (they are independent without a field).
- **Propagation:** straight lines between scatterers; no momentum is needed for propagation.
- **Process noise:** the slope variance of each scatterer of the material model used by the MLE fit (per hit, or
  layer by layer with `fit_material_layers`), at the assumed momentum `fit_kalman_pMeV` (default
  `fit_theta2_pMeV`). The momentum is not measured: it enters only through the scattering, as in the MLE fit.
- **Filter and smoother:** information form, forward and backward from a flat prior; the two-filter smoother gives
  the state at every plane, and leaving the hit out of both gives its unbiased residual directly.
- **Validation:** `tests/unit/test_kalman.py` checks it against the closed-form generalized least-squares fit (track
  parameters, covariance, chi2), the MLE fit with a fixed scattering term, and the leave-one-out residuals, with
  both material models. On 9124 E320 tracks it agrees with the MLE fit to 0.009 standard deviations and is 7 times
  faster.

## Web configuration

`wtracker web` serves a local page (127.0.0.1 only, with a per-session token) that reads and writes the same TOML
files: the jobs and runs, the resolved configuration with the source of every value, editing with the schema's type,
choices and documentation, a check of every change against all the job's runs before saving, and "save as a new
job". It writes only job files; the alignment constants come from `align adopt` and the per-run keys from the
catalogs. Its "run" buttons start the commands of a job's chain (`web/runner.py`): the page names the job, the run and
the step, the server builds the command itself, and runs it without a shell in its own process group. The text files stay the source of truth, so git diffs remain readable.
