# Porting status

The source is the old code (`legacy_root` in `local.toml`), which is never modified. Read this file first when resuming the work.

## Milestones

| # | milestone | status |
|---|---|---|
| 1 | Package skeleton, configuration system, legacy config import, curated configs, docs | **done** (20 Dec 2026) |
| 2 | Library core: geometry, raw reader, pixels/noise, clusters, Hough seeding, fits, tracks, selections | **reconstruction core done** (20 Dec 2026); `counters`, `bremss`, `fast_alignment` move with milestones 4, 5, 7 |
| 3 | `wtracker reco` (replaces `multiproc_analyzer.py`) + regression tests on reference runs | **done** (20 Dec 2026); event displays added in milestone 4 |
| 4 | `wtracker analyze` / `summary` / `noise` (replace `pickle_analyzer.py` / `postproc_analyzer.py` / `noise_analyzer.py`), event displays and their tools | **done** (21 Dec 2026) |
| 5 | Alignment: `align chips` (multi-run fitter), `align staves`, writing new alignment files | **done** (21 Dec 2026) |
| 6 | Facility tools: E320 beam quality, BPMs, PV import; ELI stave sync | **done** (21 Dec 2026); the PV import is a 2025 study (milestone 7) |
| 7 | MC generator; old generators; studies and legacy scripts moved and adapted | **done** (21 Dec 2026): the MC generator ported (milestone 6); the studies and legacy scripts moved as sources (`studies/`, `legacy/`), still on the old library, ported when next used |
| 8 | Kalman-filter fit option | **done** (21 Dec 2026): `FIT.fit_kalman`, off by default |
| 9 | Web configuration editor (from `scripts/dashboard.py`) | **done** (21 Dec 2026): `wtracker web` |
| 10 | Flow guides for E320 and ELI | **done** (21 Dec 2026): `docs/quick_operation.md` (the commands), `docs/flow.md` (the steps and their files) |

## Milestone 1: what exists

- `src/wtracker/config/`
  - `schema.py`: 238 keys with type, layer, default and description.
  - `values.py`: type checking and conversion.
  - `toml_io.py`: reading, and a writer that adds comments.
  - `resolve.py`: the derived map, a faithful port of the old `Config.set` and `check_inputs`.
  - `job.py`: jobs, catalogs, merging, the `Config` object.
  - `legacy.py`: reads the old `.txt` files with the old getters, expands run blocks exactly as `submit_multirun.py`
    does, and imports into layers, catalog and job.
  - `docs.py`: the generated reference.
- `src/wtracker/cli.py`: `config import-legacy | show | validate | docs`, `runs list`.
- `config/`: 33 curated jobs imported from the old `conf/` by `tools/import_legacy_configs.py`:
  - 10 setups, 7 shared profiles, 15 alignment files, 33 catalogs;
  - re-running the tool reproduces them; delete `config/` first if the old configs changed.
- Tests (after milestone 3): 1525 pass in about 8 min; without the raw-file and reconstruction comparisons
  (`-m "not slow"`) 1514 in about 20 s.
  - `tests/unit/`: 44 tests.
  - `tests/legacy/test_config_equivalence.py`: every run of every old config (217 files, 1262 cases: `conf/`,
    `dkstudy/conf/`, the notes' analysis configs) gives exactly the old `tracker_lib/config.py` map, or both
    loaders reject it.
  - `tests/legacy/test_curated_configs.py`: every run (178) of every curated job gives exactly the old map.
  - Checked that the equivalence test catches a 1e-15 relative change in one derived value.

### Old configs that predate some keys (imported with those keys filled)

These seven configs lack keys the code now requires, so the old code stops on them:
- `..._Feb2025.txt`, `..._Mar2026.txt`, `..._Mar2026_noalignment.txt` and `..._Mar312026.txt` lack 24 keys;
- `..._Nov2025.txt` lacks 26;
- `..._Jun222026_noalignment.txt` lacks 6;
- `..._Jun242026_noalignment.txt` lacks 5.

With the user's approval (20 Dec 2026), they were imported with the missing keys filled. Each job lists the keys in
`filled_keys` and the source of the values in `filled_from`. The test reads the original file with the same keys
added, as the old code would.

- **Nov2025** follows the nearest newer config by date, as the user asked. That is Mar2026: run 847, after
  Nov2025's 729; the file dates cannot order them, since every config was copied on 3 Dec 2026.
  - It takes Mar2026's values: `cut_theta2 = 1` with `cut_theta2_max = 1e-8` (the θ² cut is ON, as in
    Mar2026), and for the other 24 keys Mar2026's own fill (below).
  - Its single-number `cut_RoI_btrfly_xcenter/ycenter` (330, 84) are rewritten in the newer per-chip format, with
    the same value on every chip, which is what the old single-number reader (`getF`, still commented in
    `config.py`) did. See `upgraded_keys` and `legacy.upgrade_old_formats`.
- **The other six** take the values that reproduce the behaviour before each key existed
  (`wtracker.config.legacy.PRE_KEY_VALUES`), checked against the history of the old code:

| key | value | evidence |
|---|---|---|
| `hists_light` | 0 | the light mode (TH1F/TH2F, large histograms not written) is an opt-in reduction |
| `seed_min_layerpairs` | 0 | 0 = all layer pairs, which `hough_seeder.py_OK_23122025` always required |
| `seed_maxcls_per_layer` | 0 | 0 = no per-layer cluster cap; no seeder version had a hard-coded cap |
| `fit_fixtheta2` | 0 | θ² was a free fit parameter (`mle_fit.py_15022026`) |
| `fit_theta2_pMeV` | 2500 | the starting guess of the free θ² was hard-coded as `p_MeV=2.5e3`; it is still the starting guess |
| `cut_antidk_algn`, `cut_theta2` | 0 | the cuts did not exist |
| `[BEAMQUALITY]` | every window off | read only by `trigger_analyzer_new.py`, never by the reco. Before it, `trigger_analyzer.py` had thresholds only for runs 502, 503 and 510. The user's own later Feb2025 configs set all windows off for run 502. (22 Dec 2026: the curated catalogs of runs 502 and 503 now carry the hard-coded thresholds instead; see "Beam quality" below.) |

`test_curated_configs.py` compares these jobs with the old code reading the original file plus the same keys.

### Old configs not imported into `config/`

| old config | reason |
|---|---|
| `..._Jun102026_antidkalignment.txt` | `fit_fixtheta2 = 1` together with a `cut_theta2` cut, which the input check rejects |

### Notes on the old configs

- The "noalignment" configs `Mar2026_noalignment`, `Jun222026_noalignment` and `Jun242026_noalignment` (and
  `Mar312026`) carry the same NON-zero chip constants (up to 69 µm and 2 mrad), now in
  `config/alignment/e320_mar2026_noalignment.toml`. The import keeps them as they are.

### Decisions made in milestone 1

- Layers: setup (geometry, material description, DetectorEvent version), profile (method: noise, seeding, fit,
  cuts, beam-quality windows, plots, and the `fit_material_layers` switch), alignment (constants, alignment-fit
  settings), run (only `inputfile`, `first2process`, `nmax2process`).
- Priority: layers < catalog-wide overrides < run overrides < job tables < `--set`. Maps are replaced whole.
- Shared profiles: a job's differences from its campaign profile go into the job file, except keys that some of its
  runs also override. Those go into the catalog-wide overrides, so the run's own value still wins.
- `RUN.facility` is explicit (setup layer). The old code inferred it from the input-file name, and E320 won when
  both names matched. The import infers it the same way.
- The old key `saveprimitive` is imported as both `saveprimitive_pixels` and `saveprimitive_clusters`.
- `ALIGNMENT.global_corr_dz` (a stray in 75 old files that no code reads) is dropped with a note.
- A block left uncommented by hand is re-commented before import. Live lines that the block redefines are
  commented, so the block wins. A live `[BEAMQUALITY]` section that the block brings again is replaced by the
  block's. Without such duplicates this is exactly what `submit_multirun.py` produced.

## Milestone 2: the library core

Every module below gives results identical to the old code (exact equality of every float, not a tolerance), checked
by a legacy test that runs both on the same input:

| module | old code | legacy test | what is compared |
|---|---|---|---|
| `geometry.py` | `utils.py` transforms, chip bounds, overlaps, track points, global alignment, residuals | `test_geometry.py` | 4 jobs (ELI cosmics with stave move and chip tilts, ELI beam, E320 data, E320 MC), random points and lines |
| `objects.py` | `objects.py` | `test_eventstore.py`, `test_reco_input.py` | every slot of Hit and Cls; the old pickles load into the new classes with every attribute equal |
| `io/runs.py` | `utils.format_run_number`, `get_run_from_file`, timestamps | `test_runs_and_matrix.py` | run folder names for E320 and ELI, run numbers from file names |
| `io/rootenv.py`, `io/raw.py` | the library loading and the tree reading of `multiproc_analyzer.py` | `test_reco_input.py` | the DetectorEvent library is loaded by absolute path (no `LD_LIBRARY_PATH`); one version per process |
| `io/eventstore.py` | `utils.read_pickle_stream`, `is_event_stream_pkl` | `test_eventstore.py` | Run943, MC Run1 and ELI Run53 pickles |
| `reco/pixels.py` | `Pixels.py`, `noise.py`, `errors.py` | `test_reco_input.py`, `test_runs_and_matrix.py` | pixels, DAQ errors, accelerator data, good pixels, noise threshold and mask; the pixel-matrix bin numbers against `TH2::FindBin` |
| `reco/clustering.py` | `Clusters.BFS_GetAllClusters` | `test_reco_input.py` | every cluster attribute |
| `reco/seeding.py` | `hough_seeder.py`, `lookup_table.py` | `test_reco_input.py` | seeds, tunnels, cell counts, Hough coordinates, per-tunnel seed counts |
| `fitting/` | `svd_fit.py`, `chi2_fit.py`, `mle_fit.py`, `candidate.py`, `utils.clserr_*`, `check_track_errors` | `test_fitting.py`, `test_reco_input.py` | all three fit methods, the material-layer model, θ² fixed or free, with and without the vertex; leave-one-out residuals |
| `reco/selections.py` | `selections.py` | `test_selections.py` | every cut switched on and off, both frames of the acceptance cut, the track-list rules |

The raw-file tests (`test_reco_input.py`) run the whole chain (pixels, clusters, seeds, fits) on: ELI cosmics Run53
(3000 entries with the noise mask of Run55, and 40 entries with clusters on all three layers), ELI beam Run1270 shot 10,
E320 Run943 (20 entries) and the E320 MC Run1 (50 entries). In total about 480,000 pixels, 157,000 clusters,
1,170 seeds and 1,020 seed fits, all identical. Each case runs in its own process, because only one DetectorEvent
version can be loaded per process.

### Quirks of the old code kept on purpose (results stay identical; change only on a decision)

| where | quirk |
|---|---|
| `fitting/lines.py: svd_chi2` (`fit_method = SVD`) | the y residual is divided by `ex`, not `ey` |
| `fitting/lines.py: chi2_cross` (`fit_method = CHI2`) | the distance is taken with a cross product, which pairs the y residual with `ex` and the x residual with `ey` (the MLE fit's χ² was corrected on 9 Dec; this one was not) |
| `fitting/track_fit.py` | the stored "centroid" of the CHI2 and MLE fits is the line at half the world z *length*, not at the middle of the world z range (the same when the range starts at 0) |
| `reco/pixels.py` | the "active staves" count (only used for the `h_nStaves` histogram) counts processed chips |
| `io/runs.py` | ELI run folders have 9 digits below run 1000 and 10 from 1000 on, as on disk |

### Not ported (broken or unused in the old code)

`Clusters.Pacman_*` (calls an undefined function), `Clusters.DFS_*` (calls `Cls` with wrong arguments),
`noise.isNoise` (uses an undefined name), `objects.MCparticle`, `lookup_table.find_alignment_bounds`,
`candidate.Candidate_SVDtoChi2` (fills the errors with the points), `selections.tilted_butterfly_PixLevel_cut` (scalar
RoI centres, which the per-chip maps replaced). None of them is called anywhere.

### Fixed in the port (only failure paths)

- `mle_fit.fit_line_3d_mle` referenced an undefined name when Minuit returned no covariance; the port returns zeros,
  as intended.
- `sys.exit`/`quit()` in library code are exceptions now (`WTrackerError`, `GeometryError`), so a command can report
  them.

- The DetectorEvent dictionaries are in `DetectorEvent/<version>/` (sources in git; the built libraries are copied
  from the old code for now and ignored by git; `tools/build_detector_event.sh` rebuilds them).

## Milestone 3: `wtracker reco`

`wtracker reco JOB --run N [--run M ...] [--set SECTION.key=value] [--workers K] [--first F] [--nmax N]` replaces
`multiproc_analyzer.py -conf FILE`. The run is chosen on the command line, so no run block has to be uncommented.

| module | old code | what it does |
|---|---|---|
| `reco/histograms.py` | `hists.py` (the reconstruction part) | `RecoHistograms(cfg, geo)`: the same names, titles, binnings and booking order; the fills; the merge, the mean-cluster-size maps and the file with one directory per chip |
| `reco/pipeline.py` | the worker loop of `multiproc_analyzer.py` | `Reconstruction(cfg, geo, mask, bad triggers).process(i, entry, meta) -> Event`: header, bad triggers, DAQ errors, pixels, mask, clusters, seeds, fits, selections, cut flow, histograms |
| `reco/run.py` | the main part of `multiproc_analyzer.py` | the entry ranges (`numpy.array_split`, as before), one forked worker per range, the event file per worker, the merged histogram file, the config pickle (+ a JSON copy with the source of every value) |
| `io/paths.py` | `utils.make_run_dirs` | the raw file (the catalog path, else `runs/run_<N>/`); the output folder `<output_root>/<job>/run_<N>/` with the old file names |
| `reco/pixels.py: load_noise_mask` | `noise.GetNoiseMask` | the mask from a noise-scan file |

Outputs go to `<output_root>/<job>/run_<N>/` (default `output_root`: `WTracker_data/` next to the repo). The raw
file is read in place and never copied (the old code copied it into the run folder first). The noise scan and
the bad-trigger list are taken from the run's output folder, or else read from where the old code put them
(`<raw dir>/run_<N>/`), until the noise and beam-quality steps are ported (milestones 4 and 6).

### Regression test (`tests/legacy/test_pipeline_vs_old.py`, driver `reco_compare.py`; the analysis is added in milestone 4)

Each case runs the OLD `multiproc_analyzer.py` in a subprocess on a copy of the old layout in a temporary folder (the
raw file is a symlink there, so every old output lands in the temporary folder; the destination of the old code's
`cp -f` is never a symlink), then `wtracker reco` on the same input with the same two workers, and requires:
- every histogram identical: type, title, axes and labels, every cell including under/overflow, the Sumw2 array,
  the entries and the statistics;
- every attribute of every stored event identical, file by file (two event files: the split and the merge are
  compared too);
- the configuration pickle identical, except three keys the new map derives (`facility`, `isE320`, `isELI`).

| case | entries | events | tracks | histograms (with entries) |
|---|---|---|---|---|
| E320 Run943, bad triggers | 100-139 | 40 | 526 | 429 (255) |
| E320 Run940 (dark current; butterfly cut on) | 0-59 | 60 | 66 | 429 (265) |
| ELI beam run 1270, merged | all | 78 | 1326 | 495 (254) |
| ELI beam run 1270 shot 10 | all | 1 | 1 | 495 (202) |
| ELI cosmics Run53, with the noise mask | 5000-7999 | 3000 | 2 | 879 (386) |
| E320 MC Run1 | 0-29 | 30 | 352 | 460 (286) |

Checked that the test catches a 1e-10 relative change in one histogram weight and one extra tunnel in one event.
The reconstruction is as fast as the old one, or faster where the old code copied a large raw file first.
`tests/unit/test_reco_run.py` covers what the data cannot: the entry ranges, the paths, and a synthetic event with a
DAQ error (no event in Run943, Run940, or the first 200,000 entries of Run53 has one).

### Fixed in the port (failure paths of the old reconstruction)

- An event with a DAQ error raised an `AttributeError` (`errs.ERRORS` on a dict): the worker died and its whole
  range was lost, histograms included. The port counts the error and goes on, as intended.
- `h_MLE_theta2` was filled with `None` for the SVD and CHI2 fits, which raises a `TypeError`: the old code could
  not reconstruct with `fit_method = SVD` or `CHI2` at all (the Nov2025 profile uses SVD). The port fills it only
  when there is a θ².
- With `doVtx = 1` the vertex residuals were filled with one argument too many (a `TypeError`).
- The meta tree: as before, the run number falls back to the file name when `MyTreeMeta` cannot be read (or is
  missing, as in the simulated files).

### The pixel lists are dropped from the event files with `saveprimitive_pixels = 0` (21 Dec 2026, user's decision)

Each stored cluster used to keep the list of its pixels whatever `saveprimitive_pixels` said, and those lists were
most of the size of the event files. Now `Reconstruction.process` empties them (`Event.drop_cluster_pixels`) unless
`RUN.saveprimitive_pixels = true`; a cluster keeps its size (`n`, `nx`, `ny`), position and errors, which is all the
later steps use. There is no separate switch. Only `wtracker analyze --eudaq` needs the pixels, and it refuses to run
without them. The event files of the test cases are 31% (Run943), 41% (MC) and 46% (ELI merged) smaller; the
cosmics files hardly change (few tracks). The regression test compares the old events after dropping their pixel
lists (and checks they had them); the MC case with `pixels` compares the lists too.

### Not ported

- The per-event printout is behind `-v`.

## Milestone 4: analysis, summary, noise scan, event displays

| command | module | old code |
|---|---|---|
| `wtracker analyze JOB --run N [--no-waves] [--eudaq] [--toys]` | `analysis/run.py` (driver, `EventAnalysis`), `analysis/events.py` (the event loop), `analysis/booking.py`, `analysis/pages.py` (the PDF pages), `analysis/helpers.py`, `analysis/counters.py` | `pickle_analyzer.py`, `counters.py` |
| `wtracker summary JOB --run N` | `analysis/summary.py` | `postproc_analyzer.py` |
| `wtracker noise JOB --run N [--nmax N] [--force]` | `reco/noise.py` | `noise_analyzer.py` |
| (reco with `plot_online_evtdisp`, analyze with `plot_offline_evtdisp`) | `display/event.py` | `evtdisp.py` |
| `wtracker displays gif EVENT.html` | `display/gif.py` (needs `pip install -e '.[gif]'`: kaleido) | `evtdisp_gif.py` |
| `wtracker displays serve DIR` or `JOB --run N` | `display/serve.py` | `serve_displays.py` |

`analysis/events.py`, `booking.py` and `pages.py` were generated from the old script's text by a one-off
transformation (the old calls replaced by the new API, the loop variables that carry over between events turned into
attributes, `continue` into `return`) and are maintained by hand from now on. They keep the old code's style, so a
side-by-side reading with `pickle_analyzer.py` stays easy; `pages.py` (1900 lines) is to be split by subject later,
under the regression test.

Outputs, in the run folder: `<stem>_allplots.pdf/.root`, `<stem>_alltrks.pkl`, `<stem>_multiplicities_vs_triggers.pdf/.png`,
`<stem>_multiprocess_histograms_postprocessplots.pdf/.root`, `<stem>_noise.root`, `event_displays/` (old names:
`Run943_<trigger>.pdf/.html` from the reco, `Run943_offline_<trigger>.pdf/.html` from the analysis).

### Regression test

`tests/legacy/test_pipeline_vs_old.py` now runs, after the reconstruction comparison of every case, the OLD
`pickle_analyzer.py` and `postproc_analyzer.py` on the old reconstruction output and `wtracker analyze`/`summary` on
the new one, and requires identical `<stem>_allplots.root` (every histogram and graph), `<stem>_alltrks.pkl` (every
record, the track objects included) and `<stem>_multiprocess_histograms_postprocessplots.root`:

| case | analysis histograms and graphs (with entries) | track records | summary histograms |
|---|---|---|---|
| E320 Run943 | 415 (386) | 216 | 86 |
| E320 Run940, with the online and offline event displays | 415 (380) | 26 | 86 |
| ELI beam run 1270, merged | 463 (407) | 253 | 99 |
| ELI beam run 1270 shot 10, with the event displays | 463 (269) | 1 | 99 |
| ELI cosmics Run53 (entries 5000-7999) | 655 (453) | 2 | 181 |
| ELI cosmics Run53, noise scan of entries 0-5000 by both codes, then reco and analysis with it | | | |
| E320 MC Run1 | 446 (429) | 218 | |
| E320 MC Run1, pixels kept, with the wave histograms and the EUDAQ tree | 446 (443) | 218 | |

With `displays`, the online and offline event displays are drawn by both codes and the lists of PDF/HTML files must
be the same (the drawings are not compared). With `eudaq`, every pixel of every entry of the EUDAQ tree is compared.
With `noisescan`, both noise files must be identical (20 histograms for the 10 ELI chips). The old
`pickle_analyzer.py` imports `line_profiler` without using it: the test gives it a stand-in
(`tests/legacy/stubs/line_profiler.py`). Checked that a 3e-7 relative change in the momentum formula is caught.

### Changes from the old scripts

- The EUDAQ tree (`--eudaq`) is written into the run folder, not into the current directory.
- `summary` shows every chip; the old script drew 2x2 canvases, so only the first four chips (of 5 at E320, 10 at
  ELI) were on the pages. The ROOT file is unchanged.
- `noise` refuses to overwrite an existing noise file unless given `--force` (the old script asked on the terminal).
- The facility tests on the input-file path (`"ELI" in inputfile`) use `RUN.facility` (`isE320`, `isELI`).

### Not ported

- `pickle_analyzer.py -mult 1` and `postproc_analyzer.py -mult 1` (one analysis of several runs together): they could
  not have worked. `utils.make_multirun_dir` returns the merged histogram file as the input name, so the analysis
  then opened `<combined dir>/config_used/tree_multiprocess_histograms_config.pkl` and
  `tree_multiprocess_histograms_multiprocess_histograms.root`, which do not exist; the bad triggers of only one run
  would have been applied to all. A working version (e.g. for the cosmics runs, which have few tracks each) is a
  new feature: to be decided.

## Milestone 5: alignment

| module | content | old |
|---|---|---|
| `alignment/fast.py` | `TrackBatch`: the closed-form refits of many tracks at once, for the MLE cost | `tracker_lib/fast_alignment.py` |
| `alignment/chips_fit.py` | the parameter blocks of `axes2align`, Migrad with restarts (MLE) and Powell + Hesse (CHI2), the weak-mode priors | `alignment_fitter_multirun.py` (fit part) |
| `alignment/chips_booking.py`, `chips_pages.py` | the histograms and the PDF pages (generated from the old text, maintained by hand) | `alignment_fitter_multirun.py` lines 784-942, 1085-1545 |
| `alignment/chips.py` | `ChipAlignment`: track collection, the alignment selections, the fit, composing the constants, the new layer | `alignment_fitter_multirun.py` (driver) |
| `alignment/staves.py` | `StaveAlignment`: the rigid move of one stave from the cross-stave tracks (Gauss-Newton, trimmed refit, per-run fits, closure) | `scripts/stave_alignment_fitter.py` |
| `alignment/adopt.py` | `wtracker align adopt`: installs a fitted layer as `config/alignment/<name>.toml` plus a job that uses it | new |
| `plotting.py` | the global ROOT style and the detector canvases shared by the analysis and the alignment | the copies at the top of each old script |

Commands: `wtracker align chips JOB [--run N ...] [--ref ALPIDE_k] [--tracks-per-run N]` (the old `-pltonly` is
`wtracker combine`, see below),
`wtracker align staves JOB [--run N ...] [--stave 1]`, `wtracker align adopt LAYER JOB --as NAME`.
Outputs: `<output_root>/<job>/alignment/<name>[_ref<chips>|_refnone]/<stem>{.pdf,.root,_tracks.pkl,_alignment.toml,_result.json}`
and `<output_root>/<job>/alignment/<name>_stave<N>/<name>_stave<N>{.pdf,.root,.pkl,_alignment.toml,_config_lines.txt}`.

### Regression test

`tests/legacy/test_alignment_vs_old.py` (driver `align_compare.py`) runs the OLD fitter (a copy of
`alignment_fitter_multirun.py` with its `runs = [...]` line replaced, or `stave_alignment_fitter.py`) and the new
command on the same `alltrks.pkl` of the old analysis, in an old-layout folder with empty stand-ins for the raw files.
It requires identical histograms (every bin), identical selected-track lists, and identical fit output lines
(`this iteration only:`, `misalignment = `, `nll:`, `chi2:`, `Parameters:`, `Errors:`); for the staves, the selection
counters, the increment and the config lines.

| case | histograms (filled) | tracks | result |
|---|---|---|---|
| E320 Run943, `e320_jun2026_alignmentX` (removed 22 Dec 2026), reference ALPIDE_0 | 307 (273) | 1303 of 6994 (butterfly and strip cuts applied) | constants identical |
| E320 Run943, plots only, 300 tracks per run | 307 (269) | 300 | identical |
| ELI cosmics 53+55, `xyzthetatiltxtilty`, reference ALPIDE_4, 1500 tracks per run | 592 (562) | 2568 | constants identical (9.6 min) |
| ELI cosmics 53, single-stave tracks of stave 1, reference ALPIDE_9 | 592 (288) | 263 | constants identical |
| ELI beam 1270+1271, merged, reference ALPIDE_4 | 364 (346) | 657 | constants identical |
| ELI cosmics 53+56, `align staves` (stave 1 moves) | 276 (276) | 1088 cross-stave, 1327 single-stave | increment identical |

`tests/unit/test_alignment.py` checks the parameter blocks, the stave-move composition, the tilt, `TrackBatch`
against a direct whitened least-squares fit, the butterfly cut and `adopt`.

### Changes from the old scripts

- The per-run butterfly, strip and spot regions of the alignment selection were dicts inside the old fitter. They are
  now `COMBINE.combine_butterfly`, `combine_butterfly_center`, `combine_strip`, `combine_spot` (until 21 Dec:
  `ALIGNMENT.algn_*`), set per run in the catalogs
  (E320 runs 943-958 and 502/503); absent = the cut is off. The ELI strips of width 10000 mm (no cut) were dropped.
- Output names: `<job>/alignment/<name>[_ref...]/` instead of the old file names with `-cuts` in them; the new
  constants are written as a TOML layer with full precision (the old script printed a config line with 3 significant
  digits) plus `_result.json`.
- `wtracker align adopt` replaces the hand-edited config file of each iteration.
- The Gaussian fits of the residual widths no longer print the ROOT fit output.
- The stave fitter's selection counters have the new names (`alignment selections`, `butterfly`, `strip`, `spot`).
- `wtracker analyze` and `summary` now set the global ROOT style of the old scripts (palette, margins, no stat box),
  which the milestone-4 port had left out; only the drawings changed, not the histograms.

## Milestone 6: facility tools (and the MC generator)

| command | module | old |
|---|---|---|
| `wtracker e320 beam-quality JOB --run N` | `facilities/e320/beam_quality.py` | `scripts/trigger_analyzer_new.py` |
| `wtracker e320 bpms JOB --run N` | `facilities/e320/bpms.py` | `scripts/bpms_analyzer.py` |
| `wtracker eli sync RAW... --outdir DIR` | `facilities/eli/stave_sync.py` | `scripts/stave_trigger_sync.py` |
| `wtracker mc GEN.json --job JOB` | `sim/generator.py`; the generator configurations in `config/mc/` | `scripts/mc_generator.py`, `conf/mc/` |

The beam-quality step writes `beam_quality/<stem>_BadTriggers.pkl` into the run folder of the job, where `reco` and
`analyze` read it. A job may name other jobs in `[job] inputs_from`: their run folders are searched for the noise scan
and the bad-trigger list when the job has none of its own. `align adopt` sets it, so the jobs of later alignment
iterations use the noise scans and bad-trigger lists made once for the first job.

The MC generator is the old script's body inside one function (`generate`), so the random numbers are drawn in the
same order. Its output goes to `<output_root>/mc/...` unless `--out` is given (the default `data_root` of this
machine is the old code's folder, which is never written to).

### Regression test

`tests/legacy/test_facilities_vs_old.py` (driver `facility_compare.py`), each case in its own process:

| case | compared | result |
|---|---|---|
| beam quality, E320 Run943, all 8114 entries | the bad-trigger list (numbers and order), 65 graphs and histograms | identical; 945 removed |
| beam quality, Run943 entries 2000-3999, `--maxocc 300 --hits` | the same, with the occupancy maps | identical; 1933 removed |
| BPMs, E320 Run502 (2025 file format), with its bad-trigger list | 3 histograms | identical |
| stave sync, slice of ELI Run54 around a counter slip | the summary, every field of every event, frame, chip and pixel, the meta tree | identical; 1 slip |
| stave sync, slice of Run55 around a DAQ restart after a 4-day stop | the same | identical |
| stave sync, slice of Run53 already in sync (only the stale event-level fields corrected) | the same | identical |
| MC: smoke test (60 events), misaligned with background (40), two-source (40) | every event, pixel, PV and truth branch; the tagged output path | identical |

The slices are cut from the real runs by the test (60k entries), so the sync cases take seconds.
`tests/unit/test_facilities.py` checks the thresholds, the cut order and the neighbour removal on made-up PVs,
and the slip step function and offset measurement of the sync.

### Changes from the old scripts

- Beam quality: the chips come from the configuration (`stvchp2det`), not from a list of five E320 chip ids; the log
  gives the first failed cut per trigger once (the old one repeated the message for every later check); the four
  matplotlib files are `<stem>_pvs_vs_hits_<group>.pdf` (were `_matplotloib_trigger_analysis_<group>.pdf`); a run with
  fewer entries than `--last` is an error (the old arrays were padded with zeros); the existing list is not
  overwritten without `--force`. The upper toroid-3255 threshold line is drawn at the upper threshold (the old page
  drew the lower one twice; the cut itself was right).
- The bad-trigger list of Run943 used by the old reconstruction (9 Sep, 3185 triggers) was made with other settings
  than the current `[BEAMQUALITY]` values of the job, which give 945 in both codes.
- BPMs: the 2026 files (PV map) are read too (`BPMS:LI20:<n>:X/Y/TMIT`); the old script read only the fixed fields
  of the 2025 files.
- Stave sync: the summary file name is built from the file name only (the old code replaced `.root` anywhere in the
  path).
- The old scripts' `-pvs 0/1` is `--no-pvs`; `-imin/-imax` are `--first/--last`.

## Milestone 8: the Kalman filter

`fitting/kalman.py`, `TrackFitter.kalman_track`, `analysis/kalman.py`; keys `FIT.fit_kalman` (default off) and
`FIT.fit_kalman_pMeV` (default `fit_theta2_pMeV`). With the key on, the reconstruction stores the result in
`track.kalman` (a slot left unset otherwise, so the event files without it are unchanged) and the analysis writes
`<stem>_kalman.pdf` plus the `h_kalman_*` histograms (chi2/dof with scattering, its probability and its difference
to the main fit; the pulls of the hit-excluded residuals per chip; the smoothed kinks at the inner chips). The analysis
fits the tracks itself when the event files have no Kalman result.

The filter is in information form, forward and backward from a flat prior, with a two-filter smoother. The first
version (covariance form with a large starting covariance and a Rauch-Tung-Striebel smoother) lost the slope to
rounding: its intercept matched but its slope was wrong at the 1e-3 level.

Checks: `tests/unit/test_kalman.py` (7 tests: equality with the closed-form generalized least-squares fit for three
momenta, with per-hit and layer-by-layer material; hit order; the MLE fit with a fixed scattering term; the
leave-one-out residuals and variances; the config keys). On E320 Run943 (2000 triggers, 9124 selected tracks):
largest difference to the MLE fit 0.009 standard deviations of the track parameters; 0.43 ms per track against
3.1 ms for Migrad; reconstruction time unchanged (12.6 s against 12.4 s for 100 triggers); event files 26% larger.
The pipeline regression with the key off passes unchanged.

## Milestone 9: the web configuration editor

`web/api.py` (the functions, testable without a server), `web/server.py` (stdlib `http.server`, 127.0.0.1 only, a
token per session in a request header, local Host header required), `web/index.html` (one page, no external files).
It lists the jobs, shows the resolved configuration of a job for any run of its catalog with the source of every
value, edits keys by their schema type and choices, checks the changes live, shows the chain of commands for the job,
and saves into the job (on confirmation when the job has outputs) or as a new job (with `inputs_from` the parent,
unless the change touches `[BEAMQUALITY]` or `[NOISE]`). It refuses alignment keys and per-run keys. A save is
checked against every run of the job first and rolled back if the written file does not resolve.
`tests/unit/test_web.py` (4 tests) covers the views, the errors, both saves and the server's access rules.

Also in this milestone: `Job.default_run()`; `wtracker config show` without `--run` resolves the job for its first
run (before, the catalog's overrides were missing and the E320 jobs failed on the `[BEAMQUALITY]` keys).

## Milestone 10: documentation

`docs/quick_operation.md` (the commands for E320, ELI beam and ELI cosmics, MC), `docs/flow.md` (the steps, their
inputs and outputs, the input lookup, the alignment loop, the fits), and the README, `architecture.md` and
`install.md` brought up to date. `docs/configuration.md` is regenerated with `wtracker config docs`.

## After the milestones (21 Dec 2026)

- `wtracker reco` prints the per-event line again by default, as the old `multiproc_analyzer.py` did (`-q` turns it off).
- `wtracker combine JOB` (`analysis/combine.py`): the selected tracks of several runs with the `[COMBINE]` cuts and
  the pages of `alignment_fitter_multirun.py`, without the fit; `align chips` takes its tracks and pages from it, and
  `align chips --plots-only` is gone. The regression case `plotsonly` of `test_alignment_vs_old.py` runs it.
- The alignment selection moved to `[COMBINE]`: `ALIGNMENT.chi2dofalgnrange` -> `COMBINE.combine_chi2dof` (optional:
  absent = `CUTS.cut_chi2dof`), `alignment_stave_tracks`/`alignment_stave` -> `combine_stave_tracks`/`combine_stave`,
  `algn_butterfly`/`_center`/`algn_strip`/`algn_spot` -> `combine_*`, and the new `combine_maxcls` (absent =
  `CUTS.cut_maxcls`). The map keeps the old names `chi2dofalgnrange`, `alignment_stave_tracks`, `alignment_stave`.
  The window was dropped from every config file where it repeated `cut_chi2dof` (all but `profiles/e320_mc.toml`);
  all 178 job/run maps are unchanged. A file with an old name fails with "X is now Y"; the importer of the old .txt
  configs translates the names and drops a window equal to `cut_chi2dof`.

- The web editor (21 Dec, user's requests): the job menu at the top, colour-tinted sections that open and close
  (geometry-like ones closed at first), the comment column folds to the right, the "which run" wording, a Runs panel
  (add runs: `config/runs_edit.py`, also `wtracker runs add`), and backups of every file changed in place
  (`config/backup.py`, `config/.backup/`, git-ignored) with restore.

- No mention of the old folder's name is left in the code, docs or configs: the old code is `legacy_root` in
  `local.toml` (or `WTRACKER_LEGACY_ROOT`), used by `tests/legacy`, `tools/import_legacy_configs.py` and the old
  scripts in `studies/` and `legacy/`; `imported_from` in the jobs is relative to it (`conf/config_X.txt`).
- The editor bundles the keys of a section by name prefix (`schema.key_groups`), each group folding on its own.

## Old code -> new location

Status: `-` not started, `wip`, `done` (with its legacy/regression test).

### Library (`tracker_lib/`, 5.5k lines)

| old | new | status |
|---|---|---|
| `config.py` | `wtracker/config/` | done |
| `utils.py` (geometry, transforms, cluster errors, run dirs) | `geometry.py`, `fitting/track_fit.py`, `io/runs.py`, `io/paths.py` | done |
| `objects.py` (Event, Track, Cluster, ...) | `objects.py`; old pickles load via `io/eventstore.py` | done |
| `Pixels.py`, `noise.py`, `errors.py` | `reco/pixels.py` | done |
| `Clusters.py` | `reco/clustering.py` | done |
| `hough_seeder.py`, `lookup_table.py` | `reco/seeding.py` | done |
| `svd_fit.py`, `chi2_fit.py`, `mle_fit.py` | `fitting/` | done |
| `candidate.py` | `fitting/track_fit.py` | done |
| `selections.py` | `reco/selections.py` | done |
| `hists.py` (reconstruction histograms) | `reco/histograms.py` | done |
| `counters.py` | `analysis/counters.py` | done |
| `evtdisp.py` | `display/event.py` | done (file names compared) |
| `fast_alignment.py` | `alignment/fast.py` | done |
| `bremss.py` | `legacy/` (only the old generators use it) | moved |
| `errors.py` (DAQ error flags) | `reco/pixels.py` (`daq_errors`) | done |

### Scripts (`scripts/`, 21.1k lines)

| old | group | new | status |
|---|---|---|---|
| `multiproc_analyzer.py` | core | `wtracker reco` | done |
| `pickle_analyzer.py` | core | `wtracker analyze` | done (not `-mult`, see milestone 4) |
| `postproc_analyzer.py` | core | `wtracker summary` | done |
| `noise_analyzer.py` | core | `wtracker noise` | done |
| `alignment_fitter_multirun.py` | core | `wtracker align chips` | done |
| `stave_alignment_fitter.py` | core | `wtracker align staves` | done |
| `mc_generator.py` | core | `wtracker mc` | done |
| `submit_multirun.py` | core | replaced by `--run N` (repeatable; default: the job's runs) | done |
| `evtdisp_gif.py`, `serve_displays.py` | core | `wtracker displays gif / serve` | done (the GIF tried by hand) |
| `dashboard.py` | core | `wtracker web` | done |
| `trigger_analyzer_new.py`, `bpms_analyzer.py` | E320 beam line | `wtracker e320 beam-quality / bpms` | done |
| `E320_matlab_pvs_to_python.py` | E320 beam line (a May 2025 study: EPICS MATLAB files vs ALPIDE runs 690-702) | `studies/scripts/` | moved (old library) |
| `stave_trigger_sync.py` | ELI | `wtracker eli sync` | done |
| `mixed_event_analyzer.py`, `cluster_resolution.py`, `seeding_bias_toy.py`, `mc_truth_summary.py`, `alignment_fitter_multirun_dk.py` | studies | `studies/scripts/` | moved (old library) |
| `generator.py`, `generator_beamonly.py`, `generator_wild_tests.py` | old generators | `legacy/` | moved (replaced by `wtracker mc`) |
| `alignment_fitter.py` (single run), `trigger_analyzer.py` (old) | legacy | `legacy/` | moved (replaced by `align chips`, `e320 beam-quality`) |

### Study folders

| old | new | status |
|---|---|---|
| `dkstudy/` (36 scripts, `mc/` 21, `conf/`, `note/`) | `studies/darkcurrent/` (sources and configs; the note stays) | moved (old library) |
| `dkstudy/bdt_final.py` (the final BDT: train, test, validate) and its configs | `wtracker bdt` (`src/wtracker/bdt/`), `config/bdt/`, the `*_HT1500` jobs, `config/mc/gen_E320_Jun2026_dk_*.json`; the cut `CUTS.cut_bdt` | done (22 Dec): the 10 runs' configs equal the study's; features identical on the study's event files; training: see `tests/legacy/test_bdt_vs_old.py` |
| `notes/eli_cosmics_pulls_chi2/analysis/` (~110 scripts with sub-folders) | `studies/eli_cosmics_alignment/` | moved (old library) |
| `plots/` (18 scripts) | `studies/plots/` | moved (old library) |

The notes' LaTeX sources stay with the old code unless the user decides otherwise.

## Reference runs for the regression tests

The reconstruction and analysis cases are in `tests/legacy/test_pipeline_vs_old.py` (above). For the later milestones:

| run | config | expectation |
|---|---|---|
| E320 Run943 | `e320_jun2026` | tracks |
| E320 Run940 | `e320_jun2026_darkcurrent` | only a small fraction of events with tracks (dark current) |
| ELI beam run 1270 | `eli_beam_sep2026_merged` | 78 events, 1326 tracks with the 20 Dec reco |
| ELI cosmics runs 53-59 | `eli_cosmics_dec2025_synced_wmatmap_2200MeV` | the note's numbers |
| MC | `e320_mc_jun2026_HT1500` run 60 (the dark-current MC: its old reconstruction exists) | truth-matched efficiency |

wtracker loads the DetectorEvent library of `RUN.detevtlib` by absolute path (ELI: 20251209; E320 2026: 20260318);
no `LD_LIBRARY_PATH` is needed. See `docs/install.md`.

## Config cleanup (22 Dec 2026)

At the user's request config/ keeps only what 16 jobs need: `eli_beam_sep2026_merged`,
`eli_cosmics_dec2025_synced_wmatmap_2200MeV`, `e320_feb2025`, `e320_feb2025_bkg`, `e320_nov2025`, `e320_mar2026`,
`e320_jun2026`, `e320_jun2026_bkg`, `e320_jun2026_darkcurrent`, the MC `e320_mc_feb2025`, `e320_mc_jun2026`,
`e320_mc_test`, and the four HT1500 jobs of the dark-current BDT.

- **Removed:** the other 53 TOML files, `e320_zero`, and the six MC generator configs no remaining job used (other
  misalignments, single population). They were moved to `config/.backup/removed_2026-12-22/`, whose README lists them.
  The regression cases on the per-shot ELI job and on alignmentX were dropped. That includes the two E320
  alignment-fitter cases: the old track list of `e320_jun2026` (101 tracks) loses all of them to the job's
  butterfly and strip cuts, in the old code as in the new, so the fitter comparison keeps only its ELI cases.
- **Renamed:** the `_alignment` suffix was dropped from the E320 jobs, catalogs and alignment layers
  (`e320_jun2026_alignment` -> `e320_jun2026`, `e320_feb2025_alignment` -> `e320_feb2025`,
  `e320_feb2025_bkg_alignment` -> `e320_feb2025_bkg`). A data set's name says nothing about its alignment.
- **Alignment layers:** each says what it is based on (E320: the high-chi2/dof sample) and carries the alignment
  history of its old config (all iterations, and the global corrections tried), verbatim, as comments.
- **MC:** `e320_mc_feb2025`, `e320_mc_jun2026` and `e320_mc_test` are generated (`gen_E320_Feb2025.json`,
  `gen_E320_Jun2026.json`, `gen_E320_smoketest.json`) and reconstructed with the high-chi2/dof alignment of their
  period. Their catalogs keep only the MC run. `tests/legacy/test_curated_configs.py` (`CHANGED`) knows that they
  differ from their old configs in the misalignment and the input file. The MC regression cases moved to
  `e320_mc_jun2026_HT1500` run 60, whose old reconstruction exists (`tests/legacy/oldcode.py`, `NATIVE_SOURCES`).
- `tools/import_legacy_configs.py` no longer writes into config/.

## Beam quality: the old lists reproduced (22 Dec 2026)

`wtracker e320 beam-quality` now reproduces every bad-trigger list the curated jobs use, from the configs alone:
all 21 June 2026 lists (Runs 934-958, also through the HT1500 jobs) and the two Feb 2025 lists (502, 503).

- **The occupancy cut.** The old lists were made with `-maxocc` on the command line, so it was in no config: 2000 for
  the beam runs (943-958) and Run940, 300 for Run934, 200 for Runs 936 and 937, 2000 for 938 and 939 (found by
  scanning, then confirmed in the old repo's `history2.log`). It is now the key `BEAMQUALITY.maxocc` (default 1e7,
  no cut), set in the catalogs; `--maxocc` still overrides it.
- **The Feb 2025 format.** DetectorEvent 20250223 has no PV map: the PVs are fields of `event.epics_frame`. Those
  runs went through the older `trigger_analyzer.py`, which `facilities/e320/beam_quality.py` now follows when it
  finds that format: it reads the fields, a threshold cuts whatever its sign (the newer script skips a threshold
  <= 0), and the first trigger keeps its number. The script's hard-coded thresholds for 502 and 503 are in their
  catalogs (`toro_direction = "down"`); run 510 is in no curated catalog.
- **HT1500 Run943.** Its catalog used to switch all windows but PMT3060 off, as `conf/HT1500c_943.txt` of the
  dark-current study does. The study never made a list with that: every old Run943 folder holds the same list (4 Sep
  2026), made with the e320_jun2026 windows and `-maxocc 2000`. The override is gone, so the catalog gives that list.
- Mar 2026 (856) and Nov 2025 (747): no list or raw file on this machine, not checked.


## Config sections tidied (22 Dec 2026)

* `[MULTIRUN] runnums` removed (the old multi-run post-processing list; nothing read it). The map no longer has
  `runnums` (`resolve.DROPPED_KEYS`; the old-code comparisons skip it). A file that still sets it gets "was removed".
* `[CLUSTERSMULT]` is gone: its four keys are `SEED.seed_cls_mult_low/mid/hgh/inf`. The map keeps the old names
  `cls_mult_*` (`resolve.MAP_NAMES`), which the seeder reads.
* `use_large_clserr_for_algnmnt` and `use_const_clserr_for_algnmnt` moved from `[ALIGNMENT]` to `[CLUSTER]`, with
  defaults `false` and `0.005`. Every profile uses the defaults (the user, 22 Dec: a constant 5 um in all configs).
* Old names give "is now ..." (`schema.RENAMED`); the importer of the old .txt configs translates them and drops
  `runnums` silently. Every job resolves to the same map as before, except `runnums` and, for the E320 data jobs
  (e320_feb2025, e320_feb2025_bkg, e320_nov2025, e320_mar2026, e320_jun2026*), `use_const_clserr_for_algnmnt`.

### The E320 data jobs now fit with a constant 5 um hit error (22 Dec 2026)

The old E320 data configs (and the E320 profiles until 22 Dec) used `use_const_clserr_for_algnmnt = 0`, the cluster
resolution pitch/sqrt(12 extent) (about 6 um per chip). The user asked for the default 0.005 everywhere. Consequences:

* Every E320 reconstruction made before is stale: analyze refuses tracks fitted with other hit errors
  (`ClusterErrors.check_track`). In WData: e320_jun2026_HT1500 (943), e320_jun2026_bkg_HT1500 (934-939),
  e320_jun2026_darkcurrent_HT1500 (940), e320_mc_jun2026_HT1500 (51, 52, 60; its profile is e320_beam_2026), and the
  BDT features and model in bdt/e320_jun2026_darkcurrent_HT1500.
* chi2/dof rises by about 1.42 in the median on Run943 HT1500 (5-95%: 0.99-2.15, an approximate straight-line refit
  of the stored tracks); the E320 window `cut_chi2dof = [0.2, 0.7]` keeps about 31% of the tracks instead of 44%.
  The windows were not retuned.
* A BDT model is now tied to the hit errors too (`bdt.model.reco_settings` has both keys), so the old model is refused.
  Its cached features must be extracted again (`wtracker bdt features SPEC --force`) after the reconstruction.
* The comparisons with the old code use the old value where they reproduce old results: test_curated_configs lists
  the key in CHANGED for the E320 data jobs, test_bdt_vs_old loads with `CLUSTER.use_const_clserr_for_algnmnt=0`
  (the study's), and test_fitting refits the stored tracks with all three hit-error options.
* The alignment layers were not touched; an E320 alignment fit now also uses 5 um.
* Redone in WData the same day (the user's go): reco of 943, 934-939, 940 and MC 60/51/52, then `bdt features --force`,
  train, test, validate, plot (logs of the 0-error versions in output/logs/before_5um_2026-12-22/). Same tracks (62397
  on Run943); the BDT barely moves (AUC 0.906 -> 0.905, WP thresholds within 1%), but the chi2/dof < 3 cut applied after
  it now costs more: MC core efficiency at WP 95% after chi2/dof 92.3% (was 95.0%), after the butterfly 83.3% (85.7%).

## GLOBALIGNMENT, the window and pipe in WORLD, cuts a job may leave out (22-23 Dec 2026)

* `[GLOBALALIGNMENT]` is `[GLOBALIGNMENT]` (same keys). The five alignment layers that had the table got the new
  header only (the constants are untouched; the copied history comments keep the old name, as in the old files).
* `[WINDOW]` and `[BEAMPIPE]` are gone: their keys are `WORLD.world_<old name>` and optional. The map keeps the old
  names (`resolve.MAP_NAMES`). The ELI setups leave them out (they were all 0). Without a window: no window point in
  `Geometry.track_at_extremes` (None), `window_bounds()` None, `window_outline()` [], no window shape on the pages,
  the window-plane page skipped, the `hW_*`/`hWindow` histograms empty, `cut_windowaprtr` refused. Without
  `world_Rpipe`: no pipe in the event displays. E320 requires `world_yZero2PipeTop` (global y offset).
* Cuts: the switches default to off; their parameters are optional (`schema.CUT_GROUPS`) and needed only when the
  switch is on (`resolve.check_cuts`). `CUTS.cuts` may only list the stages of `schema.CUTFLOW_STAGES`; a stage left
  out is not counted (`Reconstruction._cut`); `cut_RoI_btrfly` needs the Btrfly stage. The ELI profiles leave out the
  Btrfly stage and every cut they did not use (39 keys, all switched off before).
* Maps: every E320 job/run map is unchanged (values and order). The ELI maps lose the 37 optional keys and the Btrfly
  stage. The comparisons with the old code give the new side the old values of the keys a job leaves out
  (`tests/legacy/oldcode.left_out_sets`) and compare the cut flow by stage (`reco_compare.compare_cutflow`);
  test_curated_configs skips the optional keys a job leaves out and lists `cuts` in CHANGED for the ELI jobs.
* Pre-change files: config/.backup/world_cuts_2026-12-22/ (setups, ELI profiles, alignment layers).
* 23 Dec: the twelve `[DIPOLE]` keys are optional too (all or none; E320 requires them; `schema.DIPOLE_KEYS`). The
  ELI setups dropped them (all 0). Without a dipole: `Geometry.has_dipole` False, `track_at_extremes` gives None for
  the flange and dipole-exit points, `dipole_*_bounds()` None, no dipole/flange outlines or fills, B = L = 0 in the
  analysis (as the old ELI zeros), the MC energy/angle coupling refused. `cut_flangeaprtr`/`cut_dipoleaprtr` need
  their plane's keys, `cut_spot`/`cut_strip`/`combine_strip`/`combine_spot` need `zDipoleExit`. The ELI maps lose the
  12 keys, nothing else.
* 23 Dec: `CUTS.cut_ROI_xmin/xmax/ymin/ymax` removed (never read; REMOVED + `resolve.DROPPED_KEYS`), deleted from
  the five E320 profiles. `cut_RoI_btrfly_long_radius` kept (user). Backups: config/.backup/dipole_roi_2026-12-23/.
* 23 Dec: `config/all_keys.toml` (`wtracker config allkeys`, `config/allkeys.py`): every key with its comment, status,
  the shipped files that set it and a value to copy. tests/unit/test_allkeys.py checks it lists every key.
* 23 Dec: `allkeys.refresh(config_dir)` keeps config/all_keys.toml current: called after `wtracker web` saves or
  restores a job, `runs add`, `align adopt` and `config import-legacy` (only where the file exists, written only when
  it changes, a failure only warns).
* 23 Dec: "+ New job" in `wtracker web` (`config/newjob.py`; routes /api/newjob, /api/newjob/check, /api/newjob/create;
  API_VERSION 6): layers shared or new block by block ((layer, section) copied from a file that has it, schema
  defaults, zero alignment, or left to the catalog's overrides; optional blocks may be left out), catalog shared or
  new (data_dir, file_pattern, runs, catalog-wide overrides copied). Checked in a copy of config/ before anything is
  written; never overwrites; refreshes all_keys.toml. tests/unit/test_newjob.py.
* 23 Dec (later): [BEAMQUALITY] (18 windows/directions; maxocc keeps 1e7) and [NOISE] optional, each all or none
  (schema.BEAMQUALITY_KEYS, NOISE_KEYS; resolve.check_cuts); NOISE needed when skipmasking is false;
  `e320 beam-quality` and load_noise_mask stop with a message when absent. Stave keys: a stave without a pivot turns
  about its centre (resolve.stave_centre, rounded to 1e-9 mm; used only where a pivot is needed, so the maps of the
  existing configs are unchanged); `align staves` uses and writes it. Editor: alignment constants editable
  (misalignment per chip, stave keys per stave, GLOBALIGNMENT), saved into the job's own alignment layer or a new
  alignment/<job>[_edited].toml (api.alignment_target), never into the job file or a shared/fitted layer; the stave
  keys shown with their defaults. Runs: runs_edit.remove_runs, `wtracker runs remove`, editor remove / delete from the
  catalog. New job "all zero (no alignment assumed)" writes all six chip constants, the stave moves and pivots.
  tests/legacy/test_curated_configs.py skips jobs the user made in the editor. API_VERSION 7.
* 23 Dec (evening): E320 cosmics carry an EPICS map with every value empty: such an event is read like the no-EPICS
  format (objects.pvs_empty; acceleratordata None, pulse-id fields -1), a single empty reading is NaN (pv_float); the
  user's reco of run 1304 crashed on float(''). Noise file: + h_noisescan_pix_occ_1D/2D_<det>_masked (reco/noise.py
  add_masked; `wtracker noise --add-masked` for existing scans); reco_compare checks them apart. Command card: beam
  quality only for E320 beam runs, noise scan for cosmics or wherever the mask is applied; input dots green (exists)
  / orange (partial) / red (missing). New-job catalogs write first2process/nmax2process = 0. Meta tree of
  20260318: run_end is in ns (run_start in ms): io.runs.to_ms converts values above 1e15 (the old code overflowed:
  "Problem with Meta tree.", a garbage end date, -1 h).
* 23 Dec (late): prior docs (shear/torsion/zscale) carry the guidance; butterfly not for cosmics (resolve refuses it
  switched on, the editor hides BUTTERFLY_KEYS, the E320 "occupancy in butterfly" pages are skipped); "combine runs"
  on the command card. E320 data setups: FR-4 on chip rows 427-511 (fit_material_extra/rows, the ELI board edge);
  e320_mc_jun2026_HT1500 keeps the bare chip (fit_material_extra = []); the cosmics setup keeps its layer model
  (rows 432 -> 427). reco_compare puts the same material into the old text (old_material) and lets through only the
  corrected ns run end (June 2026 files also store run_end in ns: the old code wrote year ~5e7 and dur -1).
* 23 Dec (evening): `wtracker combine` crashed (ROOT segfault) when a Gaussian fit failed: the unaligned E320
  cosmics put every LOO pull of ALPIDE_0 outside the +-5 axis. chips_fit.fit1 returns (func, band, ok) and skips the
  band of an invalid fit; the pages print "no fit: N of M entries inside the axis" (the old script had the same call).
  Fast MC: optional `chip_board` (sim/generator.py; absent = unchanged, bit-identical, checked on the 2000-event
  signal sample); the six E320 generator configs have it, samples regenerated into `*_fr4_*` folders (same seeds),
  catalogs point there; MC setups carry the board in the fit too (the HT1500 MC override removed). Kinks on the board
  rows match Highland with the board (1.004). The old-vs-new generator comparison drops the key; reco_compare takes
  `raw=` (the test's board-less file). Profiles: BEAMQUALITY removed from eli_cosmics and e320_cosmics_Dec2026
  (checkbadtriggers off there: reco never applies it to cosmics), NOISE from the six beam profiles (no beam job masks).
  ELI files store run_start in ns: reco_compare accepts the corrected start too.
* 23 Dec (night): the command card's chip alignment has reference-chip ticks (`--ref`, checked against the job's
  chips, remembered per job), and a new "adopt alignment" step: the fitted layers of the job's output (newest first),
  adopted into the job (`align adopt --in-place`) or as a new job (`--as NAME`, default `<job>_iter<k>`). In place:
  `config/alignment/<job>/iter<N>.toml`, the job file backed up and pointed at it with `[job] alignment_iteration = N`
  (N past every earlier iteration, also one given up by a restore); the fits and combined pages of iteration N go into
  `alignment/iter<N>/` and `combine/iter<N>/` of the job's output (io/paths.py iter_dir; iteration 0 unchanged). The
  fits refuse runs whose reconstruction was made with another alignment than the job's (config_used json) or whose
  analysis is older than the reconstruction (io/paths.py stale_alignment); combine warns. In place is refused while a
  command of the job runs (server) or with unsaved changes (page); the page reloads the job when the adopt is done.
  An editor edit of an iterated job's alignment goes to `alignment/<job>/iter<N>_edited.toml`. backups() now orders
  several saves of the same second correctly; config_dir_of knows the per-job alignment folder. API_VERSION 9.
  The alignment table has a display format (every digit / fixed decimals / scientific with N significant digits),
  page-only: a cell edits its full value and only edited cells change (the stave pivot always shows every digit).
  The save bar says why the save buttons are off (the job does not resolve with the changes); the combine-window
  check (ported from the old config: combine_chi2dof inside cut_chi2dof) names both keys and says to change both.
* 24 Dec: no [COMBINE] section (the user). combine and the alignment fits apply the job's CUTS again to the analysed
  tracks (`<stem>_alltrks.pkl`); a narrower cut for one step is a `--set CUTS.key=value` (the web card: the field
  "cuts for this step and the fits" on combine runs, passed to combine and the chip/stave alignment rows only).
  combine_chi2dof, combine_maxcls (= cut_chi2dof, cut_maxcls), combine_spot (never set) and combine_strip (the old
  alignment fitter's hard-coded strip of runs 502/503 and 943-958, now cut_strip_* in those catalogs with
  cut_strip = false) are removed with REMOVED messages; combine_stave_tracks, combine_stave_id (was combine_stave),
  combine_butterfly(_center) moved to CUTS; the old ALIGNMENT.chi2dofalgnrange is dropped on import (warned when it
  differed). The E320 MC profile's combine window [80, 140] is now its cut_chi2dof (the old analysis kept everything).
  The analysis writes `config_used/<stem>_analysis.json` (its cuts); combine and the fits refuse cuts wider than those
  (io/paths.py loosened_cuts, cuts_vs_analysis), and without the record (analyses made before) compare with the
  reconstruction's and only warn. cut_strip/cut_strip_*width docs: a half width (centre +- width, as the code always
  did). The fits write `# fit: {json}` in their layer header (job, iteration, runs, base layer, cuts, --set);
  alignment/history.py reads every header format into the chain behind a layer, and the command card's banner says
  which alignment the job runs on (own iteration N or another job's layer) with the four parts (single-stave,
  cross-staves, tilts, global) and who set them. The adopt row names the chosen fit and warns when it was fitted at
  an earlier iteration. Legacy tests: the alignment window is the analysis window; the strip and MC-window changes
  are listed deviations. API_VERSION 10.
  Later on 24 Dec: the adopt row offered the fit already adopted as iteration 2 for iteration 3 (the user). Adopt in
  place now refuses a fit that is one of the job's iterations already (same constants) or a fit of the job made at
  another iteration (alignment/adopt.py in_place_problem); the row picks the newest fit that can be adopted and the
  chooser says of each "fitted at iteration N" / "adopted as iteration N". New `wtracker align rollback JOB --to K`
  (adopt.rollback; the card's "roll back alignment" row): only the alignment layer and alignment_iteration change,
  the job file is backed up, nothing deleted; next_iteration also counts the output's iter<N>/ folders, so a number
  is never used twice. A job file whose alignment_iteration and layer disagree (iteration_problem; the user had
  pointed e320_cosmics_Dec2026 back at its original layer by hand, leaving alignment_iteration = 2) is flagged in the
  banner and refused by adopt, iter_dir (fits, combine) until rollback sets it right. The combine log line read the
  stave keys by their schema names through cfg[...] (KeyError for --set CUTS.combine_stave_*): fixed (step_cuts_text).
  reco_compare gives the old code the job's cut_strip_* values (STRIP_KEYS). API_VERSION 11.
* 25 Dec (the user): rollback deletes what the later iterations made: their layers (iter<N>.toml and the editor's
  edits of them, iter<N>_edited.toml or <job>_edited<k>.toml made from one; a copy in config/.backup/) and their
  alignment/iter<N>/ and combine/iter<N>/ outputs; it only goes back (forward is a new adopt); `--dry-run`;
  adopt.rollback_plan, iteration_files. layer_iteration knows the editor's edits (an edited iterated job was flagged
  as inconsistent before). The card colours each step from the job's output files (api.progress: done, to redo,
  missing; "next" = first still to do, "last run", running/failed from the tasks started here; tasks carry their
  start time). Page layouts (header "layout"): one column, two columns (left: job, runs, commands, output; right
  ~1/3: keys, earlier versions; draggable divider), right column scrolling on its own, or tabs. Key tables: the
  key and "from" columns sized per section to their longest entry (no line breaks), the section scrolls left-right.
  The page no longer lists the optional block a run type does without when the job leaves it out: [BEAMQUALITY] for
  cosmics and non-E320 jobs, [NOISE] for beam (api.job_view; the config files already followed this since 23 Dec,
  and [BEAMQUALITY] is now gone from profiles/eli_beam.toml too: 18 keys, nothing else of eli_beam_sep2026_merged
  changes; reco never read them there, checkbadtriggers is off).
  Web: the Stop button (and the task buttons) of "Commands started here" were rebuilt by every 0.7 s poll, so a
  click was lost; now rebuilt only when the tasks change. The event-displays row says it serves until Stop, and
  warns when the run has no displays (input_status counts them); tasks are labelled with the command's --run.
  Event displays of E320 cosmics (the user): no window, no beampipe (reco and analysis), the carrier boards drawn as
  for ELI (get_boards), the box fitted to the boards and the extrapolations to its ends (disp_world, extrap_z); ELI
  and E320 beam unchanged. tests/unit/test_display_boards.py. Checked on a scratch copy of Run1304 (30 displays). combine (and the
  chip fit's input pages) draws h_nIntersectionsPerTrack, the layer-pair intersections in the track's Hough cell,
  as the analysis does (align_compare skips it in the comparison with the old code and checks its entries).
  API_VERSION 12.
  Multiplicity page (the user): analysis/multiplicity.py draws, in the analysis PDF (after the MC truth pages) and in
  the combine PDF (after the pairs page, so also in `align chips`), the pixels and clusters per chip, tunnels, seeds
  and tracks per trigger (x titles end in "per trigger") from the histograms the analysis books as the old code did
  (they were in allplots.root, on no page). The page draws copies (allplots.root unchanged); per chip = the analysis'
  per-layer mean x layers/chips (ELI 1/2), exact means (PutStats); combine sums the runs' allplots.root and counts its
  own kept tracks per (run, trigger), the other triggers the analysis counted at 0; it writes the drawn h_mult_*
  (align_compare skips them: it copies no allplots.root). tests/unit/test_multiplicity.py. Checked on scratch copies:
  Run1304, the 7 cosmics runs combined (657/653/138 triggers, 121 tracks), E320 Run943 with the BDT, ELI Run1270.
  On E320 cosmics plot_evtdisp_allcls draws almost nothing: 118 of the 121 drawn events have one cluster per chip,
  all on the track (the user asked).
  Combine page order (the user): the multiplicity, layer-pair intersections per track and cluster size pages come
  right after the first three (chip x-y, dipole/wall, track types); the rest keep their order (chips_pages.py, so
  also `align chips`). Checked on scratch: pages 4-6, 40 pages as before.
  Before git (the user): adopt writes the fit as <output_root>/... in the layer's first line (shown_source; history's
  src_iteration reads it as before); the user's iter2-iter7 had that line rewritten (constants untouched), iter4.toml
  (rolled back at 07:43, before rollback deleted) deleted with a copy in config/.backup/; rollback stages the removal
  of git-tracked layers (_git_forget). Output: alignment/iter1, combine/iter1, alignment/chips_refnone (the 23 Dec
  attempt the user reset on 24 Dec) moved to the macOS Trash.
  First commit (the user): the header `# WTracker - written by Noam Tal Hod (noam.hod@weizmann.ac.il)` on every module
  of src/wtracker, the two tools/ scripts (after the shebang) and web/index.html (as an HTML comment); `authors` in
  pyproject.toml. config/all_keys.toml renamed config/keys.toml (content identical; the `config allkeys` command and
  allkeys.py keep their names).
  Fit printout in the alignment layer (the user): `align chips` / `align staves` log through fitlog.FitLog, and the layer
  they write ends with all of it as comments (the output root written as <output_root>), plus, for chips, a per-chip
  table increment +- Hesse error -> new constant; minimize_migrad now logs the Minuit status of the best minimum
  (EDM, covariance accurate / positive definite, call limit, parameters at a limit) and Powell its own. Adopt copies the
  block. Values unchanged. tests/unit/test_fitlog.py; checked with a dummy `align chips` of the 7 cosmics runs on scratch.
  Event displays (the user): the matplotlib PDF display is gone (plot_event; paths.display_page gives the .html);
  display/browser.py makes the page to browse them: list on the left (run, trigger, tracks, cross-stave, max clusters
  on a layer; sortable, up/down keys, filters on those three numbers, run and kind), the display in an iframe on the
  right, the selection in the URL hash. New pages carry their numbers as a JSON block (event_meta: counts of the whole
  event, pkl_event.nclusters in the analysis); older pages are read from their drawing (title, the blue trace, the
  cluster hover texts; without plot_evtdisp_allcls only the track clusters, marked *). reco and analyze write
  event_displays/index.html; `displays serve JOB [--run RUNS]` serves the page for several runs (only the display
  folders are served; a job without output is an error), `displays index` writes index.html into older folders; the
  web row serves the runs of the runs field. tests/unit/test_display_browser.py; legacy display check now compares the
  html names. Checked: the user's 7 cosmics + ELI 1270 pages read (copies, served on 8799); analyze of a copy of 1310
  writes the same page + JSON + index.
  Logo (the user): the tree of the Weizmann Institute logo, traced unchanged from tools/logo/weizmann_tree.png, made a
  detector - four gold horizontal layers across the top of the tree (ending a little inside the frame), four red
  curved tracks from a vertex inside the trunk a little above its bottom (three bend right, the middle one left: both
  charges), and the leaf each track lands on at each layer green (the hits; a search chose layers and tracks so that
  every crossing falls inside a leaf). The frame is MARGIN from the tree on all sides. tools/make_logo.py writes
  web/logo.svg (page headers, ink = currentColor for the dark theme), web/favicon.png (tab icon, 64 px, no frame) and
  docs/logo.svg (README); branding.brand() fills <!--WTRACKER-LOGO--> / <!--WTRACKER-FAVICON--> in the editor page and
  the event-display list; each event display gets the tab icon. tests/unit/test_branding.py (the shipped files equal
  the generator's; every track lands on a leaf on every layer; the middle track bends the other way).
  Event displays from the editor (the user): the event displays row of `wtracker web` has an "open" button (a link,
  new tab) next to copy / run; the editor serves the event list of the runs field's runs under /displays/<job>/?runs=
  and the files of the job's event_displays folders (display.serve.job_folders / display_file, shared with `displays
  serve`; read only, local Host only, no token since a new tab carries none). API_VERSION 13. job_folders no longer
  looks for the raw file (the folder does not depend on it), so `displays serve` works where only the outputs are.
  Then (the user): the row is streamlined - "open" is the main (accent) button, the command's run button says
  "serve to network" (only for a phone or another computer), a two-line note; the buttons wrap in their column. The
  clusters on no drawn track are mid-gray (#555) and sized by their number: 2.4 px (70%) up to 20, 2.0 (60%) up to
  100, 1.6 (50%) beyond (were 1.6 px light gray: lost among the opaque chips once the carrier boards were drawn in E320
  too; a first 3.2 px near-black was too heavy).
- 29 Dec 2026: the editor's Exit button (top right) stops `wtracker web` through POST /api/exit (token-checked), as
  Ctrl-C does; with commands started from the page still running it lists them and asks first (API_VERSION 14).
  README: "Where the data goes" and "The DetectorEvent libraries (C++)"; docs/install.md has the build and
  LD_LIBRARY_PATH details (WTracker loads by absolute path; plain ROOT needs the folder of the files' version).
- 29 Dec 2026: the facilities are a table, config/facilities.toml (config/facilities.py), the user's request: ELI is
  now ELI-NP (the old name still read as an alias), WLAB (the Weizmann lab: 4 layers stacked vertically, ~7 cm apart
  in z, on the usual ALPIDE carriers) is added, and another facility is one more table. The code asks the facility's
  properties, never its name: beam_line (E320's global offsets with the beam pipe/box/window, EPICS, beam quality,
  BPMs, BDT, dipole/window/theta2 pages, window and pipe in beam displays), chip_pads/chip_grid (per-chip pages in
  order or by chip number), track_slopes_x/_y, material_layers (default of fit_material_layers), boards_in_displays,
  wall_page, run_digits. isE320/isELI are gone from the map. The run folders and the EPICS reading follow
  RUN.facility instead of the raw-file path (all 54 run folders of the shipped jobs keep their names); only the
  lookup of what the old code made (find_raw_file, the legacy comparisons) still reads the path. The editor offers
  the stave-alignment step when the setup has two staves, the facility key as a list from the file.
  The setup and catalog of e320_cosmics_Dec2026 said ELI (copied from the ELI cosmics RUN block; the job overrides
  it with E320): they now say E320. Backups of the six edited files in config/.backup.
  Checked against the old code on raw data (the 45 slow tests): all pass. tests/legacy/test_bdt_vs_old.py
  test_configs_equal_the_study had failed since 24 Dec (the per-run cut_strip_* moved into the catalogs, with
  cut_strip off); it now ignores the strip's centre and width while the strip is off in both.
- 29 Dec: `wtracker wlab convert RAW... --outdir DIR` (facilities/wlab/convert.py): the lab DAQ files (MyTree/event of
  class telescope_event: planes with (row, column) hits, no stave, no EPICS, no MyTreeMeta) -> detector_event of
  DetectorEvent 20251209 (the 20260318 classes without the EPICS frame, plus two chip temperatures written as 0; --detevtlib 20260318 gives an empty EPICS frame instead): one stave (0), chip_id = plane_id, hits as
  (column, row), flags copied (the others false), trg_n/timestamps copied, run_number from the file name; unsplit
  branch, compression 101, as the ELI-NP files. Read and write in separate spawned processes (the two chip_event
  classes cannot share one). Run2588 (3377 events, 22938 hits): identical event by event. tests/unit/test_wlab_convert.py.
- 29 Dec: Settings.load refuses a data_root/output_root/legacy_root still at the /path/to/ example of
  local.example.toml, naming the key and where it was set (local.toml or the WTRACKER_* variable). Before, an unedited
  copy failed only when a command first wrote (the web runner: "OSError: [Errno 30] Read-only file system: '/path'").
  tests/unit/test_settings.py.
- 29 Dec: the noise scan counts the hits of every (stave, chip) of the file. A setup chip with no hit while the file
  has hits on unmapped (stave, chip) ids stops the scan with both listed (no noise file): the WLAB job made from an
  E320 setup kept ALPIDE_0..3 = chips 8, 6, 4, 2 on the lab files (chips 0-3) and failed with "cannot convert float
  NaN to integer" in noise_threshold. A chip with no hit while every file chip is mapped is reported and masks
  nothing (trim_noise returns 0, 0 for no fired pixel; was NaN). E320 Run1306's scan redone: all 20 histograms
  identical bin by bin. tests/unit/test_noise_chip_map.py.
- 29 Dec: the Hough pages are back at the end of the analysis PDF, and also at the end of the combine and the chip
  alignment PDFs (analysis/hough_plots.py): the waves (rho = x sin(theta) + z cos(theta) of every cluster of the
  selected tracks, zx and zy, with the mid-multiplicity seeding window drawn) and their pairwise intersections, then the
  tunnel width per chip, x and y. The old dashboard always ran the analysis with `-wave 1`; WTracker had it off by
  default, so the pages were empty. The waves are now on by default (`--no-waves` turns them off; Run1270 4.17 s ->
  4.25 s) and the tunnel widths are always filled. The ranges follow the detector instead of being fixed: the waves'
  rho axis is +-1.05 x the farthest chip corner from (x, z) = (0, 0) (at least the mid seeding window), rounded up to
  1, 1.2, 1.5, 2, 2.5, 3, 4, 5, 6, 8 x 10^n (+-100 mm in every shipped job); the tunnel-width axis of each chip is 1.3 x
  the widest tunnel of the coarsest seeding class at that chip, Delta_rho sqrt(1+m^2) + (z + |x| m) Delta_theta with
  m the largest track slope of the facility (0.5 at least for cosmics), rounded the same way (E320 at 2500^4: 0.1-0.2
  mm, at 500^4: 0.5-1 mm; ELI-NP beam at 500^4: 0.8-1.2 mm; cosmics at 100^4: 3-6 mm, at 20^4: 20-30 mm). The old
  fixed axes overflowed (ELI Run1270 ALPIDE_2 x: all 253 entries). The track list now keeps the event's Hough axes
  ("hough_space"), which combine needs for the widths: track lists made before 29 Dec give an empty tunnel-width
  page in combine until the analysis runs again. The legacy comparisons check the entries and totals of these
  histograms (their binning differs from the old code's on purpose). tests/unit/test_hough_plots.py.
- 29 Dec: `wtracker web` opens the PDFs of each step: a "pdf" button when the step made one PDF, else a list under
  the command (grouped by run; for combine and the alignment by folder, at the job's alignment iteration) with an
  "open" button. Beam quality, quick look and analysis take the runs of the runs field. The editor serves only PDFs
  under the output root (`/files/<path>`, local Host only, as the event displays). API_VERSION 15.
- 31 Dec: the waves page drew the window of the mid multiplicity class only (as the old code), while the seeder takes
  the class of each event by its clusters per layer: in ELI-NP and cosmics nearly every event is in the low class, so
  a change of seed_*_range_low did not show. The page now draws the window of each class the tracks were seeded in,
  one colour per class, with its binning from the configuration (theta and rho bins and ranges) and its number of
  tracks; the tunnel-width pads give the same binning for x and y. The class of a track comes from its event's Hough
  axes (hough_space) compared with the configuration's classes (new histogram h_hough_class: low, mid, hgh, inf, "not
  in config" = reco ran with other SEED settings, noted in red on the pages). The rho axis of the waves takes in the
  low and mid windows; hgh and inf windows wider than it are drawn cut at the frame. E320 Run943 (HT1500): 6417
  tracks in mid, 403 in low; ELI-NP and cosmics: all in low (= mid there). Wider left/right pad margins (the "Tracks"
  title next to 4-digit counts was cut).
