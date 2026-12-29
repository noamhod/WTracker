# Configuration guide

Every key is listed, with its type, layer and default, in [configuration.md](configuration.md). That file is
generated from `src/wtracker/config/schema.py`, which is the only place a key is defined.

[config/keys.toml](../config/keys.toml) lists the same keys as a TOML file, section by section: each key with
its description, whether it is required, has a default or may be left out, which shipped files set it, and a value
to copy (the default, or the value of a shipped file). Look there before adding a key by hand, for example to see
that a dipole is already described by `[DIPOLE]` (set only in the E320 setups). It is not a layer and no job uses it.
The tools that write config files (`wtracker web`, `wtracker runs add`, `wtracker align adopt`,
`wtracker config import-legacy`) update it. After a schema change or a config file edited by hand, run
`wtracker config allkeys` (a test checks that it lists every key).

## The pieces

| piece | folder | holds | changes when |
|---|---|---|---|
| facilities | `config/facilities.toml` | one table per facility: which parts of the code apply to it ([Facilities](#facilities)) | a facility is added |
| setup | `config/setups/` | geometry: chips, staves, offsets, lab rotations, material description, DetectorEvent version, the facility (`RUN.facility`) | the hardware moves |
| profile | `config/profiles/` | reconstruction choices: noise, clustering, seeding, fit, cuts, beam-quality windows, plots | you change the method |
| alignment | `config/alignment/` | per-chip constants, stave moves (`stavepivot`, `delta*`), global corrections, alignment-fit settings | an alignment is done |
| run catalog | `config/runs/` | run number -> input file, event range, description; overrides for all its runs or for one run | runs are taken |
| job | `config/jobs/` | which layers and catalog, the default runs, and this job's own overrides | you set up a task |
| BDT spec | `config/bdt/` | an E320 dark-current BDT: its samples (jobs and runs), inputs and working points ([bdt.md](bdt.md)) | a BDT is trained |

All of them are TOML files with `[SECTION]` tables, named as in the old `.txt` configs (`[RUN]`, `[FIT]`,
`[CUTS]`, ...). A key may only appear in the section the schema gives it. An unknown key is an error, so a typo
cannot pass unnoticed.

### Priority

For each key the value is taken from, in increasing priority:

1. the layers, in the order the job lists them (normally setup, profile, alignment);
2. the catalog-wide `[overrides.SECTION]` tables of the run catalog;
3. the run's own `[runs.N.overrides.SECTION]` tables;
4. the job's own `[SECTION]` tables;
5. `--set SECTION.key=value` on the command line.

Tables such as `misalignment` or `deltax` are replaced whole, never merged key by key: what you see in the file
that wins is the complete value. A key that no layer sets takes the schema default. A required key with no value is
an error that names the key.

`wtracker config show JOB --run N --sources` prints each value with the file it came from.

### Per-run keys

`inputfile`, `first2process` and `nmax2process` belong to the run, not to a layer. They come from the catalog
and cannot be set in a layer: the loader refuses that, because it was the source of the old comment/uncomment
editing. On the command line `--set RUN.nmax2process=100`, or the commands' `--first`/`--nmax` options, change them
for one invocation.

### Run catalogs

```toml
[catalog]
name = "eli_cosmics_dec2025"
facility = "ELI-NP"     # a label only (the job's RUN.facility decides)
# optional: build the file name from the run number when an entry has no file
data_dir = "data/eli_cosmics_Dec2025_synced_wmatmap_2200MeV/runs"
file_pattern = "tree_Run{run}.root"

[runs.53]
file = "data/eli_cosmics_Dec2025_synced_wmatmap_2200MeV/runs/tree_Run53.root"   # relative to data_root
first2process = 0
nmax2process = 0          # 0 = all events
description = "Run 53 FULL"

[overrides.BEAMQUALITY]            # for every run of this catalog, unless the run says otherwise
pmt3060 = [1.0, 15.0, 0.01]

[runs.951.overrides.BEAMQUALITY]   # values only this run needs
pmt3060 = [1.0, 7.0, 0.01]
```

Paths are relative to `data_root` (see `local.example.toml`), so the same catalog works on every machine.

### Facilities

`RUN.facility` (set in the setup, or in a job) names a table of [config/facilities.toml](../config/facilities.toml),
or one of its aliases (`ELI` is the old name of `ELI-NP`). The table holds what the code does differently for a
facility; the geometry itself stays in the setup. The code asks these properties, never the facility's name:

| key | what it switches | E320 | ELI-NP | WLAB |
|---|---|---|---|---|
| `beam_line` | global y/z offsets with the beam pipe, box and window (needs `[DIPOLE]`, `world_yZero2PipeTop`); EPICS accelerator data and magnets; beam quality, BPMs, the dark-current BDT; the dipole/window and theta2 pages; window and pipe in the displays of beam runs | yes | no | no |
| `chip_pads`, `chip_grid` | per-chip pages: the chips in the setup's order, or a fixed grid with ALPIDE_n on pad n+1 | order | number, 5x2 | order |
| `track_slopes_x`, `_y` | the slope axes of the residual-vs-slope histograms | ±0.015, 0-0.05 | ±0.25, ±0.45 | ±0.25, ±0.45 |
| `material_layers` | the default of `FIT.fit_material_layers` (the carrier boards in the fit) | off | on | on |
| `boards_in_displays` | the carrier boards in the event displays | cosmics | always | always |
| `wall_page` | the tracks extrapolated to the wall upstream (z = -1000 mm) | no | yes | no |
| `run_digits` | the run folders: `run_` + the number padded to (below 1000, from 1000) digits | 7, 7 | 9, 10 | 7, 7 |

The editor's stave-alignment step needs no property: it is offered when the setup has two staves or more.

To add a facility (e.g. ELI-BL): copy a table in `config/facilities.toml`, rename it, set every key (the file's
header explains each), then set `RUN.facility` in the setup of its jobs. The web editor offers the facilities of the
file in the `facility` key. A config folder of its own (`wtracker web --config-dir`) may have its own
`facilities.toml`; without one, the repository's is used.

### Keys a job may leave out

Some keys describe hardware or cuts that only one facility has. A job may leave them out; the code then does not
use them.

The vacuum exit window and the beam pipe of E320 are the `WORLD.world_*` keys (`world_zWindow`, `world_xWindow`,
`world_yWindowMin`, `world_xWindowWidth`, `world_yWindowHeight`, `world_Rpipe`, `world_yMidWin2PipeCenter`,
`world_yZero2PipeTop`). Without the five window keys there is no window: it is not drawn, the window-plane
histograms stay empty and their page is not made, and `cut_windowaprtr` cannot be switched on. The window keys go
together: setting only some of them is an error. Without `world_Rpipe` the event displays draw no beam pipe. The
displays of E320 cosmics draw neither the window nor the pipe; they draw the carrier boards (the `fit_board_*` keys)
as the ELI-NP ones do, in a box fitted to the boards (the E320 world is the beam line's). A facility with the beam
line (E320) always needs `world_yZero2PipeTop`, because it is part of the global y offset. The ELI-NP setups leave all
of them out.

The dipole of the E320 beam line is the twelve `[DIPOLE]` keys (field, length, the dipole-exit and flange planes
and apertures). They go together: all twelve or none. Without them there is no dipole: no dipole-exit or flange
point on the tracks, no histograms or pages of those planes, no momentum from the bend, and the cuts at the dipole
exit (`cut_dipoleaprtr`, `cut_flangeaprtr`, `cut_spot`, `cut_strip`) cannot
be used. A facility with the beam line (E320) always needs them. The ELI-NP setups leave them out.

`[BEAMQUALITY]` (the E320 beam-quality windows and directions) and `[NOISE]` (`pTrim`, `zeroSupp`, `nSigma`: the
threshold that turns the noise scan into the noise mask) are optional too, each all or none. Only
`wtracker e320 beam-quality` reads `[BEAMQUALITY]`, so cosmics can leave it out (`maxocc` keeps its default). `[NOISE]`
is needed when the mask is applied (`RUN.skipmasking = false`, as in the ELI cosmics) and by `wtracker noise`; the
beam profiles skip the mask and can leave it out. Without them, those steps stop with a message saying what is missing.

The stave-to-stave alignment keys (`stavepivot`, `deltax` ... `deltathetaz`) have defaults per stave: a stave that is
not listed does not move (0), and a stave without a pivot turns about its centre (the mean `rdetectors` of its chips,
which is what the ELI layers set). The editor shows every stave with these values.

A cut that a job may leave out has a switch and parameters. The switch (`cut_spot`, `cut_RoI_btrfly`, ...) is off
when it is absent, and the cut is applied only when the switch is on. Its parameters are needed only then; a switch
that is on without them is an error naming the missing keys:

| switch | parameters it needs when on |
|---|---|
| `cut_windowaprtr` | the five `WORLD.world_*Window*` keys |
| `cut_flangeaprtr` | `DIPOLE.zFlangeExit`, `xFlangeMin`, `xFlangeMax`, `yFlangeMin`, `yFlangeMax` |
| `cut_dipoleaprtr` | `DIPOLE.zDipoleExit`, `xDipoleExitMin`, `xDipoleExitMax`, `yDipoleExitMin`, `yDipoleExitMax` |
| `cut_dk_algn`, `cut_antidk_algn` | `cut_dk_algn_det`, `cut_dk_algn_dxmin`, `_dxmax`, `_dymin`, `_dymax` |
| `cut_RoI_spot` | `cut_RoI_spot_xcenter`, `_ycenter`, `_radius_x`, `_radius_y`, `_theta_deg` |
| `cut_RoI_btrfly` | `cut_RoI_btrfly_xcenter`, `_ycenter`, `_shrt_radius`, `_theta_deg`, `_theta_curv` |
| `cut_theta2` | `cut_theta2_max` |
| `cut_spot` | `cut_spot_radius_x`, `_radius_y`, `_xcenter`, `_ycenter`, and the dipole |
| `cut_strip` | `cut_strip_xcenter`, `_ycenter`, `_xwidth`, `_ywidth`, and the dipole |

`cut_RoI_btrfly_long_radius` is not read by the code and may always be left out.
`cut_chi2dof`, `cut_maxcls` and the `cut_allow_*` switches are always needed.

`CUTS.cuts` lists the cut-flow stages that the reconstruction counts in `h_cutflow`, in order: All, BeamQC, 0Err,
Non-empty, N_{hits/lyr}>0, N_{hits/lyr}^{ROI}>0, N_{cls/lyr}>0, N_{seeds}>0, Fitted, #chi^{2}/N_{DoF}#leqX, Geo,
Btrfly. A stage left out of the list is not counted; an unknown stage is an error. The butterfly cut needs its
Btrfly stage: with `cut_RoI_btrfly` on and no Btrfly stage the configuration is refused. The ELI profiles leave out
the Btrfly stage and every cut they do not use, with its parameters.

**Is there already a key for it?** Search [config/keys.toml](../config/keys.toml) (or
[configuration.md](configuration.md)) before adding a key to a file by hand.

## Everyday recipes

**Run a job on some runs.** The processing commands take a run list, `--run 1,2,4-8,11-15` (`A-B`: every run
from A to B), or `--run all` (the job's list, also the default), so there is nothing to comment out. The rules are in
[Choosing the runs](quick_operation.md#choosing-the-runs).
`wtracker runs list JOB` shows what a job covers. `--first` and `--nmax` choose the entries for one try without
touching the catalog.

**Try a different value once.** Use `--set FIT.fit_theta2_pMeV=1000`. Nothing is edited.

**Make a variant of a job.** In the editor (`wtracker web`): change the keys and "save as a new job". By hand: copy
the job file and add the differences as `[SECTION]` tables in it. The layers stay shared:

```toml
[job]
name = "eli_cosmics_2200MeV_loosechi2"
layers = ["../setups/eli_cosmics_dec2025.toml", "../profiles/eli_cosmics.toml", "../alignment/eli_cosmics_dec2025_synced_wmatmap_2200MeV.toml"]
catalog = "../runs/eli_cosmics_dec2025_synced_wmatmap_2200MeV.toml"
runs = [53, 54, 55]

[CUTS]
cut_chi2dof = [0.001, 10.0]
```

**A new alignment.** `wtracker align chips` (or `align staves`) writes the fitted layer into its output folder.
`wtracker align adopt LAYER JOB --in-place` makes it the job's next alignment iteration N: the layer goes to
`config/alignment/JOB/iterN.toml`, the job file is pointed at it (`[job] alignment_iteration = N`) after a backup,
and the job's next fits and combined pages go into `iterN/` subfolders of its output, so the iterations of one job
stay in one job file and one output folder. Only a fit made at the job's iteration now, and not adopted before, is
taken. `wtracker align rollback JOB --to K` sets the job back to its iteration K (e.g. after a mistake): its
alignment layer and `alignment_iteration` change (nothing else of the job file), and everything the later iterations
made is deleted: their layers in `config/alignment/JOB/` (a copy goes to `config/.backup/`) and their
`alignment/iterN/` and `combine/iterN/` output folders, so the next adopt is K + 1 again (`--dry-run` lists it all
first). Layers that git tracks are also removed in git: their removal is staged, and the next commit (with the job
file, e.g. `git commit -a`) records it; git's history keeps the old versions. The first line of an adopted layer names
the fit it came from relative to the output folder (`<output_root>/JOB/alignment/...`), so no machine's folders end up
in git. The fitted layer ends with a comment block holding everything the fit printed: the tracks used and the cuts
that selected them, each Migrad start (cost evaluations, validity), the Minuit status of the best minimum (EDM,
covariance quality, parameters at a limit), the parameters and their Hesse errors, the weak modes, and a table per chip
of this fit's increment +- its error next to the new constant (`align staves` likewise keeps its printout); adopt
copies it into the job's `iterN.toml`. Only the constants are read by the later steps.
`wtracker align adopt LAYER JOB --as NEW` instead installs it as
`config/alignment/NEW.toml` with a new job `NEW` that uses it. Old alignment files are never edited, so every result
stays reproducible (see [flow.md](flow.md#the-alignment-loop)).

**New runs.** Add `[runs.N]` entries to the campaign's catalog (or set `data_dir` and `file_pattern` in its
`[catalog]` table, e.g. `file_pattern = "tree_Run{run}.root"`, and list only the run numbers).

**A new campaign: "+ New job" in the editor.** Next to the title of `wtracker web`. Give the name and pick a job to
start from; that fills every choice, and each can be changed:

- each layer (setup, profile, alignment) is either an existing file used as it is (shared), or a new file
  `<folder>/<name>.toml` made block by block. A block is one `[SECTION]` of the layer; it is copied whole from a file
  of that layer that has it (the list offers only those). A needed block (one with required keys) must get values; an
  optional block (`[DIPOLE]`, `[BEAMQUALITY]`, `[NOISE]`, the setup's `[FIT]` material, `[PLOT]`) can be
  left out. Blocks without required keys can also take the schema defaults; the alignment blocks can be "all zero (no
  alignment assumed)": every chip constant (dx, dy, dz, theta, tiltx, tilty) and stave move 0, the stave pivots at
  the stave centres, all of `[GLOBALIGNMENT]` 0. A block
  that the run catalog's overrides set (the E320 `[BEAMQUALITY]` windows) can be left to the catalog;
- the run catalog is an existing one (the job's runs chosen from it), or a new `runs/<name>.toml`: the folder of the
  raw files (relative to `data_root`), their name with `{run}`, the runs (or none yet: add them in the Runs panel),
  and optionally the catalog-wide overrides of an existing catalog.

"Check and show the files" shows what would be written. "Create the job" writes the files only if the new job
resolves for each of its runs, never overwrites a file, and then opens the job. Example: an ELI job with a dipole =
start from the ELI beam job and take `[DIPOLE]` from an E320 setup. Later edits in the editor go into the job file,
and edits of the alignment constants into the job's alignment file (see below); to change a new setup or profile
itself, edit its file (it is yours, no other job uses it).

**Check everything still resolves.** `wtracker config validate JOB --all-runs`.

## The web editor

```bash
wtracker web            # then open http://127.0.0.1:8765 (only this machine can reach it); Ctrl-C or the page's Exit button stops it
```

1. Pick a job in the menu at the top. The page shows the job's layers, catalog and runs, the commands of its chain
   (with copy and run buttons), and every key with its value, the file it comes from and its comment.
   The "Runs" field above the commands sets their `--run`: `all` (the job's run list, the default) or a list like
   `943,945-951` (A-B: every run from A to B; every run must be in the job's catalog, as on the command line). The
   page remembers it per job. The beam-quality and noise-scan steps say, for those runs, whether reco already finds
   their output (in the job's own run folder, in an `inputs_from` job's, or at the old location): a green dot when
   it exists for all of them (skip the step), orange when for some ("only the missing runs" puts those in the field),
   red when it is missing, and "not needed" when the job does not use it (MC, `checkbadtriggers` off, `skipmasking`
   on). The beam-quality step is listed only for E320 beam jobs, the noise scan for cosmics jobs and for any job
   that applies the noise mask. The step's own command refuses a run that has the file in the job's own folder;
   there the step offers "redo (--force)", which adds `--force` to the command (the file is made again and
   replaced; the tick clears once the command starts, or when the job, the runs or the --set values change).
   A step that made PDFs opens them in a new tab: with "pdf" next to its command when there is one, else from the
   list "PDFs" under the command (one entry per run and page, or per folder for combine and the alignment) with
   "open". The runs are those of the runs field; the editor serves the PDFs of the output folder only.
   "combine runs" (`wtracker combine`, after the analysis) puts the selected tracks of the runs together with the
   [CUTS] applied again and draws them (residuals, pulls, chi2/dof, occupancies) without any fit: the plotting part of
   the chip alignment on its own. Its field "cuts for this step and the fits" takes `CUTS.key=value` lines, added as
   `--set` to combine runs and to the chip and stave alignment rows only: the job file, the reconstruction and the
   analysis stay as they are. These steps read the tracks the analysis kept, so the cuts can only be narrowed: a
   wider one (or a change of a cut that acts in the analysis only: shared clusters, tracks per tunnel, the BDT)
   blocks the rows and says to rerun the analysis. The analysis records its cuts in
   `config_used/<stem>_analysis.json`; an analysis made before 24 Dec 2026 has no record, and the card compares with
   the reconstruction's cuts instead and only warns. A cosmics job does not list the butterfly keys (a beam shape;
   it cannot switch the cut on), nor does it or any non-E320 job list `[BEAMQUALITY]`; a beam job does not list `[NOISE]` (beam runs skip the mask).
   Either block is listed anyway when the job sets it.
   "chip alignment" has a tick box per chip for the reference chips (`--ref`, held fixed in the fit; remembered per
   job). With none ticked, the tracks do not fix the telescope's overall shift, rotation and z, and tilts cannot be
   fitted, so tick one (usually ALPIDE_0). "adopt alignment" lists the fitted layers in the job's output (newest
   first) and installs the chosen one either into the job itself, as its next alignment iteration (`--in-place`: the
   job file is backed up and pointed at `alignment/<job>/iter<N>.toml`; refused while a command of the job runs or
   with unsaved changes), or as a new job (`--as NAME`, default `<job>_iter<k>`). The page reloads the job when it
   is done. Its note says what the chosen layer was fitted on (step, runs, job and iteration, cuts changed for
   the fit), and each layer of the list says whether it was fitted at an iteration or adopted as one already. Into
   the job, only a fit made at the job's iteration now and not adopted before is taken (the newest such one is
   chosen by default); for the others the row says why and how to go to the right iteration. "roll back
   alignment" sets the job back to an earlier iteration (`wtracker align rollback`; the list shows each with the
   fit it came from) and lists what it deletes: the layers and the alignment/ and combine/ outputs of the later
   iterations. Only the job's alignment layer and `alignment_iteration` change; the job file is backed up first.
   The banner "The commands for this job" says which alignment the job runs on: its own iteration N, or the layer
   of another job (an ELI beam job on the alignment of the ELI cosmics, for example). The box under it lists the
   four parts of the constants (single-stave: the chips' dx, dy, dz, theta; cross-staves: the rigid move of a stave;
   tilts: tiltx, tilty; global: GLOBALIGNMENT) with their present value and the layer and step that set them, and
   the chain of layers behind the job's one (newest first: adopted fit, new job from, import, edit in the web),
   read from the layer headers. Fits made since 24 Dec 2026 record their job, iteration, runs and cuts in the
   header (`# fit: {...}`); older ones give what their header says. A job file whose `alignment_iteration` and
   alignment layer disagree (edited by hand) is flagged there in red, with the rollback that sets it right.
   The "--set" box under it takes values to try without changing the job, one `SECTION.key=value` per line
   (`RUN.nmax2process=1000` for a quick test, `CUTS.cut_chi2dof=[0.2, 1.0]`, ...): each is checked against the
   job for every run and added as `--set` to every command but the event displays.
   Each step shows where the job is, for the runs of the field, from the files in its output: a green bar with the
   time of the step's newest output when it is done, orange when it is to redo (older than what it reads, made with
   another alignment, or for other runs), blue with "next" on the first step still to do, "last run" on the step
   with the newest output, a pulsing bar while a command of the step runs here, and a red line when the last one
   started here failed.
   "▶ run" starts a command of the chain as shown (the saved job file, the runs and the --set values), after a
   confirmation, and shows its output in a panel under the commands while it runs, with a Stop button. Only the
   commands of the chain can be started this way, never a typed command line. Each command runs in the repository
   folder, as if pasted into a terminal there, and its full output also goes to
   `<output_root>/logs/web/<job>_<step>_<date>_<time>.log`. Stopping `wtracker web` (Ctrl-C, or Exit at the top right of the page, which asks first) stops the commands it
   started. A server started with `--output-root` gives that folder to the commands too.
   "layout" at the top right arranges the page: one column, or two (the job, its runs, the commands and their
   output on the left; the keys and the earlier versions on the right, ~1/3 of the width, the bar between them
   drags), with the right column scrolling on its own or as tabs. The choice is kept in the browser; below 1000 px
   of width the page is one column. Key names and the "from" column never break: a section too wide for its column
   scrolls left-right as a whole (its header with it).
2. **Which run.** Edits go into the job file and apply to every run of the job. The run chosen at the top only
   changes what is shown for the few keys that the catalog sets per run (their "from" says `catalog run N`). Editing
   such a key sets it in the job for ALL its runs; the page says so next to the key.
3. The keys are grouped in sections, each with its own colour. A section opens and closes with a click on its name;
   the geometry-like ones (VTX, CLUSTER, WORLD, DETECTOR, GLOBALIGNMENT, DIPOLE, TRANSFORMATIONS, ...) start
   closed, and the browser remembers what you open or close. Inside a section, keys with a common name prefix are
   bundled in a group that opens and closes too (in CUTS: `cut_dk*, cut_antidk*`, `cut_ROI*`, `cut_RoI_spot*`,
   `cut_RoI_btrfly*`, `cut_spot*`, `cut_strip*`, ...); the rule is `key_groups` in `config/schema.py`. Filter the keys by name or comment ("only keys set in
   a file" hides the defaults); "Hide the comments" folds the comment column to the right (the comment is then on the
   key's tooltip).
4. Change values. Every change is checked at once against the schema and the job (errors in red; changed keys
   highlighted, with the old value). Per-run keys are read only (they come from the run catalog). The alignment
   constants can be edited: `misalignment` in a table per chip (dx, dy, dz in mm; theta, tiltx, tilty in rad; dz and
   the tilts may be left empty), the stave keys per stave, `[GLOBALIGNMENT]` like any key. "show the numbers with"
   above the table picks how the constants and stave moves are shown: every digit, a fixed number of decimals, or
   scientific with N significant digits (remembered in the browser). It changes the display only: the files keep
   every digit, a cell shows the full value while it is edited (and in its tooltip), and only the cells you edit
   change.
5. Save. "Save as a new job" writes `config/jobs/<name>.toml`: the job with your changes as its own tables, reading
   the noise scans and bad-trigger lists of the old job. "Save into this job" edits the job file; for a job that
   already has outputs it needs the confirmation box, since those outputs were made with the old values. Nothing is
   written unless the job resolves for all its runs. A shared setup or profile is never changed.
   Alignment constants stay in an alignment layer, so that `align adopt` can replace it later (a value in the job file
   would hide the adopted layer). They go into the job's own alignment file, one the editor made for this job and no
   other job uses, edited in place (backed up). Otherwise they go into a new `alignment/<job>.toml` (or
   `<job>_edited.toml` when that name is taken, e.g. by a fitted layer): a copy of the current layer with the changes,
   which the job then uses. A shared or fitted alignment file is never changed. The save bar says where the changes
   go.

**Adding runs** (e.g. during data taking, as runs end): open "Runs". It lists the catalog's runs and the raw files
found next to them (same folder, same name form) that are not in the catalog yet; tick them and "Add the checked
runs", or add one by hand (run number; the file is filled in when it can be found). This appends a `[runs.N]` entry
to the catalog (existing entries are never changed) and puts N in the job's run list. From a terminal, e.g. in a
loop at the beam: `wtracker runs add JOB --new`, or `wtracker runs add JOB --run 1272 [--file F]`.

**Removing runs.** "remove" next to a run takes it out of the job's run list; its catalog entry stays. A run that no
job lists any more gets "delete from the catalog", which removes its `[runs.N]` entry (with its per-run settings).
That is refused, with the reason on the button, while another job lists the run or a job of the catalog has outputs
of it: those outputs were made with the entry. From a terminal: `wtracker runs remove JOB --run 1272
[--from-catalog]`. Both files are backed up first.

**Backups.** Before the editor or `wtracker runs add`/`remove` changes a file, the old version goes to
`config/.backup/` (e.g. `.backup/jobs/<job>.20261221-153012.toml`; never deleted, not in git). "Earlier versions" on
the page lists them for the job, its catalog and its alignment file, with a restore button (the version replaced is
kept too). The lasting history is
git: commit `config/` after a session of changes, so the group shares them and every version stays recoverable.

Then run the commands shown on the page. The files stay plain TOML, so you can also edit them by hand.

## Adding a new key (developers)

1. Add a `_k(...)` entry to `SCHEMA` in `src/wtracker/config/schema.py`: section, name, type, layer, default (leave
   it out if the key is required) and a one-sentence description.
2. If the code needs a derived value, compute it in `resolve.build_map`. Input checks go in `resolve.check`.
3. Run `wtracker config docs --out docs/configuration.md` and the tests.

A new optional key with a default needs no change to existing config files.

## Importing an old `.txt` config

```bash
wtracker config import-legacy /path/to/old/conf/config_X.txt --name my_job \
    [--setup NAME --profile NAME --alignment NAME --catalog NAME --runs 53,54]
```

This turns every `# ### begin N` block into a catalog entry; what the block changes, beyond the per-run keys,
becomes that run's overrides. A block that was left uncommented is recognized and re-commented first. Files with
identical content are reused, and a different file with the same name is an error unless you pass `--overwrite`.

The curated configs in `config/` were made with `tools/import_legacy_configs.py`, which also shares one
profile per campaign: the keys where a job differs go into the job file. A key that some of the job's runs also
override goes into the catalog's `[overrides.SECTION]` instead, so the run's value still wins. Six old configs
predate keys that the code now requires. They were imported with those keys set to the values that reproduce the
earlier behaviour, and each such job lists them in `filled_keys` (see `docs/dev/porting_status.md`). `tests/legacy/test_curated_configs.py`
checks that every run of every curated job gives exactly the map the old `tracker_lib/config.py` gave.
