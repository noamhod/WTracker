# Quick operation guide

The full chain, command by command, for E320, ELI beam and ELI cosmics. What each step does and which files it reads
and writes is in [flow.md](flow.md).

## Before you start

```bash
cd WTracker
source .venv/bin/activate        # puts the wtracker command on PATH (not ROOT's own commands)
.venv/bin/python -c "from wtracker.io.rootenv import import_root; print(import_root().gROOT.GetVersion())"
wtracker web &
```

The second line checks that wtracker finds ROOT: it prints the ROOT version. wtracker finds ROOT's Python module by
itself, so it does not need `thisroot.sh`. The `root` command (the interactive ROOT prompt, for browsing the output
files) is a different matter: it is on PATH only after `source <ROOT>/bin/thisroot.sh` (see
[install.md](install.md#root)).

- `JOB` is a job name from `config/jobs/` (or a path to a job file). Without `--run`, a command runs on all the
  job's runs; `--run` picks runs from the job's catalog, e.g. `--run 1,2,4-8` (see
  [Choosing the runs](#choosing-the-runs)).
- The raw files are read where the catalog says (relative paths are below `data_root` of `local.toml`). Every output
  goes to `<output_root>/<JOB>/run_<N>/` (default `output_root`: `WTracker_data/` next to the repository).
- To try a value without editing anything: `--set SECTION.key=value` on any command. To change a job, use the
  editor: `wtracker web`, then open http://127.0.0.1:8765.
- `$OUT` below is your `output_root`. A fit writes the fitted constants to
  `$OUT/$JOB/alignment/<name>_ref<chips>/<name>_ref<chips>_alltrks_alignment.toml` (`<name>`: `--name`, default
  `chips`; below `alignment/iter<N>/` once the job has adopted N iterations in place) and prints the
  `wtracker align adopt ...` command as its last line: copy it and end it with `--in-place` (the job's next
  iteration) or `--as NEW` (a new job).
- `wtracker reco` prints one line per event with tracks (pixels, clusters, seeds, tracks; `-q` turns it off) and
  the seeder's "zero valid cells" note for each event without seeds.
- `wtracker combine $JOB` puts the selected tracks of the job's runs (or `--run N ...`) together and draws them:
  residuals, pulls, cluster sizes, occupancies, chi2/dof, as `alignment_fitter_multirun.py` did without the fit. It
  applies the job's `[CUTS]` again; try tighter ones (for this step only) with e.g.
  `--set 'CUTS.cut_chi2dof=[0.2, 2]'` and `--name tight`. Wider ones need a new analysis (combine refuses them). Output: `$OUT/$JOB/combine/<name>/` (default
  `combined`). The alignment fits use the same cuts and draw the same pages of the tracks they fit.
- Look before you run: `wtracker runs list JOB` (the runs and files), `wtracker config show JOB --key KEY --sources`
  (a value and the file it comes from).

The noise scans and bad-trigger lists that the old code made are found next to the raw files and used as they are.
Make new ones only for new runs or new settings: a new file in the job's run folder takes precedence.

## Choosing the runs

The same for every experiment and every command that processes runs (`noise`, `reco`, `analyze`, `summary`,
`combine`, `align chips`, `align staves`, `e320 beam-quality`, `e320 bpms`, `config validate`):

| you write | the command runs on |
|---|---|
| nothing | the job's run list: `runs = [...]` in the `[job]` table of `config/jobs/<JOB>.toml` |
| `--run all` | the same, said explicitly |
| `--run 7` | run 7 |
| `--run 1,2,4-8,11-15,20,21` | runs 1, 2, 4, 5, 6, 7, 8, 11, 12, 13, 14, 15, 20 and 21 |

- A list is comma-separated, with no spaces (or put it in quotes). `A-B` is every run from A to B, both included, and
  must go up (`8-4` is an error).
- The runs are processed in the order written, each once. `--run` can also be repeated: `--run 1-3 --run 7` is
  `--run 1-3,7`. `all` goes alone.
- Every run must be in the job's catalog (`config/runs/<catalog>.toml`). All of them are checked before the first
  one starts, so a typo or a gap in a range stops the command at once and names the missing runs; nothing has run
  yet. `wtracker runs list JOB` shows the catalog: the runs marked `*` are the job's run list.
- The catalog can hold more runs than the job's list (a catalog is shared by the jobs of a campaign). To run one of
  those, name it with `--run`. To make a run part of `all`, add it to the job's list: `wtracker runs add JOB --run N`
  (also in the web editor).
- `combine` and the alignment fits put all the runs given together; the other commands do one run after the other.
- A command that works on one run takes one number: `config show` and `mc` (`--run 7`; default: the job's first
  run).
- `wtracker runs add JOB --run 60-65` adds runs to the catalog and to the job's list (no `all` there).
  `wtracker runs remove JOB --run 62` takes a run out of the job's list again (`--from-catalog`: also out of the
  catalog, for a run no other job lists and without outputs).

## E320

```bash
JOB=e320_jun2026                                   # June 2026, the high-chi2/dof alignment

# 1. beam quality, once per run: the bad-trigger list (cuts in [BEAMQUALITY] of the run catalog)
wtracker e320 beam-quality $JOB --run 943          # -> run_0000943/beam_quality/tree_Run943_BadTriggers.pkl + plots
wtracker e320 bpms $JOB --run 943                  # optional: the BPM positions of the good triggers

# 2. reconstruction, quick look, analysis
wtracker reco $JOB --run 943                       # add --nmax 500 for a quick test; -q: no line per event
wtracker summary $JOB --run 943
wtracker analyze $JOB --run 943                    # -> tree_Run943_allplots.pdf (the Hough pages last), tree_Run943_alltrks.pkl
wtracker combine $JOB                              # all runs together -> combine/combined/combined_alltrks.pdf

# 3. alignment: fit, adopt into the job (its next iteration), reconstruct again, repeat
wtracker align chips $JOB --ref ALPIDE_0           # all the job's runs; its last line is the adopt command
wtracker align adopt $OUT/$JOB/alignment/chips_refALPIDE_0/chips_refALPIDE_0_alltrks_alignment.toml $JOB --in-place
wtracker reco $JOB && wtracker analyze $JOB && wtracker combine $JOB   # the result -> combine/iter1/combined/
wtracker align chips $JOB --ref ALPIDE_0           # the next fit -> alignment/iter1/chips_refALPIDE_0/
wtracker align rollback $JOB --to 0 --dry-run      # a mistake: what going back to iteration 0 deletes; then without --dry-run
```

`--in-place` keeps the iterations in one job: the layers in `config/alignment/$JOB/iter1.toml, iter2.toml, ...`, the
job file pointed at the latest (each earlier version in `config/.backup/jobs/`), and the fits and combined pages of
iteration N in `$OUT/$JOB/alignment/iterN/` and `$OUT/$JOB/combine/iterN/`. The fits refuse runs that were not
reconstructed and analysed again after an adopt. To keep the old job as it is instead, adopt as a new job:
`... $JOB --as ${JOB}_iter1` (it then reads the bad-trigger lists of `$JOB` through `inputs_from`, so step 1 is not
repeated).

The E320 jobs: `e320_feb2025`, `e320_feb2025_bkg`, `e320_nov2025`, `e320_mar2026`, `e320_jun2026`, `e320_jun2026_bkg`,
`e320_jun2026_darkcurrent`, and the MC `e320_mc_feb2025`, `e320_mc_jun2026`, `e320_mc_test`. The Feb 2025 and June 2026
data and all the MC use the high-chi2/dof-based alignment of their period (`config/alignment/e320_feb2025.toml`,
`e320_jun2026.toml`; each says how it was made and carries its iteration history). The MC is generated with the same
misalignment (`config/mc/gen_*.json`), so its reconstruction is aligned. To align from scratch, make a job whose
alignment layer has zero constants, with large cluster errors and a wide chi2 window.

The dark-current BDT (June 2026 data, HT1500 jobs only): train it once, then cut with it in `analyze`.
[bdt.md](bdt.md) has the whole chain, from the raw files and the MC to the cut.

```bash
wtracker bdt train e320_jun2026_darkcurrent_HT1500           # after the reco of its samples; also: test, validate, plot
wtracker analyze e320_jun2026_HT1500 --run 943 --set CUTS.cut_bdt=true --set CUTS.cut_bdt_wp=0.10
```

## ELI beam

No beam-quality step and no noise scan (`checkbadtriggers` and `skipmasking` are set in the ELI beam profile).

```bash
JOB=eli_beam_sep2026_merged                         # the merged runs

wtracker reco $JOB --run 1270
wtracker summary $JOB --run 1270
wtracker analyze $JOB --run 1270
wtracker combine $JOB --run 1270,1271              # the two runs together

wtracker align chips $JOB --ref ALPIDE_4
wtracker align adopt $OUT/$JOB/alignment/chips_refALPIDE_4/chips_refALPIDE_4_alltrks_alignment.toml $JOB --as ${JOB}_iter2
```

## ELI cosmics

```bash
JOB=eli_cosmics_dec2025_synced_wmatmap_2200MeV

# 0. once per raw file: synchronise the trigger counters of the two staves
wtracker eli sync /path/to/raw/tree_Run53.root /path/to/raw/tree_Run54.root --outdir /path/to/synced
#    then point the run catalog (config/runs/<catalog>.toml) at the synced files:
#    [catalog] data_dir = "/path/to/synced", file_pattern = "tree_Run{run}.root"  (or file = ... per run)

# 1. once per run: the noise scan (the noisy-pixel mask of the reconstruction)
wtracker noise $JOB --run 53                       # -> run_000000053/tree_Run53_noise.root
#    the file has the hit counts per pixel (h_noisescan_pix_occ_1D/2D_<chip>) and the same after the mask
#    (..._masked); `wtracker noise $JOB --add-masked` adds those to scans made before 23 Dec 2026, without scanning

# 2. reconstruction and analysis (cosmics are slow: use several workers)
wtracker reco $JOB --workers 10
wtracker analyze $JOB

# 3. the three alignment steps; adopt after each and continue with the new job
#    step 1: the chips of each stave, from the tracks on that stave only
wtracker align chips $JOB --ref ALPIDE_4 --name stave0 --set CUTS.combine_stave_tracks=single --set CUTS.combine_stave_id=0
wtracker align chips $JOB --ref ALPIDE_9 --name stave1 --set CUTS.combine_stave_tracks=single --set CUTS.combine_stave_id=1
#    step 2: stave 1 as a rigid body against stave 0, from the cross-stave tracks
wtracker align staves $JOB --stave 1
#    step 3: the per-chip tilts, from all tracks
wtracker align chips $JOB --ref ALPIDE_4 --name tilts --set ALIGNMENT.axes2align=xyzthetatiltxtilty
#    after each step:
wtracker align adopt <the .toml named on the last line of the fit> $JOB --as ${JOB}_step1
wtracker reco ${JOB}_step1 && wtracker analyze ${JOB}_step1 && wtracker combine ${JOB}_step1
```

The new job reads the noise scans of `$JOB` (`inputs_from`), so step 1 is not repeated. For the two stave fits of
step 1, adopt the first, then run the second on the new job.

## WLAB (the Weizmann lab)

```bash
# 0. once per raw file: the lab DAQ format (planes, no stave) -> the DetectorEvent format (stave 0, chip_id = plane)
wtracker wlab convert /path/to/lab/tree_Run2588.root --outdir /path/to/WData/input/data/<campaign>/runs
#    then the job reads them with RUN.facility = "WLAB" and RUN.detevtlib = "20251209"
```

## Simulation (fast MC)

```bash
wtracker mc gen_E320_smoketest.json --job e320_mc_test --nevents 100   # generator configs: config/mc/
#    -> <output_root>/mc/...root; point the MC job's catalog at it (the command prints how), then:
wtracker reco e320_mc_test && wtracker analyze e320_mc_test
```

The E320 generator configs carry the chip's FR-4 carrier board (`"chip_board": {"name": "FR4", "thickness_mm": 1.6,
"X0_mm": 178.7, "rows": [427, 511]}`): a particle crossing a chip on those readout rows scatters on the board too, as
the reconstruction's `fit_material_extra`/`fit_material_rows` assume. Without the key there is no board (the samples
before 23 Dec 2026; the catalogs now point at the `_fr4` files made with the same seeds).

## Options worth knowing

| what | how |
|---|---|
| a quick test on a few events | `--nmax 500` (reco, noise, analyze), `--first F` |
| several runs in one command | `--run 1,2,4-8` or `--run all` (any command; without `--run`: all the job's runs; see [Choosing the runs](#choosing-the-runs)) |
| add new runs to a job (data taking) | `wtracker runs add $JOB --new` (the raw files next to the catalog's), or "Runs" in `wtracker web` |
| take runs out of a job | `wtracker runs remove $JOB --run N [--from-catalog]`, or "remove" in "Runs" of `wtracker web` |
| tighter cuts for the combined plots or the alignment | `--set 'CUTS.cut_chi2dof=[0.2, 2]'`, `CUTS.cut_maxcls`, ... ([CUTS](configuration.md#cuts)); only narrower than the analysis |
| the Kalman fit after the main fit | `--set FIT.fit_kalman=1` on reco (or on analyze alone): `<run>_kalman.pdf` |
| keep the pixels of the clusters, for the event displays | `--set RUN.saveprimitive_pixels=1` on reco |
| browse the event displays: a list with filters, the display of the event clicked (also from a phone on the same network) | `wtracker displays serve $JOB` (all its runs; `--run 1306,1308` for some), or open `event_displays/index.html` of a run, or the "open" button of the event displays row in `wtracker web` (a new tab) |
| check that a job resolves for all its runs | `wtracker config validate $JOB` |
| the tests | `python -m pytest -m "not slow"` (fast), `python -m pytest` (everything, about 25 min) |
