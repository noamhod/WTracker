# The dark-current BDT (E320)

A boosted-decision-tree classifier that separates the beam's tracks from the dark-current tracks of the E320
June 2026 data. It ports the final scheme of the dark-current study (`studies/darkcurrent/bdt_final.py`, written
up in the dkstudy note). Three parts:

- a **spec** in `config/bdt/<name>.toml`: the samples, the inputs, the base selection, the working points;
- **`wtracker bdt features | train | test | validate | plot SPEC`**: training, testing, validation and plots,
  written to `<output_root>/bdt/<name>/`;
- the **cut** in the analysis, `CUTS.cut_bdt` (with `cut_bdt_model` and `cut_bdt_wp`).

## What the BDT is

- **Training on data only.** The signal is Run943 (foil in, beam on). The background is Runs 934-939 (foil out,
  beam on), which is the dark current behind the foil-out beamline. Run940 (beam off) is never trained on: it is
  the independent test.
- **The MC only where truth is needed.** The signal MC sets the working points. The background MC (beam off and
  beam on) validates.
- **Inputs:** the six raw track parameters, with no per-run calibration:
  - `xD`, `yD`: the track at the dipole exit [mm];
  - `thx`, `thy`: the angles in xz and yz [mrad];
  - `x0`, `y0`: the track at the first chip [mm].

  The positions have the global alignment applied. chi2/dof is not an input: trained on data, the BDT would learn
  "high chi2/dof = signal" from Run943's high-occupancy fakes.
- **Base selection:** the analysis selection with the chi2/dof window open, the largest cluster at most 4 pixels
  and no butterfly. That is: a successful fit, the cluster size, the geometric acceptance, one track per Hough
  tunnel, and the job's rule for shared clusters.
- **Folds:** fold k holds the tracks whose trigger number % 5 == k. Model k is trained on the other four folds.
  Every track is scored by the one model of its own fold, so a training track is always scored by a model that
  never saw its trigger ("out-of-fold"), and all samples share one score scale.
- **Score:** the probability of background. The cut keeps the tracks with score <= threshold.
- **Working point:** the fraction of the signal the BDT cut alone keeps. With an MC signal sample it is measured
  on the MC core particles (population 0) that cross all five planes and that the base selection finds; each
  particle counts once, through its best track. `cut_bdt_wp = 0.10` keeps 10% of them. Any value in (0, 1] works:
  the model stores the whole efficiency curve.
- **Tied to one Hough binning.** The seeding sculpts the reconstructed beam core differently at every binning, so
  a model only applies to tracks reconstructed with the settings it was trained with: the seeding (`SEED`, above
  all `seed_nbins_*`), the geometry and alignment, the chips and the fit method.

## The June 2026 model

Spec: `config/bdt/e320_jun2026_darkcurrent_HT1500.toml`. Its jobs, all with the June 2026 alignment and all 16
`seed_nbins_*` at 1500:

| sample | role | job | runs |
|---|---|---|---|
| Run943 | signal | `e320_jun2026_HT1500` (its first 2000 entries) | 943 |
| Runs 934-939 | background | `e320_jun2026_bkg_HT1500` | 934, 936-939 |
| Run940 | test | `e320_jun2026_darkcurrent_HT1500` | 940 |
| MC signal | mc_signal | `e320_mc_jun2026_HT1500` | 60 |
| MC background, beam off / on | mc_background | `e320_mc_jun2026_HT1500` | 51 / 52 |

Each of these 10 runs resolves to exactly the configuration the study used (`studies/darkcurrent/conf/`).

The cut may be used only with the jobs `e320_jun2026` and `e320_jun2026_*` (`applies_to` in the spec): the June 10 2026 data. Among those, it is used only
where the reconstruction matches the training (HT1500 and the June 2026 alignment). `e320_jun2026`, for
example, runs at HT2500 and is refused with the differing keys named. For another binning, write a spec with
jobs at that binning and train it (see below).

## From the raw data to the cut

The raw files are found below `data_root` as the catalogs say: `data/e320_prototype_beam_Jun102026_*/runs/` for
the data and `data/e320_dkstudy/*_misaligned_wbkg/runs/` for the MC.

```bash
# 1. the bad-trigger lists, with the beam-quality cuts of these jobs (only the PMT3060 window for Run943)
wtracker e320 beam-quality e320_jun2026_HT1500 --run 943
wtracker e320 beam-quality e320_jun2026_bkg_HT1500 --run all
wtracker e320 beam-quality e320_jun2026_darkcurrent_HT1500 --run 940
# 2. the MC (once): the generator configs are in config/mc/
wtracker mc gen_E320_Jun2026_dk_signal_v5.json --job e320_mc_jun2026_HT1500 --out $DATA/data/e320_dkstudy/MC943v5/runs/tree_RunX.root
wtracker mc gen_E320_Jun2026_dk_bkg_off.json  --job e320_mc_jun2026_HT1500 --out $DATA/data/e320_dkstudy/MCBoff/runs/tree_RunX.root
wtracker mc gen_E320_Jun2026_dk_bkg_on.json   --job e320_mc_jun2026_HT1500 --out $DATA/data/e320_dkstudy/MCBon/runs/tree_RunX.root
# 3. the reconstruction
wtracker reco e320_jun2026_HT1500 --run 943
wtracker reco e320_jun2026_bkg_HT1500 --run all
wtracker reco e320_jun2026_darkcurrent_HT1500 --run 940
wtracker reco e320_mc_jun2026_HT1500 --run all
# 4. the BDT
wtracker bdt train    e320_jun2026_darkcurrent_HT1500     # features (cached) + fold models + working points
wtracker bdt test     e320_jun2026_darkcurrent_HT1500     # the data tables
wtracker bdt validate e320_jun2026_darkcurrent_HT1500     # the MC tables
wtracker bdt plot     e320_jun2026_darkcurrent_HT1500     # the PDF
# 5. the cut
wtracker analyze e320_jun2026_HT1500 --run 943 --set CUTS.cut_bdt=true --set CUTS.cut_bdt_wp=0.10
```

`$DATA` is your `data_root`. The generator tags the folder `_misaligned_wbkg` and writes the run number into the
file name, giving the paths the MC catalog expects.

## The commands

| command | what it does | writes to `<output_root>/bdt/<name>/` |
|---|---|---|
| `wtracker bdt features SPEC [--force]` | one pass over each run's event files: the base-selected tracks, all inputs, the butterfly flag and, for the MC, the truth match | `features/<job>_run<N>.npz` |
| `wtracker bdt train SPEC [--force]` | the features (if missing), the fold models, the working points, the scores of every sample | `model.pkl`, `scores.pkl` |
| `wtracker bdt test SPEC` | the data tables (below) | `test.txt`, `test.json` |
| `wtracker bdt validate SPEC` | the MC tables (below) | `validate.txt`, `validate.json` |
| `wtracker bdt plot SPEC` | inputs, scores, ROC curves, rates at the working points | `<name>_plots.pdf` |

`--force` extracts the features again, e.g. after a new reconstruction.

- **test** (data):
  - the AUCs (area under the ROC curve);
  - for every working point and every data sample (and its views, e.g. Run934 apart from Runs 936-939): the
    tracks kept, in % of the sample's base tracks and per good trigger, after the BDT alone, then
    chi2/dof < `chi2dof_after` (3), then the butterfly. The butterfly is the combine butterfly of Run943 (CUTS.combine_butterfly), for
    every sample. The training samples are shown out-of-fold;
  - the MC-free figure of merit: Run943 tracks per trigger at fixed Run940 rates.
- **validate** (MC):
  - the core efficiency, w.r.t. the baseline pool and overall;
  - the broad-population efficiency;
  - the background-MC rates;
  - the closure Run943 / (MC signal + MC beam-on background), per trigger;
  - AUCs;
  - data vs MC of every input and of the score: medians and the Kolmogorov-Smirnov distance.

## The cut in the analysis

`CUTS.cut_bdt = true`:

- **Where:** in `wtracker analyze`, after the one-track-per-tunnel and shared-cluster removal and before the
  butterfly.
- **The check first:** the model must exist (`<output_root>/bdt/<cut_bdt_model>/model.pkl`, or a path). The job
  must match `applies_to`, and its reconstruction settings must equal the training's. Otherwise the analysis
  stops and names the differing keys.
- **Output:** every track written to `<stem>_alltrks.pkl` gets `trk_bdt_score`. The log and the command's last
  line give the number of tracks that pass the BDT.
- **Configuration checks** (when the configuration is loaded, so also in `wtracker config validate` and the web
  editor): `cut_bdt` is refused for ELI, without a model, with a working point outside (0, 1], and for a job outside
  the `applies_to` of the model's spec (the June 2026 model: only `e320_jun2026` and `e320_jun2026_*`; not the
  Feb 2025 or MC jobs).

The three keys are in `[CUTS]` of the HT1500 jobs (off) and in the web editor (the `cut_bdt*` group).

## A model for another binning or campaign

Copy the spec, point its samples at jobs with the wanted settings, and set `name` and `applies_to`. Then
`wtracker bdt train` with the new spec. Without an MC signal sample, set `wp_reference = "signal"`: the working
points are then the fraction of the signal sample's base tracks kept (out-of-fold).

| spec key | meaning (default) |
|---|---|
| `name`, `description` | the model's name (the file name), what it is |
| `applies_to` | job-name patterns the cut may be used with |
| `inputs` | from `xD yD thx thy x0 y0 chi2dof maxcls` (the six raw track parameters) |
| `nfold` | folds by trigger number (5) |
| `working_points` | the efficiencies tabulated and plotted (95 ... 5%) |
| `wp_reference` | `mc_signal` (the MC core particles) or `signal` (the signal sample's tracks) |
| `mc_core_population` | the generator population that is the signal (0) |
| `chi2dof_after` | the chi2/dof cut applied after the BDT in the tables (3) |
| `fom_rates` | the rates of the first test sample for the MC-free figure of merit |
| `[bdt.base]` | `cut_chi2dof`, `cut_maxcls` of the base selection |
| `[bdt.model]` | the HistGradientBoostingClassifier settings (those of the study) |
| `[bdt.closure]` | `data` and `mc` sample labels |
| `[[sample]]` | `label`, `role` (signal, background, test, mc_signal, mc_background), `job`, `runs`, optional `views` |
