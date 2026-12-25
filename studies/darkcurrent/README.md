# Dark-current suppression study (Run940 vs signal runs)

Side study. Nothing here touches the two production configs
(`conf/config_beam_data_E320_prototype_tracker_Jun102026_{alignment,darkcurrent_Run940}.txt`).

## Layout

| path | what |
|---|---|
| `mkconf.py` | builds a side config from the Run940 template: `python dkstudy/mkconf.py OUT RUN VARIANT key=val ...` (`HT=N` sets all 16 `seed_nbins_*`) |
| `runvariant.sh` | reconstructs + extracts a list of runs for one variant |
| `extract.py` | one pass over the event pickles -> compact per-track records in `feat/` |
| `evaluate.py` | reproduces pickle_analyzer's selection order on the records |
| `table.py`, `cutsets.py` | per-run figure of merit and the candidate cut sets |
| `phasecut.py` | the per-run 4D beam phase-space cut |
| `htscan.py`, `compare.py`, `companions.py` | the HT scan, distributions/envelopes, the companion-hit test |
| `conf/`, `logs/`, `feat/` | side configs, logs, extracted features |

Data goes to `data/e320_dkstudy/<VARIANT>/runs/`. The path must contain `e320`:
`config.py` detects the setup from the `inputfile` string.

## Validation

`evaluate.py` matches `pickle_analyzer.py` exactly on Run940 HT1250: 843 butterfly tracks over 3362
good triggers at every stage it reports.

## Conventions

- Run940 uses the butterfly in its own config; signal runs use the `butterfly` dict read out of
  `scripts/alignment_fitter_multirun.py` at run time, so it cannot drift.
- The phase-space cut calibrates each signal run's beam ellipse on that run; Run940 borrows
  Run943's (identical dipole and XCOR settings).
- Signal runs other than 943 were reconstructed on their first 2000 triggers.

## BDTs (Run943 vs Run940)

| path | what |
|---|---|
| `bdt_nobf.py` | trained without the butterfly; variants V1-V6. `DKCHI2=wide` opens the chi2/dof window (outputs `_wide`) |
| `plot_bdt_nobf.py [V]` | inputs, per-plane cluster extents, score, overall efficiency for variant V (default V5) |
| `nn.py` | small MLP vs the BDT on the same folds (engineered and raw inputs) |

## Run943-like MC (`mc/`)

| path | what |
|---|---|
| `mc/gen_MC943.json` | production generator json: high-chi2 misalignment, beam tuned to Run943, background ~ particles |
| `mc/run_mc.sh GEN CONF TAG` | generate + reconstruct + extract one sample; `mc/run_ht.sh H...` re-reconstructs it at other HT |
| `mc/mceff.py`, `mc/compare_mc.py` | truth (per-pixel pid from the tree) and the stage-by-stage efficiency chain |
| `mc/bdt_on_mc.py` | the wide-chi2 V5 BDT applied to the MC (cuts set on the 943 tracks it never saw) |
| `mc/reweight.py` | core tune by truth reweighting, matched to Run943 under tight BDT cuts |
| `mc/plot_mc.py` | MC vs Run943 vs Run940 inputs/score, and efficiency vs the Run940 rate |

`extract.py` now stores the truth pid as the 12th entry of each cluster tuple (-999 for data).
The generator got two options for this: `aim_model` (gaussian aiming) and `background.clusters_per_particle`.

## Final MC and the dark-current floor

| path | what |
|---|---|
| `mc/fit2pop.py`, `mc/fit3pop.py` | Run943 = core + broad (one, then two gaussian sources) by truth reweighting of `gen_MC943v2_fit.json` |
| `mc/make_gen_v3.py` -> `mc/gen_MC943v3.json` | final generator json (3 populations, digitizer tuned to Run943 cluster sizes); `mc/run_v3.sh` produces HT 1000/1250/1500 |
| `mc/validate_v3.py` | unweighted MC vs Run943: rates, occupancy, cluster sizes, chi2, kinematics (`mc/validate_v3.png`) |
| `cutflow.py` | baseline -> BDT (943 vs 940, per HT) -> chi2/dof<3 -> butterfly |
| `darkkill.py MC943v3`, `plot_darkkill.py` | BDT on true signal (MC core) vs Run940 per HT, scanned to the 0.001/trig target |
| `plot_darkkill_inputs.py [HT]` | the dark-kill BDT's 6 inputs, chi2/dof and score for Run943, Run940 and the final MC (`darkkill_inputs_HT<H>.png`) |
| `epics.py`, `epics_corr.py` | every EPICS PV per trigger (cached `epics_<run>.npz`) vs the Run940 dark tracks |
| `envelope.py` | x/y spread of the extrapolated tracks vs z (`envelope.png`) |
| `mc/fit4pop.py`, `mc/make_gen_v4.py`, `mc/run_ver.sh v4` | **current MC (v4)**: broad component as two free sources at z=-1 mm, fitted to 13 observables |
| `mc/validate_v3.py` (`DKVER=v4`) | validation of any version (`mc/validate_v4.png`, `logs/validate_v4.log`) |
| `mkconf_bkg.py`, `apply_bkg.py`, `plot_apply_bkg.py` | beam-background runs 934-939 (foil out): side configs from the bkg config, the HT1500 dark-kill BDT applied (`apply_bkg.png`, `logs/apply_bkg.log`) |
| `bdt_data.py`, `plot_bdt_data.py` | data-driven BDT at HT1500: Run943 vs Runs 936-939 (940, 934 held out), same 6 inputs; compared with the dark-kill BDT at fixed MC efficiency and at fixed measured background (`bdt_data.png`, `bdt_data_inputs.png`, `logs/bdt_data.log`) |

## Write-up

`note/dkstudy_summary.tex` (build: `cd dkstudy/note && latexmk -pdf dkstudy_summary.tex`) - the running summary of
all findings, data and MC; figures are taken from `dkstudy/` and `dkstudy/mc/` via `\graphicspath`.

## Final scheme (2026-11-21): BDT trained on data only, MC only for evaluation

| path | what |
|---|---|
| `bdt_final.py`, `plot_bdt_final.py` | BDT Run943 vs Runs 936-939 (data), 6 raw inputs (and +chi2/dof as a check); working points from the signal MC core efficiency of the BDT alone, then chi2/dof<3 and butterfly; background on Run940/934 (independent) and the background MC. Every track is scored by ONE fold model. Plots `final_*.png`, log `logs/bdt_final.log` |
| `mc/fitdark.py`, `mc/make_gen_bkg.py` | background MC: dark-current source at z=-1 mm (2D gaussians with position-angle slopes, 2 components) fitted to Run940 on the fitting sample `MCBfit`; productions `MCBoff` (Run940-like), `MCBon` (+ beam-induced plane-independent hits) |
| `mc/fit5pop.py`, `mc/make_gen_v5.py` | signal MC v5: broad component refitted at HT1500 with the measured background (936-939 shape, 8.6%) held fixed; production `MC943v5` (core weight 0.467, ntracks 10-370, 0.756 clusters/particle) |
| `mc/run_mc1500.sh TAG RUN`, `mc/validate_final.py`, `mc/occ.py`, `mc/cutflow_mc.py` | generate + reconstruct + extract at HT1500; validation table (`logs/validate_final.log`); occupancy decomposition; signal cut flow per seeding scenario (`logs/cutflow_mc.log`) |

Generator: `ntracks_per_event: {"poisson": mean}` and `origin_slope_mm_per_mrad: {"x":k,"y":k}` (backup `scripts/mc_generator.py_BEFORE_POISSON_21112026`).

## HT500 and the training-setup comparison (2026-11-22)

| path | what |
|---|---|
| `bdt_final.py [HT]` | now per HT (`bdt_final_HT<H>.pkl`, `logs/bdt_final_HT<H>.log`); background trained on Runs 934-939 (Run940 independent); four setups: signal from Run943 or from MC core, inputs raw6 or raw6+chi2 |
| `plot_bdt_final.py [HT] [SETUP]` | all comparison plots per HT (`final_*_HT<H>.png`), incl. `final_setups_HT<H>` (the four setups) |
| `plot_ht_compare.py` | HT500 vs HT1500 against the overall efficiency (`final_ht_compare.png`) |
| `run_ht500.sh`, `mc/reco_ht.sh TAG RUN HT` | data + MC at HT500 (and signal MC at 750/1000/1250); re-reconstruct an MC tree at another HT |
| `mc/cutflow_mc.py` | signal cut flow per seeding scenario (`logs/cutflow_mc.log`) |
| `note/mktables.py HT` | LaTeX table fragments for the note straight from the pickles (`note/tab_*.tex`) |
