# The processing flow

What each step does, what it reads and what it writes. The commands are in
[quick_operation.md](quick_operation.md); the configuration is explained in
[configuration_guide.md](configuration_guide.md) and every key is listed in [configuration.md](configuration.md).

## The steps

```
 raw EUDAQ file (per run, read in place)
   │
   ├─ ELI cosmics:  eli sync ──► synced raw file (the catalog then points at it)
   ├─ WLAB:         wlab convert ──► the lab file in the DetectorEvent format (the catalog then points at it)
   ├─ E320 beam:    e320 beam-quality ──► beam_quality/<stem>_BadTriggers.pkl
   ├─ ELI cosmics:  noise ──► <stem>_noise.root
   │
   ▼
 reco ──► <stem>_<i>.pkl (events, one per worker) + <stem>_multiprocess_histograms.root
   │        └─ summary ──► <stem>_multiprocess_histograms_postprocessplots.pdf/.root
   ▼
 analyze ──► <stem>_allplots.pdf/.root, <stem>_alltrks.pkl (selected tracks), [<stem>_kalman.pdf]
   │
   ├─ combine (several runs, CUTS again) ──► combine/<name>/<name>_alltrks.pdf/.root/_tracks.pkl/_summary.json
   ▼
 align chips / align staves (the same cuts) ──► alignment/<name>.../<stem>_alignment.toml + the combine pages
   │
   ▼
 align adopt --in-place ──► config/alignment/<job>/iter<N>.toml, the job points at it ──► reco with the same job ...
 align adopt --as NEW   ──► config/alignment/<new>.toml + config/jobs/<new>.toml ──► reco with the new job ...
```

`<stem>` is the raw file name without `.root` (e.g. `tree_Run943`). All outputs of a run are in
`<output_root>/<job>/run_<N>/` (`run_0000943` for E320, `run_000000053` for ELI: the old folder names), the
combinations of runs in `<output_root>/<job>/combine/` and the alignment fits in `<output_root>/<job>/alignment/`
(with an `iter<N>/` level for a job that iterates its alignment in place, see [The alignment loop](#the-alignment-loop)).

| step | command | needed for | reads | writes |
|---|---|---|---|---|
| stave sync | `wtracker eli sync RAW... --outdir DIR` | ELI cosmics (two staves read out separately) | raw file | `DIR/<raw name>` with the trigger counters of stave 1 aligned to stave 0, and `<stem>_sync.txt` (the slips found) |
| lab-file conversion | `wtracker wlab convert RAW... --outdir DIR` | WLAB (the lab DAQ writes planes, no stave) | lab file (`telescope_event`) | `DIR/<raw name>`: DetectorEvent (`--detevtlib`, default 20251209), stave 0, chip_id = plane_id, hits as (column, row), no EPICS frame, no `MyTreeMeta` |
| beam quality | `wtracker e320 beam-quality JOB` | E320 beam runs (`RUN.checkbadtriggers`) | raw file (EPICS PVs: toroids, PMTs, radiation monitor, BPMs) and the `[BEAMQUALITY]` cuts | `beam_quality/<stem>_BadTriggers.pkl` (the triggers to drop), `_trigger_analysis.pdf/.root`, `_pvs_vs_hits_*.pdf` |
| BPMs | `wtracker e320 bpms JOB` | optional | raw file, bad-trigger list | `beam_quality/<stem>_bpms_analysis.pdf/.root` |
| noise scan | `wtracker noise JOB` | runs with the noise mask on (`RUN.skipmasking = false`: the ELI cosmics) | raw file | `<stem>_noise.root` (hits per pixel; the reconstruction masks the outliers) |
| reconstruction | `wtracker reco JOB` | always | raw file, noise scan, bad-trigger list | event files, reconstruction histograms, `config_used/` (the resolved configuration, with the file each value came from), event displays if enabled (below) |
| quick look | `wtracker summary JOB` | optional | reconstruction histograms | the summary pages |
| analysis | `wtracker analyze JOB` | always | event files, bad-trigger list | the analysis pages and histograms, the selected tracks (`_alltrks.pkl`, the input of the alignment), offline event displays |
| combine | `wtracker combine JOB` | to see several runs together | `_alltrks.pkl` of the runs (and their `_allplots.root` for the multiplicity page) | the tracks passing the `[CUTS]` again (narrower ones with `--set`), drawn together (residuals, pulls, cluster sizes, occupancies, chi2/dof), the cut flow as JSON |
| chip alignment | `wtracker align chips JOB` | alignment | `_alltrks.pkl` of the runs | the fitted alignment layer `<stem>_alignment.toml`, the combine pages of its input tracks, the result as JSON |
| stave alignment | `wtracker align staves JOB --stave 1` | ELI (two staves) | `_alltrks.pkl` (cross-stave tracks) | the stave move as an alignment layer, plots |
| adopt | `wtracker align adopt LAYER JOB --in-place` or `--as NEW` | after a fit | the fitted layer, the job | in place: `config/alignment/<job>/iter<N>.toml` and the job pointed at it (its previous version backed up); as new: a new alignment layer and a new job using it |
| MC | `wtracker mc GEN.json --job JOB` | simulation | a generator configuration (`config/mc/`), the job's geometry | a raw-format file below `<output_root>/mc/` |

The reconstruction refuses to run when it needs an input that is missing (e.g. no noise scan with the mask on), and
says which step makes it.

The analysis pages and the combine pages (also those of `align chips`) have a page of multiplicities per trigger: the
pixels and the clusters per chip (their mean over the chips), the tunnels, the seeds and the tracks. Each counts other
triggers, as the analysis fills them (its sixth pad says which): pixels and clusters those with a pixel on every
layer, tunnels and seeds the good triggers without DAQ errors with clusters on every layer, tracks those of them with
a seed and a reconstructed track. The analysis counts its tracks after its acceptance, tunnel and shared-cluster
selection (before the BDT cut); combine sums the analysis histograms of the runs, except the tracks, which are those
passing its own cuts. Only E320 beam data show the EPICS states (even/odd pulse id, shuttered) apart.

The event displays (`PLOT.plot_online_evtdisp` in the reconstruction: all fitted tracks below the chi2/dof cut;
`PLOT.plot_offline_evtdisp` in the analysis: the tracks it selects) are one interactive HTML page per event in the
run's `event_displays/` folder, next to `index.html`, the page to browse them: the events in a list on the left, the
display of the one clicked on the right, the up/down arrows to step through the list. The list is filtered and sorted
by the largest number of clusters on one layer (a layer: the chips at one z, two at ELI), the number of tracks drawn
and the number of those with clusters on both staves. Each page carries these numbers, counted on the whole event (the
analysis takes the event's own cluster counts, even when its event files hold only the track clusters); pages drawn
before 25 Dec 2026 are read from what they draw, so without `plot_evtdisp_allcls` they count only the clusters on
the tracks (marked with *). `wtracker displays serve JOB` serves the same page for all the job's runs (`--run` for
some), also to a phone on the local network; `wtracker displays index JOB` writes `index.html` into older folders. In
`wtracker web`, the "open" button of the event displays row opens that page for the runs of the runs field in a new
tab (the editor serves it itself, under `/displays/JOB/`). The steps that make PDFs have an open button there too.

The last two pages of the analysis PDF (and of the combine and chip-alignment PDFs) are the Hough pages: the waves
of the clusters on the selected tracks, rho = x sin(theta) + z cos(theta) in zx and zy, with their pairwise
intersections, then the tunnel width of the seed at each chip. The seeder takes the Hough space of an event by its
clusters per layer (the low, mid, hgh and inf classes of `seed_cls_mult_*`); the waves page draws the window of each
class the tracks were seeded in (`seed_theta*_range_<class>`, `seed_rho*_range_<class>`), and both pages give that
class's binning and the number of its tracks (classes with the same settings are named together, e.g. "low = mid";
tracks seeded with Hough axes that no class of the configuration has now are counted in red). Their axes
follow the detector: rho reaches a bit beyond the farthest chip from (x, z) = (0, 0), and the tunnel-width axis is
1.3 x the widest tunnel of the job's coarsest seeding binning at that chip (with the facility's largest slope, at
least 0.5 for cosmics). `wtracker analyze --no-waves` leaves the waves out.

## Where inputs are found

A step that needs the noise scan or the bad-trigger list looks, in this order:

1. in the job's own run folder;
2. in the same run folder of each job named in `inputs_from` (in `[job]` of the job file);
3. where the old code put it: next to the raw file, or in the `run_<N>/` folder next to it (read only).

`align adopt` and the web editor's "save as new job" set `inputs_from` to the parent job, so a noise scan or
bad-trigger list is made once and used by every later job. The editor leaves it out when the change touches the
`[BEAMQUALITY]` or `[NOISE]` keys, since the old lists no longer match. A new file in a job's own folder always
takes precedence.

## The alignment loop

An alignment never changes an alignment file that results were made with. Each fit writes a new layer into its
output folder, and `align adopt` installs it in one of two ways.

**In place (`--in-place`): the iterations of one job stay together.** The layer is copied to
`config/alignment/<job>/iter<N>.toml` (N = 1, 2, ...) and the job file itself now uses it, with
`[job] alignment_iteration = N`. Its previous version goes to `config/.backup/jobs/`. Only a fit made at the job's
iteration now, and not adopted before, is taken: a fit adds its correction to the constants it started from, so a
fit of iteration 1 adopted at iteration 2 would drop iteration 2. `wtracker align rollback <job> --to K` (the web
card's "roll back alignment") sets the job back to its iteration K, e.g. after a mistake: its alignment layer and
`alignment_iteration` change (the other edits of the job stay), and everything the later iterations made is deleted
(their layers, with a copy in `config/.backup/`, and their `alignment/iter<N>/` and `combine/iter<N>/` outputs), so
the next adopt is K + 1 again. A job file whose `alignment_iteration` and layer
disagree (edited by hand) is refused by adopt, the fits and combine until the same command sets it right. In the job's output folder the fits and the combined pages of iteration N go into
`alignment/iter<N>/` and `combine/iter<N>/` (iteration 0, the job's original alignment, stays at the top), so the
pages of every iteration can be compared. The run folders hold the latest reconstruction only. Each
reconstruction records its configuration (`config_used/`), and the alignment fits refuse runs whose reconstruction
was made with another alignment than the job's, or whose analysis is older than the reconstruction: on those they
would count the previous iteration twice. `wtracker combine` draws them with a warning.

**As a new job (`--as NEW`).** The layer is copied to `config/alignment/<new>.toml` and `config/jobs/<new>.toml` is
written, the old job with only the alignment layer replaced, with its own output folder. The old job, its outputs and
its alignment stay as they were. Useful to try two choices side by side (e.g. two reference chips).

Either way: then reconstruct and analyse, look at the result with `wtracker combine`, and fit again.

The tracks of a fit are the selected tracks of the analysis (`<stem>_alltrks.pkl`) that pass the `[CUTS]` again:
the chi2/dof window `cut_chi2dof`, the largest cluster `cut_maxcls`, the acceptance cuts (apertures, `cut_strip`,
`cut_spot`, the dk windows, ...), the stave split (`combine_stave_tracks`, `combine_stave_id`) and, per run in the
catalog, the E320 butterfly (`combine_butterfly`). The analysis keeps only the tracks inside its cuts, so a step after
it can narrow a cut (`--set 'CUTS.cut_chi2dof=[0.2, 2]'`, or the cuts field of the web card) but not widen it: it
refuses, against the cuts the analysis recorded in `config_used/<stem>_analysis.json`. `wtracker combine` with the
same job and the same `--set` shows exactly these tracks.

- **E320**: `align chips` with one reference chip (`--ref ALPIDE_0`), a few iterations.
- **ELI beam**: `align chips --ref ALPIDE_4`.
- **ELI cosmics**: three steps. (1) The chips of each stave from the tracks on that stave
  (`CUTS.combine_stave_tracks = single`, references ALPIDE_4 and ALPIDE_9). (2) Stave 1 as a rigid body against stave 0
  from the cross-stave tracks (`align staves --stave 1`). (3) The per-chip tilts from all tracks
  (`axes2align = xyzthetatiltxtilty`, reference ALPIDE_4).

The weak modes (shear, torsion, z scale) are constrained by the priors in `[ALIGNMENT]`.

## The track fit

`FIT.fit_method` selects the line fit: `MLE` (straight line with the multiple-scattering covariance; `fit_fixtheta2`
fixes the scattering at Highland's angle for `fit_theta2_pMeV`), `CHI2` or `SVD`. With `fit_material_layers` (the ELI
default), every layer between the first and last hit is a scatterer (chips, both staves' boards, air); otherwise
there is one scatterer per hit.

With `FIT.fit_kalman = 1` every track is refitted after the main fit by a Kalman filter with a smoother, using the
same scatterers. There is no magnetic field, so the momentum cannot be measured: it is an input
(`fit_kalman_pMeV`, by default `fit_theta2_pMeV`) and enters only through the scattering angle. With the same
material and momentum, the Kalman fit gives the same line as the MLE fit with a fixed scattering term (checked in
`tests/unit/test_kalman.py`). It adds the track state at every plane (position and slope, so the kink at each inner
chip), the residual of each hit against the track fitted without it, and the chi2 with scattering, in
`<stem>_kalman.pdf` of the analysis. The analysis can also do the Kalman fit by itself, on event files made without it.

## Configuration at run time

The configuration of a run is resolved from the job: its layers (setup, profile, alignment), its run catalog
(overrides for all runs, then for the run), the job's own tables, and `--set` on the command line, in increasing
priority. Each output folder keeps the resolved configuration in `config_used/`, with the file each value came from.
The web editor (`wtracker web`) shows the same resolution, checks a change against every run of the job before
writing it, and writes only job files.
