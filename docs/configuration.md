# Configuration reference

Generated from `src/wtracker/config/schema.py` by `wtracker config docs` - do not edit by hand.

Every key lives in a `[SECTION]` table of a TOML layer file. The *layer* column says where a key normally
lives (`setup`, `profile`, `alignment`; `run` keys come from the run catalog). See `docs/configuration_guide.md`.

Sections: [RUN](#run), [BEAMQUALITY](#beamquality), [CHIP](#chip), [SEED](#seed), [LUT](#lut), [VTX](#vtx), [CLUSTER](#cluster), [WORLD](#world), [NOISE](#noise), [DETECTOR](#detector), [ALIGNMENT](#alignment), [GLOBALIGNMENT](#globalignment), [DIPOLE](#dipole), [TRANSFORMATIONS](#transformations), [FIT](#fit), [CUTS](#cuts), [PLOT](#plot)

## RUN

| key | type | layer | default | description |
|---|---|---|---|---|
| `facility` | str | setup | **required** | Which facility the setup belongs to: a table of config/facilities.toml (E320, ELI-NP, WLAB, ...) or one of its aliases (ELI = ELI-NP). The table says which parts of the code apply: the beam line (global offsets, EPICS, beam quality), the layout of the per-chip pages, the slope ranges, the material default, the boards in the displays, the run-folder names. Replaces the old guess from the input-file name. |
| `dbg` | bool | profile | `False` | Print debug output. |
| `isMC` | bool | profile | `False` | The input is simulation (mc_generator output). |
| `isFakeMC` | bool | profile | `False` | The simulation carries per-pixel truth (fake-MC mode); enables the truth branches and histograms. |
| `doVtx` | bool | profile | `False` | Add the vertex (VTX section) as an extra point in the track fit. |
| `runtype` | str | profile | **required** | beam or cosmics; changes some defaults and checks (e.g. the cosmics momentum warning). One of: beam, cosmics. |
| `checkbadtriggers` | bool | profile | **required** | Skip the triggers in the bad-trigger list made by the trigger analyzer (SLAC EPICS only). |
| `iszerosuppressed` | bool | setup | **required** | The raw data is zero suppressed (an event with no hits is still valid). |
| `skipclustering` | bool | profile | `False` | Stop after the pixel step (no clusters). |
| `skiptracking` | bool | profile | `False` | Stop after clustering (no seeding/fitting); the histogram file gets the suffix _notrk. |
| `doprintout` | bool | profile | `False` | Print a summary line every nprintout events. |
| `saveprimitive_pixels` | bool | profile | `False` | Keep all the (non-noisy) pixels of every event in the event files, and the pixel list of each cluster. Off: both are dropped (the event files are 30-45% smaller); analyze --eudaq needs it on. |
| `saveprimitive_clusters` | bool | profile | `False` | Keep all the clusters of every event in the pickles (not only those on tracks), e.g. for plot_evtdisp_allcls. |
| `nCPU` | int | profile | **required** | Number of worker processes. |
| `nprintout` | int | profile | `20` | Print every this many events when doprintout is on. |
| `skipmasking` | bool | profile | **required** | Do not apply the noisy-pixel mask from the noise analyzer. |
| `hists_light` | bool | profile | **required** | Store the large occupancy maps as TH2F and skip their Sumw2 (a big per-worker memory saving). |
| `detevtlib` | str | setup | **required** | The DetectorEvent dictionary version (a folder under DetectorEvent/) that can read this campaign's raw files. |
| `is_file_per_shot` | bool | setup | **required** | 1 when there is one file per beam shot and the run number needs the last two words of the file name (tree_..._Run1270_10.root); 0 for tree_RunNNN.root. |
| `inputfile` | str | run | **required** | The raw input file of the run, relative to the data root. Set by the run catalog (or --input), never in a layer. |
| `first2process` | int | run | `0` | First event to process (0 = from the start). Per run in the catalog, or --first. |
| `nmax2process` | int | run | `0` | Number of events to process (0 = all). Per run in the catalog, or --nmax. |

## BEAMQUALITY

| key | type | layer | default | description |
|---|---|---|---|---|
| `toro_direction` | str | profile | unset (see the description) | SLAC E320 only: how the toroid charge cut is applied (switched off with a leading 0 in the windows). The [BEAMQUALITY] windows and directions go together, and only `wtracker e320 beam-quality` reads them; absent (e.g. cosmics): that step cannot run. |
| `toro2040` | list[float] | profile | unset (see the description) | SLAC E320 only: the window for toroid 2040 in the beam-quality selection. |
| `toro2452` | list[float] | profile | unset (see the description) | SLAC E320 only: the window for toroid 2452 in the beam-quality selection. |
| `toro3163` | list[float] | profile | unset (see the description) | SLAC E320 only: the window for toroid 3163 in the beam-quality selection. |
| `toro3255` | list[float] | profile | unset (see the description) | SLAC E320 only: the window for toroid 3255 in the beam-quality selection. |
| `pmt_direction` | str | profile | unset (see the description) | SLAC E320 only: how the PMT cut is applied. |
| `pmt3060` | list[float] | profile | unset (see the description) | SLAC E320 only: the window for PMT 3060 in the beam-quality selection. |
| `pmt3070` | list[float] | profile | unset (see the description) | SLAC E320 only: the window for PMT 3070 in the beam-quality selection. |
| `pmt3179` | list[float] | profile | unset (see the description) | SLAC E320 only: the window for PMT 3179 in the beam-quality selection. |
| `pmt3350` | list[float] | profile | unset (see the description) | SLAC E320 only: the window for PMT 3350 in the beam-quality selection. |
| `pmt3360` | list[float] | profile | unset (see the description) | SLAC E320 only: the window for PMT 3360 in the beam-quality selection. |
| `radmon_direction` | str | profile | unset (see the description) | SLAC E320 only: how the radiation-monitor cut is applied. |
| `radmon` | list[float] | profile | unset (see the description) | SLAC E320 only: the radiation-monitor window. |
| `bpm_direction` | str | profile | unset (see the description) | SLAC E320 only: how the BPM cuts are applied. |
| `bpm_pb_3156` | list[float] | profile | unset (see the description) | SLAC E320 only: the window for BPM pb_3156 in the beam-quality selection. |
| `bpm_q0_3218` | list[float] | profile | unset (see the description) | SLAC E320 only: the window for BPM q0_3218 in the beam-quality selection. |
| `bpm_q1_3265` | list[float] | profile | unset (see the description) | SLAC E320 only: the window for BPM q1_3265 in the beam-quality selection. |
| `bpm_q2_3315` | list[float] | profile | unset (see the description) | SLAC E320 only: the window for BPM q2_3315 in the beam-quality selection. |
| `maxocc` | float | profile | `10000000.0` | SLAC E320 only: a trigger also fails when a chip has more fired pixels than this (1e7: no cut). The old trigger analyzer took it on the command line (-maxocc), so it is set per run in the catalogs; `e320 beam-quality --maxocc` overrides it. |

## CHIP

| key | type | layer | default | description |
|---|---|---|---|---|
| `npix_x` | int | setup | **required** | Pixels along the chip readout x (columns). |
| `npix_y` | int | setup | **required** | Pixels along the chip readout y (rows). |
| `pix_x` | float | setup | **required** | Pixel pitch along readout x [mm]. |
| `pix_y` | float | setup | **required** | Pixel pitch along readout y [mm]. |

## SEED

| key | type | layer | default | description |
|---|---|---|---|---|
| `seed_cls_mult_low` | float | profile | **required** | Upper edge of the low cluster-multiplicity class (clusters per layer); selects the low seeding/LUT binning (the *_low keys). |
| `seed_cls_mult_mid` | float | profile | **required** | Upper edge of the middle multiplicity class (the *_mid keys). |
| `seed_cls_mult_hgh` | float | profile | **required** | Upper edge of the high multiplicity class (the *_hgh keys). |
| `seed_cls_mult_inf` | float | profile | **required** | Upper edge of the highest class; events above it stop the seeder. |
| `seed_allow_negative_vertical_inclination` | bool | profile | **required** | Allow seeds whose y falls with z (needed for cosmics). |
| `seed_maxcls_per_layer` | int | profile | **required** | Keep at most this many clusters per layer in a tunnel, the ones closest to the tunnel centre line. 0 = all. |
| `seed_maxholes` | int | profile | **required** | At most this many chips a seed crosses with no cluster on them. Negative = off. Only meaningful where a tandem layer holds several chips. |
| `seed_min_layerpairs` | int | profile | **required** | How many of the comb(layers,2) layer pairs must agree on a Hough cell for it to be a seed. 0 = all of them. |
| `seed_thetax_range_low` | list[float] | profile | **required** | Hough-space range [min, max] of thetax for events in the low cluster-multiplicity class (see seed_cls_mult_*). |
| `seed_rhox_range_low` | list[float] | profile | **required** | Hough-space range [min, max] of rhox for events in the low cluster-multiplicity class (see seed_cls_mult_*). |
| `seed_thetay_range_low` | list[float] | profile | **required** | Hough-space range [min, max] of thetay for events in the low cluster-multiplicity class (see seed_cls_mult_*). |
| `seed_rhoy_range_low` | list[float] | profile | **required** | Hough-space range [min, max] of rhoy for events in the low cluster-multiplicity class (see seed_cls_mult_*). |
| `seed_thetax_range_mid` | list[float] | profile | **required** | Hough-space range [min, max] of thetax for events in the middle cluster-multiplicity class (see seed_cls_mult_*). |
| `seed_rhox_range_mid` | list[float] | profile | **required** | Hough-space range [min, max] of rhox for events in the middle cluster-multiplicity class (see seed_cls_mult_*). |
| `seed_thetay_range_mid` | list[float] | profile | **required** | Hough-space range [min, max] of thetay for events in the middle cluster-multiplicity class (see seed_cls_mult_*). |
| `seed_rhoy_range_mid` | list[float] | profile | **required** | Hough-space range [min, max] of rhoy for events in the middle cluster-multiplicity class (see seed_cls_mult_*). |
| `seed_thetax_range_hgh` | list[float] | profile | **required** | Hough-space range [min, max] of thetax for events in the high cluster-multiplicity class (see seed_cls_mult_*). |
| `seed_rhox_range_hgh` | list[float] | profile | **required** | Hough-space range [min, max] of rhox for events in the high cluster-multiplicity class (see seed_cls_mult_*). |
| `seed_thetay_range_hgh` | list[float] | profile | **required** | Hough-space range [min, max] of thetay for events in the high cluster-multiplicity class (see seed_cls_mult_*). |
| `seed_rhoy_range_hgh` | list[float] | profile | **required** | Hough-space range [min, max] of rhoy for events in the high cluster-multiplicity class (see seed_cls_mult_*). |
| `seed_thetax_range_inf` | list[float] | profile | **required** | Hough-space range [min, max] of thetax for events in the highest cluster-multiplicity class (see seed_cls_mult_*). |
| `seed_rhox_range_inf` | list[float] | profile | **required** | Hough-space range [min, max] of rhox for events in the highest cluster-multiplicity class (see seed_cls_mult_*). |
| `seed_thetay_range_inf` | list[float] | profile | **required** | Hough-space range [min, max] of thetay for events in the highest cluster-multiplicity class (see seed_cls_mult_*). |
| `seed_rhoy_range_inf` | list[float] | profile | **required** | Hough-space range [min, max] of rhoy for events in the highest cluster-multiplicity class (see seed_cls_mult_*). |
| `seed_nbins_thetax_low` | int | profile | **required** | Number of Hough-space bins along thetax in the low multiplicity class. The 4D cell is the product of the four axes. |
| `seed_nbins_thetay_low` | int | profile | **required** | Number of Hough-space bins along thetay in the low multiplicity class. The 4D cell is the product of the four axes. |
| `seed_nbins_rhox_low` | int | profile | **required** | Number of Hough-space bins along rhox in the low multiplicity class. The 4D cell is the product of the four axes. |
| `seed_nbins_rhoy_low` | int | profile | **required** | Number of Hough-space bins along rhoy in the low multiplicity class. The 4D cell is the product of the four axes. |
| `seed_nbins_thetax_mid` | int | profile | **required** | Number of Hough-space bins along thetax in the middle multiplicity class. The 4D cell is the product of the four axes. |
| `seed_nbins_thetay_mid` | int | profile | **required** | Number of Hough-space bins along thetay in the middle multiplicity class. The 4D cell is the product of the four axes. |
| `seed_nbins_rhox_mid` | int | profile | **required** | Number of Hough-space bins along rhox in the middle multiplicity class. The 4D cell is the product of the four axes. |
| `seed_nbins_rhoy_mid` | int | profile | **required** | Number of Hough-space bins along rhoy in the middle multiplicity class. The 4D cell is the product of the four axes. |
| `seed_nbins_thetax_hgh` | int | profile | **required** | Number of Hough-space bins along thetax in the high multiplicity class. The 4D cell is the product of the four axes. |
| `seed_nbins_thetay_hgh` | int | profile | **required** | Number of Hough-space bins along thetay in the high multiplicity class. The 4D cell is the product of the four axes. |
| `seed_nbins_rhox_hgh` | int | profile | **required** | Number of Hough-space bins along rhox in the high multiplicity class. The 4D cell is the product of the four axes. |
| `seed_nbins_rhoy_hgh` | int | profile | **required** | Number of Hough-space bins along rhoy in the high multiplicity class. The 4D cell is the product of the four axes. |
| `seed_nbins_thetax_inf` | int | profile | **required** | Number of Hough-space bins along thetax in the highest multiplicity class. The 4D cell is the product of the four axes. |
| `seed_nbins_thetay_inf` | int | profile | **required** | Number of Hough-space bins along thetay in the highest multiplicity class. The 4D cell is the product of the four axes. |
| `seed_nbins_rhox_inf` | int | profile | **required** | Number of Hough-space bins along rhox in the highest multiplicity class. The 4D cell is the product of the four axes. |
| `seed_nbins_rhoy_inf` | int | profile | **required** | Number of Hough-space bins along rhoy in the highest multiplicity class. The 4D cell is the product of the four axes. |

## LUT

| key | type | layer | default | description |
|---|---|---|---|---|
| `lut_nbinsx_low` | int | profile | **required** | Lookup-table bins along x in the low multiplicity class. |
| `lut_nbinsy_low` | int | profile | **required** | Lookup-table bins along y in the low multiplicity class. |
| `lut_nbinsx_mid` | int | profile | **required** | Lookup-table bins along x in the middle multiplicity class. |
| `lut_nbinsy_mid` | int | profile | **required** | Lookup-table bins along y in the middle multiplicity class. |
| `lut_nbinsx_hgh` | int | profile | **required** | Lookup-table bins along x in the high multiplicity class. |
| `lut_nbinsy_hgh` | int | profile | **required** | Lookup-table bins along y in the high multiplicity class. |
| `lut_nbinsx_inf` | int | profile | **required** | Lookup-table bins along x in the highest multiplicity class. |
| `lut_nbinsy_inf` | int | profile | **required** | Lookup-table bins along y in the highest multiplicity class. |
| `lut_scaleX` | float | profile | **required** | Margin added to the chip size along x for the lookup table and occupancy maps (fraction of the chip size). |
| `lut_scaleY` | float | profile | **required** | Margin added to the chip size along y (fraction of the chip size). |

## VTX

| key | type | layer | default | description |
|---|---|---|---|---|
| `xVtx` | float | setup | **required** | Vertex x used when doVtx is on [mm]. |
| `yVtx` | float | setup | **required** | Vertex y [mm]. |
| `zVtx` | float | setup | **required** | Vertex z [mm]. |
| `exVtx` | float | setup | **required** | Vertex error along x [mm]. |
| `eyVtx` | float | setup | **required** | Vertex error along y [mm]. |
| `ezVtx` | float | setup | **required** | Vertex error along z [mm]. |

## CLUSTER

| key | type | layer | default | description |
|---|---|---|---|---|
| `ezCls` | float | setup | **required** | Cluster position error along z [mm]. |
| `allow_diagonals` | bool | profile | **required** | Pixels touching only at a corner belong to the same cluster. |
| `use_large_clserr_for_algnmnt` | bool | profile | `False` | Use the full cluster size as the hit error (the first, unaligned step). Must be 1 when the misalignment is zero. Not together with use_const_clserr_for_algnmnt. |
| `use_const_clserr_for_algnmnt` | float | profile | `0.005` | A constant hit error in mm (0.005 = 5 um) used everywhere: fit, stored chi2/dof, pulls, alignment. 0 = off: the cluster resolution (pixel pitch / sqrt(12 x cluster extent), x and y swapped into the lab frame), or the cluster size with use_large_clserr_for_algnmnt. Stored tracks must be read with the value they were fitted with. |

## WORLD

| key | type | layer | default | description |
|---|---|---|---|---|
| `worldbounds` | map[str,list[float]] | setup | **required** | The world volume per axis, [min, max] in mm. |
| `world_zWindow` | float | setup | unset (see the description) | z of the vacuum exit window [mm] (E320). Absent: no window (the five world_*Window* keys go together). |
| `world_xWindow` | float | setup | unset (see the description) | x of the window centre [mm]. |
| `world_yWindowMin` | float | setup | unset (see the description) | Lower y edge of the window [mm]; also where the beam pipe is drawn. |
| `world_xWindowWidth` | float | setup | unset (see the description) | Window width [mm]. |
| `world_yWindowHeight` | float | setup | unset (see the description) | Window height [mm]. |
| `world_Rpipe` | float | setup | unset (see the description) | Beam-pipe radius [mm] (E320). Absent: no beam pipe in the event displays. |
| `world_yMidWin2PipeCenter` | float | setup | unset (see the description) | From the window middle to the pipe centre along y [mm] (not used by the code). |
| `world_yZero2PipeTop` | float | setup | unset (see the description) | From y = 0 to the top of the pipe [mm]; part of the E320 global y offset, so E320 needs it. |

## NOISE

| key | type | layer | default | description |
|---|---|---|---|---|
| `pTrim` | float | profile | unset (see the description) | Fraction trimmed from the per-pixel hit distribution before the noise mean and sigma are computed. The three [NOISE] keys go together: they make the noise mask from the noise scan, so they are needed when the mask is applied (RUN.skipmasking = false) and by `wtracker noise`; absent (e.g. beam runs, which skip the mask): no mask can be made. |
| `zeroSupp` | bool | profile | unset (see the description) | Ignore empty pixels in the noise estimate. |
| `nSigma` | float | profile | unset (see the description) | A pixel is noisy above mean + nSigma * sigma. |

## DETECTOR

| key | type | layer | default | description |
|---|---|---|---|---|
| `staves` | list[int] | setup | **required** | The stave ids. |
| `layers` | int | setup | **required** | Number of tandem layers (a track needs a hit in every one). |
| `detectors` | list[str] | setup | **required** | The chip names, e.g. ALPIDE_0 ... ALPIDE_9. |
| `det2stvchp` | map[str,pair] | setup | **required** | Chip name -> (stave, chip index on the stave). |
| `rdetectors` | map[str,list[float]] | setup | **required** | Chip name -> nominal position [x, y, z] in mm. |
| `tandemlyrs` | map[int,list[str]] | setup | **required** | Tandem layer -> the chips in it. |

## ALIGNMENT

| key | type | layer | default | description |
|---|---|---|---|---|
| `alignment_shear_prior` | float | profile | **required** | Gaussian prior width on the shear weak mode: a shift of dx, dy growing linearly with z (from the mean z of the reference chips) [mm/mm]. 0 = off. Straight tracks cannot see it (every track takes a slightly different slope), so with one reference chip only this prior fixes it. 1e-5 (0.8 um at 80 mm, far below the resolution) means no shear; keep it (ELI cosmics, E320). |
| `alignment_torsion_prior` | float | profile | **required** | Gaussian prior width on the torsion weak mode: a rotation (theta) growing linearly with z [rad/mm]. 0 = off. Unlike a shear it bends tracks that are inclined, so tracks with a spread of slopes measure it: cosmics leave it free (0; a very wide prior such as 1 is the same), ELI found ~0.1 mrad over the stave (~1e-6 rad/mm). Nearly parallel tracks (beam) do not measure it. Few tracks (e.g. the E320 cosmics): if the fitted torsion comes out well above 1e-5 rad/mm, it is not measured, and a prior of 1e-5 holds it like the shear. |
| `alignment_zscale_prior` | float | profile | unset (see the description) | Gaussian prior width on the z-scale weak mode: dz growing linearly with z, a stretch of the telescope [mm/mm]; used when z is in axes2align. Straight tracks cannot see it (it rescales every slope); only the multiple scattering does, weakly. In the ELI cosmics a 10x looser prior (1e-4) let dz drift by 3-4 um: keep 1e-5. Absent: the shear prior. |
| `axes2align` | str | profile | **required** | The alignment parameters to fit, e.g. xytheta, xyz, xythetaz. |
| `naligniter` | int | profile | **required** | Number of alignment fit iterations. |
| `alignmentbounds` | map[str,map[str,float]] | profile | **required** | Fit bounds per parameter: {dx = {min, max}, dy = ..., theta = ...}. |
| `alignmentmethod` | str | profile | **required** | The minimizer of the alignment fit. |
| `alignmentwerr` | bool | profile | **required** | 0: minimize sqrt(dx^2+dy^2); 1: minimize sqrt((dx/ex)^2+(dy/ey)^2). |
| `alignmentmintrks` | int | profile | **required** | Do not fit with fewer good tracks than this. |
| `misalignment` | map[str,map[str,float]] | alignment | **required** | Per-chip alignment constants: {ALPIDE_k = {dx, dy, theta, ...}} in mm and rad. |
| `stavepivot` | map[int,list[float]] | alignment | unset (see the description) | Stave -> the pivot [x, y, z] (mm, rdetectors frame) of the rigid stave move (the rotations turn about it). Absent (or a missing stave): the centre of the stave's chips, the mean of their rdetectors. |
| `deltax` | map[int,float] | alignment | unset (see the description) | Stave -> rigid shift along x [mm] (stave-to-stave alignment). Absent (or a missing stave): 0, no move. |
| `deltay` | map[int,float] | alignment | unset (see the description) | Stave -> rigid shift along y [mm]. |
| `deltaz` | map[int,float] | alignment | unset (see the description) | Stave -> rigid shift along z [mm]. |
| `deltathetax` | map[int,float] | alignment | unset (see the description) | Stave -> rigid rotation about the lab x axis, about the pivot [degrees]. |
| `deltathetay` | map[int,float] | alignment | unset (see the description) | Stave -> rigid rotation about the lab y axis [degrees]. |
| `deltathetaz` | map[int,float] | alignment | unset (see the description) | Stave -> rigid rotation about the lab z axis [degrees]. |

## GLOBALIGNMENT

| key | type | layer | default | description |
|---|---|---|---|---|
| `global_corr_thetax` | float | alignment | **required** | Global rotation of the whole tracker about x [degrees]. |
| `global_corr_thetay` | float | alignment | **required** | Global rotation about y [degrees]. |
| `global_corr_thetaz` | float | alignment | **required** | Global rotation about z [degrees]. |
| `global_corr_dx` | float | alignment | **required** | Global shift along x [mm]. |
| `global_corr_dy` | float | alignment | **required** | Global shift along y [mm]. |
| `global_corr_dz` | float | alignment | **required** | Global shift along z [mm]. |

## DIPOLE

| key | type | layer | default | description |
|---|---|---|---|---|
| `fDipoleTesla` | float | setup | unset (see the description) | Dipole field [T] (E320), B = p sin(theta)/(0.3 L). The twelve [DIPOLE] keys go together; absent: no dipole (no dipole-exit and flange planes, no momentum from the bend). |
| `zDipoleLenghMeters` | float | setup | unset (see the description) | Dipole length [m]. |
| `zDipoleExit` | float | setup | unset (see the description) | z of the dipole exit [mm]. |
| `xDipoleExitMin` | float | setup | unset (see the description) | Dipole exit aperture, x min [mm]. |
| `xDipoleExitMax` | float | setup | unset (see the description) | Dipole exit aperture, x max [mm]. |
| `yDipoleExitMin` | float | setup | unset (see the description) | Dipole exit aperture, y min [mm]. |
| `yDipoleExitMax` | float | setup | unset (see the description) | Dipole exit aperture, y max [mm]. |
| `zFlangeExit` | float | setup | unset (see the description) | z of the flange exit [mm]. |
| `xFlangeMin` | float | setup | unset (see the description) | Flange aperture, x min [mm]. |
| `xFlangeMax` | float | setup | unset (see the description) | Flange aperture, x max [mm]. |
| `yFlangeMin` | float | setup | unset (see the description) | Flange aperture, y min [mm]. |
| `yFlangeMax` | float | setup | unset (see the description) | Flange aperture, y max [mm]. |

## TRANSFORMATIONS

| key | type | layer | default | description |
|---|---|---|---|---|
| `thetax` | map[int,float] | setup | **required** | Stave -> rotation about the x axis [degrees]. |
| `thetay` | map[int,float] | setup | **required** | Stave -> rotation about the y axis [degrees]. |
| `thetaz` | map[int,float] | setup | **required** | Stave -> rotation about the z axis [degrees]; +90 swaps the pixel axes with the lab axes. |
| `xOffset0` | float | setup | **required** | Global x offset [mm]. |
| `yOffset0` | float | setup | **required** | Global y offset [mm] (E320 adds the pipe/box/chip distances below). |
| `zOffset0` | float | setup | **required** | Global z offset [mm] (E320 adds zWin2Box and zBox2chip). |
| `yPipeTop2BoxBot` | float | setup | **required** | E320: from the pipe top to the box bottom [mm]. |
| `yMidChip2BoxBot` | float | setup | **required** | E320: from the box bottom to the chip middle [mm]. |
| `zWin2Box` | float | setup | **required** | E320: from the window to the box [mm]. |
| `zBox2chip` | float | setup | **required** | E320: from the box to the first chip [mm]. |

## FIT

| key | type | layer | default | description |
|---|---|---|---|---|
| `fit_method` | str | profile | **required** | The track fit: CHI2, MLE or SVD. One of: CHI2, MLE, SVD. |
| `fit_chi2_fast` | bool | profile | **required** | Use the fast closed-form chi2 line fit. |
| `fit_fixtheta2` | bool | profile | **required** | Keep the MLE scattering term fixed (Highland at fit_theta2_pMeV) instead of fitting it. |
| `fit_theta2_pMeV` | float | profile | **required** | The momentum [MeV] of the fixed Highland scattering term (beam: the beam momentum; cosmics: 2200-2400). |
| `fit_chi2_with_theta2` | bool | profile | `False` | The stored chi2 = r^T V^-1 r with the fixed theta2 (0: the measurement errors only). |
| `fit_kalman` | bool | profile | `False` | After the main fit, refit every track with the Kalman filter (straight lines, the scatterers of the material model, the momentum fit_kalman_pMeV) and keep it in the track; the analysis then adds <run>_kalman.pdf. |
| `fit_kalman_pMeV` | float | profile | unset (see the description) | The momentum [MeV] the Kalman filter assumes for the scattering (it is not measured: there is no field). Absent: fit_theta2_pMeV. |
| `fit_chi2_method0` | str | profile | **required** | The first-stage chi2 minimizer. |
| `fit_chi2_method1` | list[str] | profile | **required** | The second-stage chi2 minimizers, tried in order. |
| `fit_material_layers` | bool | profile | unset (see the description) | 1: all the material between the first and last hit, layer by layer (chips, both staves' boards, air). Absent: 1 for ELI, 0 for E320. |
| `fit_material_full` | material | setup | unset (see the description) | Material over the whole chip, for the scattering term. Absent: 50 um Si (with fit_material_layers: 50 um Si + 50 um Kapton). |
| `fit_material_extra` | material | setup | unset (see the description) | Extra material on the chip rows fit_material_rows only (e.g. the carrier board). Absent: none. |
| `fit_material_rows` | list[float] | setup | unset (see the description) | Chip-frame rows (readout y, before any transformation) [min, max] that carry fit_material_extra. |
| `fit_board_material` | material | setup | unset (see the description) | With fit_material_layers: the carrier board material. Absent: 1.6 mm FR-4. |
| `fit_board_dz` | map[int,float] | setup | unset (see the description) | With fit_material_layers: board centre minus chip plane along lab z, per stave [mm]. Absent: {0: +0.8, 1: -0.8}. |
| `fit_board_half` | list[float] | setup | unset (see the description) | With fit_material_layers: half sizes of the board along the chip's long and short side [mm]. Absent: [35, 35]. |
| `fit_board_hole` | list[float] | setup | unset (see the description) | With fit_material_layers: the opening behind the chip from its centre [mm]: long min, max, short min, max. Absent: [-15.5, 15.5, -8.4, 4.6]. |
| `fit_air_X0` | float | setup | unset (see the description) | With fit_material_layers: radiation length of air [mm], 0 = no air. Absent: 303900. |

## CUTS

| key | type | layer | default | description |
|---|---|---|---|---|
| `cuts` | list[str] | profile | **required** | The cut-flow stages counted in h_cutflow, in order: any of All, BeamQC, 0Err, Non-empty, N_{hits/lyr}>0, N_{hits/lyr}^{ROI}>0, N_{cls/lyr}>0, N_{seeds}>0, Fitted, #chi^{2}/N_{DoF}#leqX, Geo, Btrfly. A stage left out is not counted. The butterfly cut (cut_RoI_btrfly) needs its Btrfly stage; a job without the stage leaves the cut and its cut_RoI_btrfly_* keys out. |
| `cut_windowaprtr` | bool | profile | `False` | E320: the track must pass through the vacuum window aperture (needs the WORLD.world_*Window* keys). Absent: off. |
| `cut_flangeaprtr` | bool | profile | `False` | E320: the track must pass through the flange aperture. Absent: off. |
| `cut_dipoleaprtr` | bool | profile | `False` | E320: the track must pass through the dipole exit aperture. Absent: off. |
| `cut_chi2dof` | range | profile | **required** | The chi2/dof window [min, max] of the selected tracks: the analysis keeps only these tracks, and combine and the alignment fits apply the window again (a narrower one there needs no new analysis). |
| `cut_dk_algn` | bool | profile | `False` | Keep only the dark-current-like tracks in the alignment selection (by the residual window cut_dk_algn_*, needed when on). Absent: off. |
| `cut_antidk_algn` | bool | profile | `False` | Reject the dark-current-like tracks in the alignment selection (by the residual window cut_dk_algn_*, needed when on). Not together with cut_dk_algn. Absent: off. |
| `cut_dk_algn_det` | str | profile | unset (see the description) | The chip whose residuals define the dark-current window (cut_dk_algn / cut_antidk_algn). |
| `cut_dk_algn_dxmin` | float | profile | unset (see the description) | Dark-current window, residual x min [mm]. |
| `cut_dk_algn_dxmax` | float | profile | unset (see the description) | Dark-current window, residual x max [mm]. |
| `cut_dk_algn_dymin` | float | profile | unset (see the description) | Dark-current window, residual y min [mm]. |
| `cut_dk_algn_dymax` | float | profile | unset (see the description) | Dark-current window, residual y max [mm]. |
| `cut_RoI_spot` | bool | profile | `False` | A tilted elliptical region of interest at the chip surface (cut_RoI_spot_*, needed when on). Absent: off. |
| `cut_RoI_spot_xcenter` | float | profile | unset (see the description) | Spot RoI centre x [mm]. |
| `cut_RoI_spot_ycenter` | float | profile | unset (see the description) | Spot RoI centre y [mm]. |
| `cut_RoI_spot_radius_x` | float | profile | unset (see the description) | Spot RoI half axis x [mm]. |
| `cut_RoI_spot_radius_y` | float | profile | unset (see the description) | Spot RoI half axis y [mm]. |
| `cut_RoI_spot_theta_deg` | float | profile | unset (see the description) | Spot RoI tilt [degrees]. |
| `cut_RoI_btrfly` | bool | profile | `False` | The butterfly region of interest at the chip surface (cut_RoI_btrfly_*, needed when on; the Btrfly stage must be in cuts). Beam runs only: a cosmics job cannot switch it on, and the editor does not list it. Absent: off. |
| `cut_RoI_btrfly_xcenter` | map[str,float] | profile | unset (see the description) | Chip -> butterfly centre x [mm]. |
| `cut_RoI_btrfly_ycenter` | map[str,float] | profile | unset (see the description) | Chip -> butterfly centre y [mm]. |
| `cut_RoI_btrfly_long_radius` | float | profile | unset (see the description) | Butterfly long half axis [mm] (not used by the cut). |
| `cut_RoI_btrfly_shrt_radius` | float | profile | unset (see the description) | Butterfly short half axis [mm]. |
| `cut_RoI_btrfly_theta_deg` | float | profile | unset (see the description) | Butterfly tilt [degrees]. |
| `cut_RoI_btrfly_theta_curv` | float | profile | unset (see the description) | Butterfly curvature parameter. |
| `cut_maxcls` | float | profile | **required** | Reject tracks with a cluster larger than this (pixels), in the analysis and again in combine and the alignment fits. |
| `cut_allow_shared_clusters` | bool | profile | **required** | Allow several tracks to share a cluster (0: one-pass removal of the worse tracks). |
| `cut_allow_shared_clusters_iterative` | bool | profile | `False` | Remove shared clusters iteratively (best chi2 first, drop every track sharing its clusters, repeat). Not together with cut_allow_shared_clusters. |
| `cut_allow_multiple_trks_per_tunnel` | bool | profile | **required** | 0: keep only the best-chi2 track in each Hough tunnel. |
| `cut_allow_negative_yz_slope` | bool | profile | **required** | Allow tracks whose y falls with z. |
| `cut_theta2` | bool | profile | `False` | Cut on the fitted scattering theta2 at cut_theta2_max (only with fit_fixtheta2 = 0). Absent: off. |
| `cut_theta2_max` | float | profile | unset (see the description) | The theta2 cut value. |
| `cut_spot` | bool | profile | `False` | An elliptical spot cut on the track at the dipole exit (cut_spot_*, needed when on). Absent: off. |
| `cut_spot_radius_x` | float | profile | unset (see the description) | Spot half axis x [mm]. |
| `cut_spot_radius_y` | float | profile | unset (see the description) | Spot half axis y [mm]. |
| `cut_spot_xcenter` | float | profile | unset (see the description) | Spot centre x [mm]. |
| `cut_spot_ycenter` | float | profile | unset (see the description) | Spot centre y [mm]. |
| `cut_strip` | bool | profile | `False` | A rectangular strip cut on the track at the dipole exit (cut_strip_*, needed when on): /x - xcenter/ <= xwidth and /y - ycenter/ <= ywidth. Absent: off. |
| `cut_strip_xcenter` | float | profile | unset (see the description) | Strip centre x [mm]. |
| `cut_strip_ycenter` | float | profile | unset (see the description) | Strip centre y [mm]. |
| `cut_strip_xwidth` | float | profile | unset (see the description) | Strip half width x [mm] (the strip is xcenter +- xwidth). |
| `cut_strip_ywidth` | float | profile | unset (see the description) | Strip half width y [mm] (the strip is ycenter +- ywidth). |
| `cut_bdt` | bool | profile | `False` | E320 only: keep the tracks whose dark-current BDT score is at most the threshold of the working point cut_bdt_wp. The model refuses jobs outside its applies_to list (e320_jun2026 and e320_jun2026_* for the June 2026 model) and jobs whose seeding binning or alignment differ from its training. See docs/bdt.md. |
| `cut_bdt_model` | str | profile | `''` | The trained BDT: the name of a spec in config/bdt/ (its model is <output_root>/bdt/<name>/model.pkl, written by `wtracker bdt train`) or the path of a model.pkl. |
| `cut_bdt_wp` | float | profile | `0.1` | The working point: the signal efficiency of the BDT cut alone, w.r.t. the base selection of the training (for a model with MC: of the MC core particles crossing all planes). Any value in (0, 1]; the model maps it to a score threshold. |
| `combine_stave_tracks` | str | profile | `'all'` | Which tracks combine and the alignment fits use, by the staves their clusters are on: all, single (one stave only) or cross (both staves). The analysis keeps them all. One of: all, single, cross. |
| `combine_stave_id` | int | profile | `-1` | With combine_stave_tracks = single: which stave the tracks are on (-1 = either). |
| `combine_butterfly` | map[str,float] | profile | unset (see the description) | Per run (set it in the catalog's run overrides): a beam-shape cut that only combine and the alignment fits apply, {b, c, t_deg}. Every cluster must have /y'/ <= b sqrt(1 + (x'/c)^2), with (x', y') its offset [pixels] from combine_butterfly_center rotated by t_deg. Absent: off. |
| `combine_butterfly_center` | map[str,list[float]] | profile | unset (see the description) | Per run: chip -> the centre [x, y] of combine_butterfly, in pixels. |

## PLOT

| key | type | layer | default | description |
|---|---|---|---|---|
| `plot_online_evtdisp` | bool | profile | `False` | Event displays during the reconstruction: one HTML page per event in event_displays/, and index.html to browse them (docs/flow.md). |
| `plot_offline_evtdisp` | bool | profile | `False` | Event displays during the analysis of the pickles: one HTML page per event in event_displays/, and index.html to browse them. |
| `plot_evtdisp_allcls` | bool | profile | `False` | The event displays also draw, in gray, the clusters on no drawn track (offline needs a reco with saveprimitive_clusters = 1). |
| `plot_online_evtdisp_directoryORinline` | str | profile | `'inline'` | How the online html displays carry plotly.js: directory (one shared file, ~50 kB per page) or inline (~5 MB per page, each stands alone). One of: directory, inline. |
| `plot_offline_evtdisp_directoryORinline` | str | profile | `'directory'` | The same for the offline displays. One of: directory, inline. |

Keys per layer: setup 60, profile 163, alignment 14, run 3, total 240.
