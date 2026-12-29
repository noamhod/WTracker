# WTracker - written by Noam Tal Hod (noam.hod@weizmann.ac.il)
"""The configuration schema: every key, its section, type, layer, default and documentation.

This table is the single source of truth for the configuration. It drives
  * the TOML loader (type checking, unknown keys are errors),
  * the importer of the old ``.txt`` configs (``wtracker config import-legacy``),
  * the generated configuration reference (``docs/configuration.md``),
  * the web editor (grouping, help texts).

Layers (a convention for where a key normally lives; any layer file may set any key):
  * ``setup``     - the detector and the facility of one campaign: geometry, chips, material, beam line.
  * ``profile``   - the reconstruction/analysis choices: seeding, fits, cuts, plots, run options.
  * ``alignment`` - the alignment constants written by the alignment fitters.
  * ``run``       - per-run values, kept in the run catalog (input file, event range), never in a layer.

Types (as written in TOML -> as seen by the code):
  bool, int, float, str, list[float], list[int], list[str],
  range                  [min, max] with min < max
  map[str,float]         {ALPIDE_0 = 1.0, ...}
  map[int,float]         {"0" = 1.0, "1" = 2.0}          (TOML keys are strings; the code sees ints)
  map[str,pair]          {ALPIDE_0 = [0, 0], ...}        (stave, chip) -> tuple of two ints
  map[int,list[str]]     {"0" = ["ALPIDE_0"], ...}
  map[int,list[float]]   {"1" = [0.0, 27.4, 40.0], ...}
  map[str,list[float]]   {x = [-50.0, 50.0], ...}
  map[str,map[str,float]] {ALPIDE_0 = {dx = 0.0, dy = 0.0, theta = 0.0}, ...}
  material               [{name = "Si", thickness_mm = 0.05, X0_mm = 93.7}, ...]
"""
from __future__ import annotations

import re

from dataclasses import dataclass, field

REQUIRED = object()  # sentinel: the key must be set by some layer

TYPES = ("bool", "int", "float", "str", "list[float]", "list[int]", "list[str]", "range",
         "map[str,float]", "map[int,float]", "map[str,pair]", "map[int,list[str]]",
         "map[int,list[float]]", "map[str,list[float]]", "map[str,map[str,float]]", "material")
LAYERS = ("setup", "profile", "alignment", "run")


@dataclass(frozen=True)
class Key:
    section: str
    name: str
    type: str
    layer: str
    default: object = REQUIRED
    doc: str = ""
    choices: tuple = field(default_factory=tuple)

    @property
    def required(self) -> bool:
        return self.default is REQUIRED

    @property
    def path(self) -> str:
        return f"{self.section}.{self.name}"


def _k(section, name, type_, layer, default=REQUIRED, doc="", choices=()):
    assert type_ in TYPES, (name, type_)
    assert layer in LAYERS, (name, layer)
    return Key(section, name, type_, layer, default, doc, tuple(choices))


_MULT = ("low", "mid", "hgh", "inf")
_MULT_DOC = {"low": "the low", "mid": "the middle", "hgh": "the high", "inf": "the highest"}


def _seed_keys():
    out = []
    for m in _MULT:
        for axis in ("thetax", "rhox", "thetay", "rhoy"):
            out.append(_k("SEED", f"seed_{axis}_range_{m}", "list[float]", "profile",
                          doc=f"Hough-space range [min, max] of {axis} for events in {_MULT_DOC[m]} cluster-multiplicity class (see seed_cls_mult_*)."))
    for m in _MULT:
        for axis in ("thetax", "thetay", "rhox", "rhoy"):
            out.append(_k("SEED", f"seed_nbins_{axis}_{m}", "int", "profile",
                          doc=f"Number of Hough-space bins along {axis} in {_MULT_DOC[m]} multiplicity class. The 4D cell is the product of the four axes."))
    return out


def _lut_keys():
    out = []
    for m in _MULT:
        out.append(_k("LUT", f"lut_nbinsx_{m}", "int", "profile", doc=f"Lookup-table bins along x in {_MULT_DOC[m]} multiplicity class."))
        out.append(_k("LUT", f"lut_nbinsy_{m}", "int", "profile", doc=f"Lookup-table bins along y in {_MULT_DOC[m]} multiplicity class."))
    return out


def _beamquality_keys():
    out = [_k("BEAMQUALITY", "toro_direction", "str", "profile", None, doc="SLAC E320 only: how the toroid charge cut is applied (switched off with a leading 0 in the windows). The [BEAMQUALITY] windows and directions go together, and only `wtracker e320 beam-quality` reads them; absent (e.g. cosmics): that step cannot run.")]
    for t in ("toro2040", "toro2452", "toro3163", "toro3255"):
        out.append(_k("BEAMQUALITY", t, "list[float]", "profile", None, doc=f"SLAC E320 only: the window for toroid {t[4:]} in the beam-quality selection."))
    out.append(_k("BEAMQUALITY", "pmt_direction", "str", "profile", None, doc="SLAC E320 only: how the PMT cut is applied."))
    for p in ("pmt3060", "pmt3070", "pmt3179", "pmt3350", "pmt3360"):
        out.append(_k("BEAMQUALITY", p, "list[float]", "profile", None, doc=f"SLAC E320 only: the window for PMT {p[3:]} in the beam-quality selection."))
    out.append(_k("BEAMQUALITY", "radmon_direction", "str", "profile", None, doc="SLAC E320 only: how the radiation-monitor cut is applied."))
    out.append(_k("BEAMQUALITY", "radmon", "list[float]", "profile", None, doc="SLAC E320 only: the radiation-monitor window."))
    out.append(_k("BEAMQUALITY", "bpm_direction", "str", "profile", None, doc="SLAC E320 only: how the BPM cuts are applied."))
    for b in ("bpm_pb_3156", "bpm_q0_3218", "bpm_q1_3265", "bpm_q2_3315"):
        out.append(_k("BEAMQUALITY", b, "list[float]", "profile", None, doc=f"SLAC E320 only: the window for BPM {b[4:]} in the beam-quality selection."))
    out.append(_k("BEAMQUALITY", "maxocc", "float", "profile", 1e7, doc="SLAC E320 only: a trigger also fails when a chip has more fired pixels than this (1e7: no cut). The old trigger analyzer took it on the command line (-maxocc), so it is set per run in the catalogs; `e320 beam-quality --maxocc` overrides it."))
    return out


SCHEMA: list[Key] = [
    # ------------------------------------------------------------------ RUN
    _k("RUN", "facility", "str", "setup", doc="Which facility the setup belongs to: a table of config/facilities.toml (E320, ELI-NP, WLAB, ...) or one of its aliases (ELI = ELI-NP). The table says which parts of the code apply: the beam line (global offsets, EPICS, beam quality), the layout of the per-chip pages, the slope ranges, the material default, the boards in the displays, the run-folder names. Replaces the old guess from the input-file name."),
    _k("RUN", "dbg", "bool", "profile", False, "Print debug output."),
    _k("RUN", "isMC", "bool", "profile", False, "The input is simulation (mc_generator output)."),
    _k("RUN", "isFakeMC", "bool", "profile", False, "The simulation carries per-pixel truth (fake-MC mode); enables the truth branches and histograms."),
    _k("RUN", "doVtx", "bool", "profile", False, "Add the vertex (VTX section) as an extra point in the track fit."),
    _k("RUN", "runtype", "str", "profile", doc="beam or cosmics; changes some defaults and checks (e.g. the cosmics momentum warning).", choices=("beam", "cosmics")),
    _k("RUN", "checkbadtriggers", "bool", "profile", doc="Skip the triggers in the bad-trigger list made by the trigger analyzer (SLAC EPICS only)."),
    _k("RUN", "iszerosuppressed", "bool", "setup", doc="The raw data is zero suppressed (an event with no hits is still valid)."),
    _k("RUN", "skipclustering", "bool", "profile", False, "Stop after the pixel step (no clusters)."),
    _k("RUN", "skiptracking", "bool", "profile", False, "Stop after clustering (no seeding/fitting); the histogram file gets the suffix _notrk."),
    _k("RUN", "doprintout", "bool", "profile", False, "Print a summary line every nprintout events."),
    _k("RUN", "saveprimitive_pixels", "bool", "profile", False, "Keep all the (non-noisy) pixels of every event in the event files, and the pixel list of each cluster. Off: both are dropped (the event files are 30-45% smaller); analyze --eudaq needs it on."),
    _k("RUN", "saveprimitive_clusters", "bool", "profile", False, "Keep all the clusters of every event in the pickles (not only those on tracks), e.g. for plot_evtdisp_allcls."),
    _k("RUN", "nCPU", "int", "profile", doc="Number of worker processes."),
    _k("RUN", "nprintout", "int", "profile", 20, "Print every this many events when doprintout is on."),
    _k("RUN", "skipmasking", "bool", "profile", doc="Do not apply the noisy-pixel mask from the noise analyzer."),
    _k("RUN", "hists_light", "bool", "profile", doc="Store the large occupancy maps as TH2F and skip their Sumw2 (a big per-worker memory saving)."),
    _k("RUN", "detevtlib", "str", "setup", doc="The DetectorEvent dictionary version (a folder under DetectorEvent/) that can read this campaign's raw files."),
    _k("RUN", "is_file_per_shot", "bool", "setup", doc="1 when there is one file per beam shot and the run number needs the last two words of the file name (tree_..._Run1270_10.root); 0 for tree_RunNNN.root."),
    # per-run values: in the run catalog, not in the layers
    _k("RUN", "inputfile", "str", "run", doc="The raw input file of the run, relative to the data root. Set by the run catalog (or --input), never in a layer."),
    _k("RUN", "first2process", "int", "run", 0, "First event to process (0 = from the start). Per run in the catalog, or --first."),
    _k("RUN", "nmax2process", "int", "run", 0, "Number of events to process (0 = all). Per run in the catalog, or --nmax."),
    # ------------------------------------------------------------------ BEAMQUALITY
    *_beamquality_keys(),
    # ------------------------------------------------------------------ CHIP
    _k("CHIP", "npix_x", "int", "setup", doc="Pixels along the chip readout x (columns)."),
    _k("CHIP", "npix_y", "int", "setup", doc="Pixels along the chip readout y (rows)."),
    _k("CHIP", "pix_x", "float", "setup", doc="Pixel pitch along readout x [mm]."),
    _k("CHIP", "pix_y", "float", "setup", doc="Pixel pitch along readout y [mm]."),
    # ------------------------------------------------------------------ SEED
    _k("SEED", "seed_cls_mult_low", "float", "profile", doc="Upper edge of the low cluster-multiplicity class (clusters per layer); selects the low seeding/LUT binning (the *_low keys)."),
    _k("SEED", "seed_cls_mult_mid", "float", "profile", doc="Upper edge of the middle multiplicity class (the *_mid keys)."),
    _k("SEED", "seed_cls_mult_hgh", "float", "profile", doc="Upper edge of the high multiplicity class (the *_hgh keys)."),
    _k("SEED", "seed_cls_mult_inf", "float", "profile", doc="Upper edge of the highest class; events above it stop the seeder."),
    _k("SEED", "seed_allow_negative_vertical_inclination", "bool", "profile", doc="Allow seeds whose y falls with z (needed for cosmics)."),
    _k("SEED", "seed_maxcls_per_layer", "int", "profile", doc="Keep at most this many clusters per layer in a tunnel, the ones closest to the tunnel centre line. 0 = all."),
    _k("SEED", "seed_maxholes", "int", "profile", doc="At most this many chips a seed crosses with no cluster on them. Negative = off. Only meaningful where a tandem layer holds several chips."),
    _k("SEED", "seed_min_layerpairs", "int", "profile", doc="How many of the comb(layers,2) layer pairs must agree on a Hough cell for it to be a seed. 0 = all of them."),
    *_seed_keys(),
    # ------------------------------------------------------------------ LUT
    *_lut_keys(),
    _k("LUT", "lut_scaleX", "float", "profile", doc="Margin added to the chip size along x for the lookup table and occupancy maps (fraction of the chip size)."),
    _k("LUT", "lut_scaleY", "float", "profile", doc="Margin added to the chip size along y (fraction of the chip size)."),
    # ------------------------------------------------------------------ VTX
    _k("VTX", "xVtx", "float", "setup", doc="Vertex x used when doVtx is on [mm]."),
    _k("VTX", "yVtx", "float", "setup", doc="Vertex y [mm]."),
    _k("VTX", "zVtx", "float", "setup", doc="Vertex z [mm]."),
    _k("VTX", "exVtx", "float", "setup", doc="Vertex error along x [mm]."),
    _k("VTX", "eyVtx", "float", "setup", doc="Vertex error along y [mm]."),
    _k("VTX", "ezVtx", "float", "setup", doc="Vertex error along z [mm]."),
    # ------------------------------------------------------------------ CLUSTER
    _k("CLUSTER", "ezCls", "float", "setup", doc="Cluster position error along z [mm]."),
    _k("CLUSTER", "allow_diagonals", "bool", "profile", doc="Pixels touching only at a corner belong to the same cluster."),
    _k("CLUSTER", "use_large_clserr_for_algnmnt", "bool", "profile", False, "Use the full cluster size as the hit error (the first, unaligned step). Must be 1 when the misalignment is zero. Not together with use_const_clserr_for_algnmnt."),
    _k("CLUSTER", "use_const_clserr_for_algnmnt", "float", "profile", 0.005, "A constant hit error in mm (0.005 = 5 um) used everywhere: fit, stored chi2/dof, pulls, alignment. 0 = off: the cluster resolution (pixel pitch / sqrt(12 x cluster extent), x and y swapped into the lab frame), or the cluster size with use_large_clserr_for_algnmnt. Stored tracks must be read with the value they were fitted with."),
    # ------------------------------------------------------------------ WORLD
    _k("WORLD", "worldbounds", "map[str,list[float]]", "setup", doc="The world volume per axis, [min, max] in mm."),
    # the vacuum exit window and the beam pipe (E320): absent = none (not drawn, no window-plane histograms or page)
    _k("WORLD", "world_zWindow", "float", "setup", None, "z of the vacuum exit window [mm] (E320). Absent: no window (the five world_*Window* keys go together)."),
    _k("WORLD", "world_xWindow", "float", "setup", None, "x of the window centre [mm]."),
    _k("WORLD", "world_yWindowMin", "float", "setup", None, "Lower y edge of the window [mm]; also where the beam pipe is drawn."),
    _k("WORLD", "world_xWindowWidth", "float", "setup", None, "Window width [mm]."),
    _k("WORLD", "world_yWindowHeight", "float", "setup", None, "Window height [mm]."),
    _k("WORLD", "world_Rpipe", "float", "setup", None, "Beam-pipe radius [mm] (E320). Absent: no beam pipe in the event displays."),
    _k("WORLD", "world_yMidWin2PipeCenter", "float", "setup", None, "From the window middle to the pipe centre along y [mm] (not used by the code)."),
    _k("WORLD", "world_yZero2PipeTop", "float", "setup", None, "From y = 0 to the top of the pipe [mm]; part of the E320 global y offset, so E320 needs it."),
    # ------------------------------------------------------------------ NOISE
    _k("NOISE", "pTrim", "float", "profile", None, "Fraction trimmed from the per-pixel hit distribution before the noise mean and sigma are computed. The three [NOISE] keys go together: they make the noise mask from the noise scan, so they are needed when the mask is applied (RUN.skipmasking = false) and by `wtracker noise`; absent (e.g. beam runs, which skip the mask): no mask can be made."),
    _k("NOISE", "zeroSupp", "bool", "profile", None, "Ignore empty pixels in the noise estimate."),
    _k("NOISE", "nSigma", "float", "profile", None, "A pixel is noisy above mean + nSigma * sigma."),
    # ------------------------------------------------------------------ DETECTOR
    _k("DETECTOR", "staves", "list[int]", "setup", doc="The stave ids."),
    _k("DETECTOR", "layers", "int", "setup", doc="Number of tandem layers (a track needs a hit in every one)."),
    _k("DETECTOR", "detectors", "list[str]", "setup", doc="The chip names, e.g. ALPIDE_0 ... ALPIDE_9."),
    _k("DETECTOR", "det2stvchp", "map[str,pair]", "setup", doc="Chip name -> (stave, chip index on the stave)."),
    _k("DETECTOR", "rdetectors", "map[str,list[float]]", "setup", doc="Chip name -> nominal position [x, y, z] in mm."),
    _k("DETECTOR", "tandemlyrs", "map[int,list[str]]", "setup", doc="Tandem layer -> the chips in it."),
    # ------------------------------------------------------------------ ALIGNMENT (fit settings: profile)
    _k("ALIGNMENT", "alignment_shear_prior", "float", "profile", doc="Gaussian prior width on the shear weak mode: a shift of dx, dy growing linearly with z (from the mean z of the reference chips) [mm/mm]. 0 = off. Straight tracks cannot see it (every track takes a slightly different slope), so with one reference chip only this prior fixes it. 1e-5 (0.8 um at 80 mm, far below the resolution) means no shear; keep it (ELI cosmics, E320)."),
    _k("ALIGNMENT", "alignment_torsion_prior", "float", "profile", doc="Gaussian prior width on the torsion weak mode: a rotation (theta) growing linearly with z [rad/mm]. 0 = off. Unlike a shear it bends tracks that are inclined, so tracks with a spread of slopes measure it: cosmics leave it free (0; a very wide prior such as 1 is the same), ELI found ~0.1 mrad over the stave (~1e-6 rad/mm). Nearly parallel tracks (beam) do not measure it. Few tracks (e.g. the E320 cosmics): if the fitted torsion comes out well above 1e-5 rad/mm, it is not measured, and a prior of 1e-5 holds it like the shear."),
    _k("ALIGNMENT", "alignment_zscale_prior", "float", "profile", None, "Gaussian prior width on the z-scale weak mode: dz growing linearly with z, a stretch of the telescope [mm/mm]; used when z is in axes2align. Straight tracks cannot see it (it rescales every slope); only the multiple scattering does, weakly. In the ELI cosmics a 10x looser prior (1e-4) let dz drift by 3-4 um: keep 1e-5. Absent: the shear prior."),
    _k("ALIGNMENT", "axes2align", "str", "profile", doc="The alignment parameters to fit, e.g. xytheta, xyz, xythetaz."),
    _k("ALIGNMENT", "naligniter", "int", "profile", doc="Number of alignment fit iterations."),
    _k("ALIGNMENT", "alignmentbounds", "map[str,map[str,float]]", "profile", doc="Fit bounds per parameter: {dx = {min, max}, dy = ..., theta = ...}."),
    _k("ALIGNMENT", "alignmentmethod", "str", "profile", doc="The minimizer of the alignment fit."),
    _k("ALIGNMENT", "alignmentwerr", "bool", "profile", doc="0: minimize sqrt(dx^2+dy^2); 1: minimize sqrt((dx/ex)^2+(dy/ey)^2)."),
    _k("ALIGNMENT", "alignmentmintrks", "int", "profile", doc="Do not fit with fewer good tracks than this."),
    # ------------------------------------------------------------------ ALIGNMENT (constants: alignment layer)
    _k("ALIGNMENT", "misalignment", "map[str,map[str,float]]", "alignment", doc="Per-chip alignment constants: {ALPIDE_k = {dx, dy, theta, ...}} in mm and rad."),
    _k("ALIGNMENT", "stavepivot", "map[int,list[float]]", "alignment", None, "Stave -> the pivot [x, y, z] (mm, rdetectors frame) of the rigid stave move (the rotations turn about it). Absent (or a missing stave): the centre of the stave's chips, the mean of their rdetectors."),
    _k("ALIGNMENT", "deltax", "map[int,float]", "alignment", None, "Stave -> rigid shift along x [mm] (stave-to-stave alignment). Absent (or a missing stave): 0, no move."),
    _k("ALIGNMENT", "deltay", "map[int,float]", "alignment", None, "Stave -> rigid shift along y [mm]."),
    _k("ALIGNMENT", "deltaz", "map[int,float]", "alignment", None, "Stave -> rigid shift along z [mm]."),
    _k("ALIGNMENT", "deltathetax", "map[int,float]", "alignment", None, "Stave -> rigid rotation about the lab x axis, about the pivot [degrees]."),
    _k("ALIGNMENT", "deltathetay", "map[int,float]", "alignment", None, "Stave -> rigid rotation about the lab y axis [degrees]."),
    _k("ALIGNMENT", "deltathetaz", "map[int,float]", "alignment", None, "Stave -> rigid rotation about the lab z axis [degrees]."),
    # ------------------------------------------------------------------ GLOBALIGNMENT
    _k("GLOBALIGNMENT", "global_corr_thetax", "float", "alignment", doc="Global rotation of the whole tracker about x [degrees]."),
    _k("GLOBALIGNMENT", "global_corr_thetay", "float", "alignment", doc="Global rotation about y [degrees]."),
    _k("GLOBALIGNMENT", "global_corr_thetaz", "float", "alignment", doc="Global rotation about z [degrees]."),
    _k("GLOBALIGNMENT", "global_corr_dx", "float", "alignment", doc="Global shift along x [mm]."),
    _k("GLOBALIGNMENT", "global_corr_dy", "float", "alignment", doc="Global shift along y [mm]."),
    _k("GLOBALIGNMENT", "global_corr_dz", "float", "alignment", doc="Global shift along z [mm]."),
    # ------------------------------------------------------------------ DIPOLE (E320 beam line; all twelve or none, E320 needs them)
    _k("DIPOLE", "fDipoleTesla", "float", "setup", None, "Dipole field [T] (E320), B = p sin(theta)/(0.3 L). The twelve [DIPOLE] keys go together; absent: no dipole (no dipole-exit and flange planes, no momentum from the bend)."),
    _k("DIPOLE", "zDipoleLenghMeters", "float", "setup", None, "Dipole length [m]."),
    _k("DIPOLE", "zDipoleExit", "float", "setup", None, "z of the dipole exit [mm]."),
    _k("DIPOLE", "xDipoleExitMin", "float", "setup", None, "Dipole exit aperture, x min [mm]."),
    _k("DIPOLE", "xDipoleExitMax", "float", "setup", None, "Dipole exit aperture, x max [mm]."),
    _k("DIPOLE", "yDipoleExitMin", "float", "setup", None, "Dipole exit aperture, y min [mm]."),
    _k("DIPOLE", "yDipoleExitMax", "float", "setup", None, "Dipole exit aperture, y max [mm]."),
    _k("DIPOLE", "zFlangeExit", "float", "setup", None, "z of the flange exit [mm]."),
    _k("DIPOLE", "xFlangeMin", "float", "setup", None, "Flange aperture, x min [mm]."),
    _k("DIPOLE", "xFlangeMax", "float", "setup", None, "Flange aperture, x max [mm]."),
    _k("DIPOLE", "yFlangeMin", "float", "setup", None, "Flange aperture, y min [mm]."),
    _k("DIPOLE", "yFlangeMax", "float", "setup", None, "Flange aperture, y max [mm]."),
    # ------------------------------------------------------------------ TRANSFORMATIONS
    _k("TRANSFORMATIONS", "thetax", "map[int,float]", "setup", doc="Stave -> rotation about the x axis [degrees]."),
    _k("TRANSFORMATIONS", "thetay", "map[int,float]", "setup", doc="Stave -> rotation about the y axis [degrees]."),
    _k("TRANSFORMATIONS", "thetaz", "map[int,float]", "setup", doc="Stave -> rotation about the z axis [degrees]; +90 swaps the pixel axes with the lab axes."),
    _k("TRANSFORMATIONS", "xOffset0", "float", "setup", doc="Global x offset [mm]."),
    _k("TRANSFORMATIONS", "yOffset0", "float", "setup", doc="Global y offset [mm] (E320 adds the pipe/box/chip distances below)."),
    _k("TRANSFORMATIONS", "zOffset0", "float", "setup", doc="Global z offset [mm] (E320 adds zWin2Box and zBox2chip)."),
    _k("TRANSFORMATIONS", "yPipeTop2BoxBot", "float", "setup", doc="E320: from the pipe top to the box bottom [mm]."),
    _k("TRANSFORMATIONS", "yMidChip2BoxBot", "float", "setup", doc="E320: from the box bottom to the chip middle [mm]."),
    _k("TRANSFORMATIONS", "zWin2Box", "float", "setup", doc="E320: from the window to the box [mm]."),
    _k("TRANSFORMATIONS", "zBox2chip", "float", "setup", doc="E320: from the box to the first chip [mm]."),
    # ------------------------------------------------------------------ FIT
    _k("FIT", "fit_method", "str", "profile", doc="The track fit: CHI2, MLE or SVD.", choices=("CHI2", "MLE", "SVD")),
    _k("FIT", "fit_chi2_fast", "bool", "profile", doc="Use the fast closed-form chi2 line fit."),
    _k("FIT", "fit_fixtheta2", "bool", "profile", doc="Keep the MLE scattering term fixed (Highland at fit_theta2_pMeV) instead of fitting it."),
    _k("FIT", "fit_theta2_pMeV", "float", "profile", doc="The momentum [MeV] of the fixed Highland scattering term (beam: the beam momentum; cosmics: 2200-2400)."),
    _k("FIT", "fit_chi2_with_theta2", "bool", "profile", False, "The stored chi2 = r^T V^-1 r with the fixed theta2 (0: the measurement errors only)."),
    _k("FIT", "fit_kalman", "bool", "profile", False, "After the main fit, refit every track with the Kalman filter (straight lines, the scatterers of the material model, the momentum fit_kalman_pMeV) and keep it in the track; the analysis then adds <run>_kalman.pdf."),
    _k("FIT", "fit_kalman_pMeV", "float", "profile", None, "The momentum [MeV] the Kalman filter assumes for the scattering (it is not measured: there is no field). Absent: fit_theta2_pMeV."),
    _k("FIT", "fit_chi2_method0", "str", "profile", doc="The first-stage chi2 minimizer."),
    _k("FIT", "fit_chi2_method1", "list[str]", "profile", doc="The second-stage chi2 minimizers, tried in order."),
    _k("FIT", "fit_material_layers", "bool", "profile", None, "1: all the material between the first and last hit, layer by layer (chips, both staves' boards, air). Absent: 1 for ELI, 0 for E320."),
    _k("FIT", "fit_material_full", "material", "setup", None, "Material over the whole chip, for the scattering term. Absent: 50 um Si (with fit_material_layers: 50 um Si + 50 um Kapton)."),
    _k("FIT", "fit_material_extra", "material", "setup", None, "Extra material on the chip rows fit_material_rows only (e.g. the carrier board). Absent: none."),
    _k("FIT", "fit_material_rows", "list[float]", "setup", None, "Chip-frame rows (readout y, before any transformation) [min, max] that carry fit_material_extra."),
    _k("FIT", "fit_board_material", "material", "setup", None, "With fit_material_layers: the carrier board material. Absent: 1.6 mm FR-4."),
    _k("FIT", "fit_board_dz", "map[int,float]", "setup", None, "With fit_material_layers: board centre minus chip plane along lab z, per stave [mm]. Absent: {0: +0.8, 1: -0.8}."),
    _k("FIT", "fit_board_half", "list[float]", "setup", None, "With fit_material_layers: half sizes of the board along the chip's long and short side [mm]. Absent: [35, 35]."),
    _k("FIT", "fit_board_hole", "list[float]", "setup", None, "With fit_material_layers: the opening behind the chip from its centre [mm]: long min, max, short min, max. Absent: [-15.5, 15.5, -8.4, 4.6]."),
    _k("FIT", "fit_air_X0", "float", "setup", None, "With fit_material_layers: radiation length of air [mm], 0 = no air. Absent: 303900."),
    # ------------------------------------------------------------------ CUTS
    _k("CUTS", "cuts", "list[str]", "profile", doc="The cut-flow stages counted in h_cutflow, in order: any of All, BeamQC, 0Err, Non-empty, N_{hits/lyr}>0, N_{hits/lyr}^{ROI}>0, N_{cls/lyr}>0, N_{seeds}>0, Fitted, #chi^{2}/N_{DoF}#leqX, Geo, Btrfly. A stage left out is not counted. The butterfly cut (cut_RoI_btrfly) needs its Btrfly stage; a job without the stage leaves the cut and its cut_RoI_btrfly_* keys out."),
    _k("CUTS", "cut_windowaprtr", "bool", "profile", False, "E320: the track must pass through the vacuum window aperture (needs the WORLD.world_*Window* keys). Absent: off."),
    _k("CUTS", "cut_flangeaprtr", "bool", "profile", False, "E320: the track must pass through the flange aperture. Absent: off."),
    _k("CUTS", "cut_dipoleaprtr", "bool", "profile", False, "E320: the track must pass through the dipole exit aperture. Absent: off."),
    _k("CUTS", "cut_chi2dof", "range", "profile", doc="The chi2/dof window [min, max] of the selected tracks: the analysis keeps only these tracks, and combine and the alignment fits apply the window again (a narrower one there needs no new analysis)."),
    _k("CUTS", "cut_dk_algn", "bool", "profile", False, "Keep only the dark-current-like tracks in the alignment selection (by the residual window cut_dk_algn_*, needed when on). Absent: off."),
    _k("CUTS", "cut_antidk_algn", "bool", "profile", False, "Reject the dark-current-like tracks in the alignment selection (by the residual window cut_dk_algn_*, needed when on). Not together with cut_dk_algn. Absent: off."),
    _k("CUTS", "cut_dk_algn_det", "str", "profile", None, "The chip whose residuals define the dark-current window (cut_dk_algn / cut_antidk_algn)."),
    _k("CUTS", "cut_dk_algn_dxmin", "float", "profile", None, "Dark-current window, residual x min [mm]."),
    _k("CUTS", "cut_dk_algn_dxmax", "float", "profile", None, "Dark-current window, residual x max [mm]."),
    _k("CUTS", "cut_dk_algn_dymin", "float", "profile", None, "Dark-current window, residual y min [mm]."),
    _k("CUTS", "cut_dk_algn_dymax", "float", "profile", None, "Dark-current window, residual y max [mm]."),
    _k("CUTS", "cut_RoI_spot", "bool", "profile", False, "A tilted elliptical region of interest at the chip surface (cut_RoI_spot_*, needed when on). Absent: off."),
    _k("CUTS", "cut_RoI_spot_xcenter", "float", "profile", None, "Spot RoI centre x [mm]."),
    _k("CUTS", "cut_RoI_spot_ycenter", "float", "profile", None, "Spot RoI centre y [mm]."),
    _k("CUTS", "cut_RoI_spot_radius_x", "float", "profile", None, "Spot RoI half axis x [mm]."),
    _k("CUTS", "cut_RoI_spot_radius_y", "float", "profile", None, "Spot RoI half axis y [mm]."),
    _k("CUTS", "cut_RoI_spot_theta_deg", "float", "profile", None, "Spot RoI tilt [degrees]."),
    _k("CUTS", "cut_RoI_btrfly", "bool", "profile", False, "The butterfly region of interest at the chip surface (cut_RoI_btrfly_*, needed when on; the Btrfly stage must be in cuts). Beam runs only: a cosmics job cannot switch it on, and the editor does not list it. Absent: off."),
    _k("CUTS", "cut_RoI_btrfly_xcenter", "map[str,float]", "profile", None, "Chip -> butterfly centre x [mm]."),
    _k("CUTS", "cut_RoI_btrfly_ycenter", "map[str,float]", "profile", None, "Chip -> butterfly centre y [mm]."),
    _k("CUTS", "cut_RoI_btrfly_long_radius", "float", "profile", None, "Butterfly long half axis [mm] (not used by the cut)."),
    _k("CUTS", "cut_RoI_btrfly_shrt_radius", "float", "profile", None, "Butterfly short half axis [mm]."),
    _k("CUTS", "cut_RoI_btrfly_theta_deg", "float", "profile", None, "Butterfly tilt [degrees]."),
    _k("CUTS", "cut_RoI_btrfly_theta_curv", "float", "profile", None, "Butterfly curvature parameter."),
    _k("CUTS", "cut_maxcls", "float", "profile", doc="Reject tracks with a cluster larger than this (pixels), in the analysis and again in combine and the alignment fits."),
    _k("CUTS", "cut_allow_shared_clusters", "bool", "profile", doc="Allow several tracks to share a cluster (0: one-pass removal of the worse tracks)."),
    _k("CUTS", "cut_allow_shared_clusters_iterative", "bool", "profile", False, "Remove shared clusters iteratively (best chi2 first, drop every track sharing its clusters, repeat). Not together with cut_allow_shared_clusters."),
    _k("CUTS", "cut_allow_multiple_trks_per_tunnel", "bool", "profile", doc="0: keep only the best-chi2 track in each Hough tunnel."),
    _k("CUTS", "cut_allow_negative_yz_slope", "bool", "profile", doc="Allow tracks whose y falls with z."),
    _k("CUTS", "cut_theta2", "bool", "profile", False, "Cut on the fitted scattering theta2 at cut_theta2_max (only with fit_fixtheta2 = 0). Absent: off."),
    _k("CUTS", "cut_theta2_max", "float", "profile", None, "The theta2 cut value."),
    _k("CUTS", "cut_spot", "bool", "profile", False, "An elliptical spot cut on the track at the dipole exit (cut_spot_*, needed when on). Absent: off."),
    _k("CUTS", "cut_spot_radius_x", "float", "profile", None, "Spot half axis x [mm]."),
    _k("CUTS", "cut_spot_radius_y", "float", "profile", None, "Spot half axis y [mm]."),
    _k("CUTS", "cut_spot_xcenter", "float", "profile", None, "Spot centre x [mm]."),
    _k("CUTS", "cut_spot_ycenter", "float", "profile", None, "Spot centre y [mm]."),
    _k("CUTS", "cut_strip", "bool", "profile", False, "A rectangular strip cut on the track at the dipole exit (cut_strip_*, needed when on): |x - xcenter| <= xwidth and |y - ycenter| <= ywidth. Absent: off."),
    _k("CUTS", "cut_strip_xcenter", "float", "profile", None, "Strip centre x [mm]."),
    _k("CUTS", "cut_strip_ycenter", "float", "profile", None, "Strip centre y [mm]."),
    _k("CUTS", "cut_strip_xwidth", "float", "profile", None, "Strip half width x [mm] (the strip is xcenter +- xwidth)."),
    _k("CUTS", "cut_strip_ywidth", "float", "profile", None, "Strip half width y [mm] (the strip is ycenter +- ywidth)."),
    # the dark-current BDT (E320; `wtracker bdt`): applied in the analysis after the shared-cluster removal, before the butterfly
    _k("CUTS", "cut_bdt", "bool", "profile", False, "E320 only: keep the tracks whose dark-current BDT score is at most the threshold of the working point cut_bdt_wp. The model refuses jobs outside its applies_to list (e320_jun2026 and e320_jun2026_* for the June 2026 model) and jobs whose seeding binning or alignment differ from its training. See docs/bdt.md."),
    _k("CUTS", "cut_bdt_model", "str", "profile", "", "The trained BDT: the name of a spec in config/bdt/ (its model is <output_root>/bdt/<name>/model.pkl, written by `wtracker bdt train`) or the path of a model.pkl."),
    _k("CUTS", "cut_bdt_wp", "float", "profile", 0.10, "The working point: the signal efficiency of the BDT cut alone, w.r.t. the base selection of the training (for a model with MC: of the MC core particles crossing all planes). Any value in (0, 1]; the model maps it to a score threshold."),
    # the cuts that only `wtracker combine` and the alignment fits apply, not the analysis (the user, 24 Dec 2026: no
    # [COMBINE] section; every other CUTS key acts in the analysis and is applied again by combine and the fits)
    _k("CUTS", "combine_stave_tracks", "str", "profile", "all", "Which tracks combine and the alignment fits use, by the staves their clusters are on: all, single (one stave only) or cross (both staves). The analysis keeps them all.", ("all", "single", "cross")),
    _k("CUTS", "combine_stave_id", "int", "profile", -1, "With combine_stave_tracks = single: which stave the tracks are on (-1 = either)."),
    _k("CUTS", "combine_butterfly", "map[str,float]", "profile", None, "Per run (set it in the catalog's run overrides): a beam-shape cut that only combine and the alignment fits apply, {b, c, t_deg}. Every cluster must have |y'| <= b sqrt(1 + (x'/c)^2), with (x', y') its offset [pixels] from combine_butterfly_center rotated by t_deg. Absent: off."),
    _k("CUTS", "combine_butterfly_center", "map[str,list[float]]", "profile", None, "Per run: chip -> the centre [x, y] of combine_butterfly, in pixels."),
    # ------------------------------------------------------------------ PLOT
    _k("PLOT", "plot_online_evtdisp", "bool", "profile", False, "Event displays during the reconstruction: one HTML page per event in event_displays/, and index.html to browse them (docs/flow.md)."),
    _k("PLOT", "plot_offline_evtdisp", "bool", "profile", False, "Event displays during the analysis of the pickles: one HTML page per event in event_displays/, and index.html to browse them."),
    _k("PLOT", "plot_evtdisp_allcls", "bool", "profile", False, "The event displays also draw, in gray, the clusters on no drawn track (offline needs a reco with saveprimitive_clusters = 1)."),
    _k("PLOT", "plot_online_evtdisp_directoryORinline", "str", "profile", "inline", "How the online html displays carry plotly.js: directory (one shared file, ~50 kB per page) or inline (~5 MB per page, each stands alone).", ("directory", "inline")),
    _k("PLOT", "plot_offline_evtdisp_directoryORinline", "str", "profile", "directory", "The same for the offline displays.", ("directory", "inline")),
]

BY_PATH: dict[str, Key] = {k.path: k for k in SCHEMA}
BY_NAME: dict[str, Key] = {}
for _key in SCHEMA:
    assert _key.name not in BY_NAME, f"duplicate key name {_key.name}"
    BY_NAME[_key.name] = _key
SECTIONS: list[str] = list(dict.fromkeys(k.section for k in SCHEMA))

# keys that the code derives (they never appear in a file)
DERIVED_NAMES = ("hfilesufx", "chipX", "chipY", "npix_xlab", "npix_ylab", "pix_xlab", "pix_ylab", "chipXlab", "chipYlab",
                 "world", "det_frst", "det_last", "stvchps", "stvchp2det", "stv2det", "det2stv", "det2tdm",
                 "stave_move_pars", "stave_move", "chi2dofalgn_min", "chi2dofalgn_max",
                 "xGlobalOffset", "yGlobalOffset", "zGlobalOffset", "offsets_x", "offsets_y", "offsets_z",
                 "fit_material", "fit_board", "cut_chi2dof_min", "cut_chi2dof_max",
                 "beam_line", "chip_pads", "chip_grid", "track_slopes", "boards_in_displays", "wall_page", "run_digits")


# keys that were renamed: the loader names the new key when it meets an old one (the importer of the old .txt
# configs translates them)
RENAMED = {
    "ALIGNMENT.alignment_stave_tracks": "CUTS.combine_stave_tracks",
    "ALIGNMENT.alignment_stave": "CUTS.combine_stave_id",
    "ALIGNMENT.algn_butterfly": "CUTS.combine_butterfly",
    "ALIGNMENT.algn_butterfly_center": "CUTS.combine_butterfly_center",
    "COMBINE.combine_stave_tracks": "CUTS.combine_stave_tracks",
    "COMBINE.combine_stave": "CUTS.combine_stave_id",
    "COMBINE.combine_butterfly": "CUTS.combine_butterfly",
    "COMBINE.combine_butterfly_center": "CUTS.combine_butterfly_center",
    "CLUSTERSMULT.cls_mult_low": "SEED.seed_cls_mult_low",
    "CLUSTERSMULT.cls_mult_mid": "SEED.seed_cls_mult_mid",
    "CLUSTERSMULT.cls_mult_hgh": "SEED.seed_cls_mult_hgh",
    "CLUSTERSMULT.cls_mult_inf": "SEED.seed_cls_mult_inf",
    "ALIGNMENT.use_large_clserr_for_algnmnt": "CLUSTER.use_large_clserr_for_algnmnt",
    "ALIGNMENT.use_const_clserr_for_algnmnt": "CLUSTER.use_const_clserr_for_algnmnt",
    **{f"GLOBALALIGNMENT.global_corr_{p}": f"GLOBALIGNMENT.global_corr_{p}" for p in ("thetax", "thetay", "thetaz", "dx", "dy", "dz")},
    **{f"WINDOW.{n}": f"WORLD.world_{n}" for n in ("zWindow", "xWindow", "yWindowMin", "xWindowWidth", "yWindowHeight")},
    **{f"BEAMPIPE.{n}": f"WORLD.world_{n}" for n in ("Rpipe", "yMidWin2PipeCenter", "yZero2PipeTop")},
}

# the vacuum exit window (all five or none)
WINDOW_KEYS = ("world_zWindow", "world_xWindow", "world_yWindowMin", "world_xWindowWidth", "world_yWindowHeight")

# the cut-flow stages of the reconstruction, the labels CUTS.cuts may list (in this order)
CUTFLOW_STAGES = ("All", "BeamQC", "0Err", "Non-empty", "N_{hits/lyr}>0", "N_{hits/lyr}^{ROI}>0", "N_{cls/lyr}>0",
                  "N_{seeds}>0", "Fitted", "#chi^{2}/N_{DoF}#leqX", "Geo", "Btrfly")

# the cuts a job may leave out: the switch (absent = off) -> the keys the cut reads, needed when it is on
_DK = ("cut_dk_algn_det", "cut_dk_algn_dxmin", "cut_dk_algn_dxmax", "cut_dk_algn_dymin", "cut_dk_algn_dymax")
# the dipole of the E320 beam line (all twelve or none)
NOISE_KEYS = ("pTrim", "zeroSupp", "nSigma")
BEAMQUALITY_KEYS = tuple(k.name for k in _beamquality_keys() if k.default is None)
# the butterfly (a beam shape): not for cosmics jobs (the user, 23 Dec 2026), which neither list nor switch it on
BUTTERFLY_KEYS = ("cut_RoI_btrfly", "cut_RoI_btrfly_xcenter", "cut_RoI_btrfly_ycenter", "cut_RoI_btrfly_long_radius",
                  "cut_RoI_btrfly_shrt_radius", "cut_RoI_btrfly_theta_deg", "cut_RoI_btrfly_theta_curv",
                  "combine_butterfly", "combine_butterfly_center")
STAVE_KEYS = ("stavepivot", "deltax", "deltay", "deltaz", "deltathetax", "deltathetay", "deltathetaz")
DIPOLE_KEYS = ("fDipoleTesla", "zDipoleLenghMeters", "zDipoleExit", "xDipoleExitMin", "xDipoleExitMax", "yDipoleExitMin",
               "yDipoleExitMax", "zFlangeExit", "xFlangeMin", "xFlangeMax", "yFlangeMin", "yFlangeMax")
CUT_GROUPS = {
    "cut_windowaprtr": WINDOW_KEYS,
    "cut_flangeaprtr": ("zFlangeExit", "xFlangeMin", "xFlangeMax", "yFlangeMin", "yFlangeMax"),
    "cut_dipoleaprtr": ("zDipoleExit", "xDipoleExitMin", "xDipoleExitMax", "yDipoleExitMin", "yDipoleExitMax"),
    "cut_dk_algn": _DK,
    "cut_antidk_algn": _DK,
    "cut_RoI_spot": ("cut_RoI_spot_xcenter", "cut_RoI_spot_ycenter", "cut_RoI_spot_radius_x", "cut_RoI_spot_radius_y",
                     "cut_RoI_spot_theta_deg"),
    "cut_RoI_btrfly": ("cut_RoI_btrfly_xcenter", "cut_RoI_btrfly_ycenter", "cut_RoI_btrfly_shrt_radius",
                       "cut_RoI_btrfly_theta_deg", "cut_RoI_btrfly_theta_curv"),
    "cut_theta2": ("cut_theta2_max",),
    "cut_spot": ("cut_spot_radius_x", "cut_spot_radius_y", "cut_spot_xcenter", "cut_spot_ycenter", "zDipoleExit"),
    "cut_strip": ("cut_strip_xcenter", "cut_strip_ycenter", "cut_strip_xwidth", "cut_strip_ywidth", "zDipoleExit"),
}

# keys that were removed: a file that still sets one gets this reason (the importer of the old .txt configs drops them)
REMOVED = {
    "MULTIRUN.runnums": "the old multi-run post-processing list, no longer used (a job lists its runs in [job] runs)",
    **{f"CUTS.cut_ROI_{n}": "a pixel region of interest the code never read" for n in ("xmin", "xmax", "ymin", "ymax")},
    # the [COMBINE] section (the user, 24 Dec 2026): combine and the alignment fits apply the CUTS again
    **{k: ("combine and the alignment fits apply CUTS.cut_chi2dof again to the tracks of the analysis; a narrower window "
           "for them alone: the cuts field of the combine step in `wtracker web`, or --set 'CUTS.cut_chi2dof=[a, b]'")
       for k in ("COMBINE.combine_chi2dof", "ALIGNMENT.chi2dofalgnrange")},
    "COMBINE.combine_maxcls": ("combine and the alignment fits apply CUTS.cut_maxcls again; a smaller value for them alone: "
                               "the cuts field of the combine step in `wtracker web`, or --set CUTS.cut_maxcls=N"),
    **{k: ("the strip at the dipole exit is CUTS.cut_strip with cut_strip_xcenter, cut_strip_ycenter, cut_strip_xwidth "
           "and cut_strip_ywidth (it acts in the analysis too; for combine and the fits alone, switch it on in the cuts "
           "field of the combine step)") for k in ("COMBINE.combine_strip", "ALIGNMENT.algn_strip")},
    **{k: "no configuration set it; the spot at the dipole exit is CUTS.cut_spot with cut_spot_*"
       for k in ("COMBINE.combine_spot", "ALIGNMENT.algn_spot")},
}


# ----------------------------------------------------------------------------- groups of keys (for the editor)
GROUP_MAX = 8  # a prefix shared by more keys is split one word further


def _group_words(name: str) -> list[str]:
    """The words of a key name for grouping: split at "_", and the first word also where its digits start
    (toro2040 -> toro, 2040; chi2 in fit_chi2_fast stays); "antidk" counts as "dk" (cut_dk* and cut_antidk* together)."""
    w = name.split("_")
    m = re.match(r"([A-Za-z]+)(\d.*)$", w[0])
    if m:
        w = [m.group(1), m.group(2)] + w[1:]
    return ["dk" if x == "antidk" else x for x in w]


def _written_prefix(name: str, i: int) -> str:
    """The first i grouping words of a name as they are written (cut_antidk for cut_antidk_algn, toro for toro2040)."""
    parts = name.split("_")
    for k in range(1, len(parts) + 1):
        pre = "_".join(parts[:k])
        w = _group_words(pre)
        if len(w) >= i:
            return pre if len(w) == i else "_".join(w[:i])  # more words: the first word was split at its digits
    return name


def key_groups(names: list[str]) -> dict:
    """{name: group label or None} for the keys of one section: keys that share a name prefix form a group (at least
    2 keys). The prefix is the shortest one shared by at most GROUP_MAX keys and by at most half of the section (so
    cut_* or seed_* is not a group, and cut_RoI_spot* and cut_RoI_btrfly* are two)."""
    words = {n: _group_words(n) for n in names}
    out = {}
    for n in names:
        out[n] = None
        for i in range(1, len(words[n]) + 1):
            p = words[n][:i]
            members = [m for m in names if words[m][:i] == p]
            if 2 <= len(members) <= GROUP_MAX and len(members) <= len(names) / 2:
                out[n] = ", ".join(dict.fromkeys(_written_prefix(m, i) + "*" for m in members))  # cut_dk*, cut_antidk*
                break
    return out


def keys_in_layer(layer: str) -> list[Key]:
    return [k for k in SCHEMA if k.layer == layer]
