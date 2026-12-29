# WTracker - written by Noam Tal Hod (noam.hod@weizmann.ac.il)
"""From the typed key values to the flat configuration map the code uses.

This is a faithful port of the old ``tracker_lib/config.py`` (``Config.set`` and ``Config.check_inputs``):
the map built here must be identical to the old one for every old config, which the legacy tests check.
The only differences on purpose:
  * the facility comes from the ``facility`` key (a table of config/facilities.toml), not from the input-file name;
  * the map has more entries: ``facility`` and its properties (``beam_line``, ``chip_pads``, ...) and the per-run
    alignment cuts ``algn_*``;
  * errors raise ConfigError instead of calling sys.exit.
"""
from __future__ import annotations

import math

import numpy as np

from ..errors import ConfigError
from .schema import BEAMQUALITY_KEYS, BUTTERFLY_KEYS, CUT_GROUPS, CUTFLOW_STAGES, DIPOLE_KEYS, NOISE_KEYS, SCHEMA, WINDOW_KEYS


# the map entries the old config.py did not have
# the facility's properties (config/facilities.toml), in the map under these names
FACILITY_KEYS = ("facility", "beam_line", "chip_pads", "chip_grid", "track_slopes", "boards_in_displays", "wall_page",
                 "run_digits")
NEW_KEYS = frozenset({*FACILITY_KEYS, "fit_kalman", "fit_kalman_pMeV",
                      "combine_butterfly", "combine_butterfly_center",
                      "cut_bdt", "cut_bdt_model", "cut_bdt_wp", "maxocc"})
# the map entries of the old config.py that are gone (their keys were removed)
DROPPED_KEYS = frozenset({"runnums", "cut_ROI_xmin", "cut_ROI_xmax", "cut_ROI_ymin", "cut_ROI_ymax"})
# map entries under their old names (the ported code reads these): schema key -> map name
_WORLD_OLD = ("zWindow", "xWindow", "yWindowMin", "xWindowWidth", "yWindowHeight", "Rpipe", "yMidWin2PipeCenter",
              "yZero2PipeTop")
MAP_NAMES = {"seed_cls_mult_low": "cls_mult_low", "seed_cls_mult_mid": "cls_mult_mid",
             "seed_cls_mult_hgh": "cls_mult_hgh", "seed_cls_mult_inf": "cls_mult_inf",
             **{f"world_{n}": n for n in _WORLD_OLD}}
# keys a job may leave out (the window and pipe, the dipole, the beam-quality windows, the noise-mask threshold, the
# parameters of the optional cuts): absent, they are not in the map at all (by map name)
OPTIONAL_MAP_KEYS = frozenset([MAP_NAMES.get(k.name, k.name) for k in SCHEMA
                               if k.default is None and (k.section in ("CUTS", "DIPOLE", "BEAMQUALITY", "NOISE")
                                                         or k.name.startswith("world_"))])
# added to the map at the place of the old config.py (in its ALIGNMENT part)
_LATER = ("use_large_clserr_for_algnmnt", "use_const_clserr_for_algnmnt")


def centre(points) -> list:
    """The mean [x, y, z] of the points, rounded to 1e-9 mm (so that three chips at y = 27.4 give 27.4)."""
    return [round(float(sum(p[i] for p in points) / len(points)), 9) for i in range(3)]


def stave_centre(m, stv) -> list:
    """The default pivot of a stave's rigid move: the centre of its chips (the mean of their rdetectors)."""
    pts = [m["rdetectors"][d] for d in m["detectors"] if m["det2stvchp"][d][0] == stv]
    if not pts:
        raise ConfigError(f"stave {stv} has no chips: give its ALIGNMENT.stavepivot")
    return centre(pts)


def stave_rotation(tx, ty, tz):
    """Lab-frame rotations by tx about x, then ty about y, then tz about z (radians): R = Rz*Ry*Rx."""
    cx, sx = math.cos(tx), math.sin(tx)
    cy, sy = math.cos(ty), math.sin(ty)
    cz, sz = math.cos(tz), math.sin(tz)
    Rx = np.array([[1, 0, 0], [0, cx, -sx], [0, sx, cx]])
    Ry = np.array([[cy, 0, sy], [0, 1, 0], [-sy, 0, cy]])
    Rz = np.array([[cz, -sz, 0], [sz, cz, 0], [0, 0, 1]])
    return Rz @ Ry @ Rx


def _xX0(items):
    return float(sum(it["thickness_mm"] / it["X0_mm"] for it in items))   # float: an empty list is 0.0, as the old code


def build_map(v: dict, warn=print, fac=None) -> dict:
    """v: key name -> typed value for every schema key (None for an unset optional key); fac: the Facility of
    v["facility"] (default: looked up in the repository's config/facilities.toml).
    Returns the flat map, in the order of the old config.py."""
    m: dict = {}
    add = m.__setitem__

    if fac is None:
        from .facilities import find
        fac = find(v["facility"])

    # ---------------------------------------------------------------- RUN
    for k in ("dbg", "isMC", "isFakeMC", "doVtx", "runtype", "checkbadtriggers", "iszerosuppressed",
              "skipclustering", "skiptracking", "doprintout", "saveprimitive_pixels", "saveprimitive_clusters"):
        add(k, v[k])
    add("hfilesufx", "_multiprocess_histograms" + ("_notrk" if m["skiptracking"] else ""))
    add("nmax2process", v["nmax2process"])
    add("first2process", v["first2process"] if v["first2process"] > 0 else 0)
    for k in ("nCPU", "nprintout", "skipmasking", "hists_light", "inputfile", "detevtlib", "is_file_per_shot"):
        add(k, v[k])
    # ---------------------------------------------------------------- BEAMQUALITY
    for k in ("toro_direction", "toro2040", "toro2452", "toro3163", "toro3255",
              "pmt_direction", "pmt3060", "pmt3070", "pmt3179", "pmt3350", "pmt3360",
              "radmon_direction", "radmon", "bpm_direction", "bpm_pb_3156", "bpm_q0_3218", "bpm_q1_3265", "bpm_q2_3315",
              "maxocc"):
        if v[k] is not None:   # absent (no beam-quality windows): not in the map
            add(k, v[k])
    # ---------------------------------------------------------------- CHIP (x and y are swapped in the lab)
    for k in ("npix_x", "npix_y", "pix_x", "pix_y"):
        add(k, v[k])
    add("chipX", m["npix_x"] * m["pix_x"])
    add("chipY", m["npix_y"] * m["pix_y"])
    add("npix_xlab", m["npix_y"])
    add("npix_ylab", m["npix_x"])
    add("pix_xlab", m["pix_y"])
    add("pix_ylab", m["pix_x"])
    add("chipXlab", m["chipY"])
    add("chipYlab", m["chipX"])
    # ---------------------------------------------------------------- SEED (with the multiplicity classes), LUT, VTX, CLUSTER
    for k in SCHEMA:
        if k.section in ("SEED", "LUT", "VTX", "CLUSTER") and k.name not in _LATER:
            add(MAP_NAMES.get(k.name, k.name), v[k.name])
    # ---------------------------------------------------------------- WORLD, NOISE
    add("worldbounds", v["worldbounds"])
    add("world", {axis: [b[0], b[1]] for axis, b in m["worldbounds"].items()})
    for k in ("pTrim", "zeroSupp", "nSigma"):
        if v[k] is not None:   # absent (no noise mask): not in the map
            add(k, v[k])
    # ---------------------------------------------------------------- DETECTOR
    for k in ("staves", "layers", "detectors", "det2stvchp", "rdetectors", "tandemlyrs"):
        add(k, v[k])
    zmin, zmax, frst, last = +1e20, -1e20, "", ""
    for det, r in m["rdetectors"].items():
        if r[2] < zmin:
            zmin, frst = r[2], det
        if r[2] > zmax:
            zmax, last = r[2], det
    add("det_frst", frst)
    add("det_last", last)
    add("stvchps", list(m["det2stvchp"].values()))
    stvchp2det = {stvchp: det for det, stvchp in m["det2stvchp"].items()}
    add("stvchp2det", stvchp2det)
    stv2det, det2stv = {s: [] for s in m["staves"]}, {}
    for stvchp, det in stvchp2det.items():
        stv2det[stvchp[0]].append(det)
        det2stv[det] = stvchp[0]
    add("stv2det", stv2det)
    add("det2stv", det2stv)
    det2tdm = {}
    for tdm, dets in m["tandemlyrs"].items():
        det2tdm[dets[0]] = tdm
        if len(dets) > 1:
            det2tdm[dets[1]] = tdm
    add("det2tdm", det2tdm)
    # ---------------------------------------------------------------- ALIGNMENT (the cluster errors: in CLUSTER now)
    add("use_large_clserr_for_algnmnt", v["use_large_clserr_for_algnmnt"])
    add("use_const_clserr_for_algnmnt", v["use_const_clserr_for_algnmnt"])
    add("misalignment", v["misalignment"])
    pars = {}
    for par in ("deltax", "deltay", "deltaz", "deltathetax", "deltathetay", "deltathetaz"):
        mm = v[par] or {}
        pars[par] = {stv: mm.get(stv, 0.) for stv in m["staves"]}
        pars[par].update({stv: x for stv, x in mm.items() if stv not in m["staves"]})  # kept for the check
    pivot = {stv: list(xyz) for stv, xyz in (v["stavepivot"] or {}).items()}
    pars["stavepivot"] = pivot
    add("stave_move_pars", pars)
    stave_move = {}
    for stv in m["staves"]:
        D = [pars["deltax"][stv], pars["deltay"][stv], pars["deltaz"][stv]]
        T = [pars["deltathetax"][stv] * np.pi / 180., pars["deltathetay"][stv] * np.pi / 180., pars["deltathetaz"][stv] * np.pi / 180.]
        on = any(x != 0 for x in D + T)
        M = stave_rotation(*T) - np.eye(3)
        P = pivot.get(stv, stave_centre(m, stv) if on else [0., 0., 0.])   # no pivot given: the stave's centre
        stave_move[stv] = {"on": on, "P": P, "D": D, "T": T, "M": M.tolist()}
    add("stave_move", stave_move)
    # the cuts of combine and the alignment fits under the old map names, which the ported code reads: the window is
    # the analysis window CUTS.cut_chi2dof (applied again to the analysed tracks), the stave split CUTS.combine_stave_*
    add("chi2dofalgnrange", v["cut_chi2dof"])
    add("chi2dofalgn_min", m["chi2dofalgnrange"][0])
    add("chi2dofalgn_max", m["chi2dofalgnrange"][1])
    add("alignment_stave_tracks", v["combine_stave_tracks"])
    add("alignment_stave", v["combine_stave_id"])
    add("alignment_shear_prior", v["alignment_shear_prior"])
    add("alignment_torsion_prior", v["alignment_torsion_prior"])
    add("alignment_zscale_prior", v["alignment_zscale_prior"] if v["alignment_zscale_prior"] is not None else m["alignment_shear_prior"])
    for k in ("axes2align", "naligniter", "alignmentbounds", "alignmentmethod", "alignmentwerr", "alignmentmintrks"):
        add(k, v[k])
    # ---------------------------------------------------------------- GLOBALIGNMENT
    add("global_corr_thetax", v["global_corr_thetax"] * np.pi / 180.)
    add("global_corr_thetay", v["global_corr_thetay"] * np.pi / 180.)
    add("global_corr_thetaz", v["global_corr_thetaz"] * np.pi / 180.)
    for k in ("global_corr_dx", "global_corr_dy", "global_corr_dz"):
        add(k, v[k])
    # ---------------------------------------------------------------- the window and pipe (WORLD.world_*), DIPOLE
    for n in _WORLD_OLD:
        if v[f"world_{n}"] is not None:   # absent: not in the map (no window / no pipe)
            add(n, v[f"world_{n}"])
    for k in SCHEMA:
        if k.section == "DIPOLE" and v[k.name] is not None:   # absent: no dipole
            add(k.name, v[k.name])
    # ---------------------------------------------------------------- TRANSFORMATIONS
    for axis in ("thetax", "thetay", "thetaz"):
        add(axis, {stv: deg * np.pi / 180. for stv, deg in v[axis].items()})
    for k in ("xOffset0", "yOffset0", "zOffset0", "yPipeTop2BoxBot", "yMidChip2BoxBot", "zWin2Box", "zBox2chip"):
        add(k, v[k])
    if fac.beam_line:   # E320: the offsets include the beam pipe, the box and the exit window
        if v["world_yZero2PipeTop"] is None:
            raise ConfigError(f"{fac.name} needs WORLD.world_yZero2PipeTop (y = 0 to the top of the beam pipe, part of the "
                              "global y offset of a facility with the beam line)")
        missing = [k for k in DIPOLE_KEYS if v[k] is None]
        if missing:
            raise ConfigError(f"{fac.name} needs the [DIPOLE] keys (the spectrometer dipole of its beam line); not set: {', '.join(missing)}")
        add("xGlobalOffset", m["xOffset0"])
        add("yGlobalOffset", m["yOffset0"] + m["yZero2PipeTop"] + m["yPipeTop2BoxBot"] + m["yMidChip2BoxBot"])
        add("zGlobalOffset", m["zOffset0"] + m["zWin2Box"] + m["zBox2chip"])
    else:
        add("xGlobalOffset", m["xOffset0"])
        add("yGlobalOffset", m["yOffset0"])
        add("zGlobalOffset", m["zOffset0"])
    add("offsets_x", {det: m["rdetectors"][det][0] for det in m["detectors"]})
    add("offsets_y", {det: m["rdetectors"][det][1] for det in m["detectors"]})
    add("offsets_z", {det: m["rdetectors"][det][2] for det in m["detectors"]})
    # ---------------------------------------------------------------- FIT
    for k in ("fit_method", "fit_chi2_fast", "fit_fixtheta2", "fit_theta2_pMeV", "fit_chi2_with_theta2"):
        add(k, v[k])
    material = {"full": 0.05 / 93.7, "extra": 0., "rows": None}
    if v["fit_material_full"] is not None:
        material["full"] = _xX0(v["fit_material_full"])
    if v["fit_material_extra"] is not None:
        material["extra"] = _xX0(v["fit_material_extra"])
    if v["fit_material_rows"] is not None:
        material["rows"] = list(v["fit_material_rows"])
    add("fit_material", material)
    add("fit_material_layers", v["fit_material_layers"] if v["fit_material_layers"] is not None else fac.material_layers)
    if m["fit_material_layers"]:
        if v["fit_material_full"] is None:
            material["full"] = 0.05 / 93.7 + 0.05 / 285.7  # the ELI chip: 50um Si + 50um Kapton
        add("fit_board", {"xX0": _xX0(v["fit_board_material"]) if v["fit_board_material"] is not None else 1.6 / 178.7,  # 1.6mm FR-4
                          "dz": dict(v["fit_board_dz"]) if v["fit_board_dz"] is not None else {0: +0.8, 1: -0.8},
                          "half": list(v["fit_board_half"]) if v["fit_board_half"] is not None else [35., 35.],
                          "hole": list(v["fit_board_hole"]) if v["fit_board_hole"] is not None else [-15.5, 15.5, -8.4, 4.6]})
        add("fit_air_X0", v["fit_air_X0"] if v["fit_air_X0"] is not None else 303900.)
        if len(m["fit_board"]["half"]) != 2 or len(m["fit_board"]["hole"]) != 4:
            raise ConfigError("fit_board_half needs 2 numbers and fit_board_hole needs 4")
        if any(stv not in m["fit_board"]["dz"] for stv in m["staves"]):
            raise ConfigError("fit_board_dz needs a value for every stave")
    add("fit_chi2_method0", v["fit_chi2_method0"])
    add("fit_chi2_method1", v["fit_chi2_method1"])
    # ---------------------------------------------------------------- CUTS
    add("cuts", v["cuts"])
    for k in ("cut_windowaprtr", "cut_flangeaprtr", "cut_dipoleaprtr"):
        add(k, v[k])
    add("cut_chi2dof", v["cut_chi2dof"])
    add("cut_chi2dof_min", m["cut_chi2dof"][0])
    add("cut_chi2dof_max", m["cut_chi2dof"][1])
    for k in SCHEMA:
        if (k.section == "CUTS" and k.name not in m and v[k.name] is not None   # an unset optional cut key: not in the map
                and k.name not in ("combine_stave_tracks", "combine_stave_id", "combine_butterfly", "combine_butterfly_center")):
            add(k.name, v[k.name])
    # ---------------------------------------------------------------- PLOT
    for k in ("plot_online_evtdisp", "plot_offline_evtdisp", "plot_evtdisp_allcls",
              "plot_online_evtdisp_directoryORinline", "plot_offline_evtdisp_directoryORinline"):
        add(k, v[k])
    # ---------------------------------------------------------------- new in WTracker
    add("facility", fac.name)                   # the facility's own name (RUN.facility may give an alias)
    add("beam_line", fac.beam_line)
    add("chip_pads", fac.chip_pads)
    add("chip_grid", fac.chip_grid)
    add("track_slopes", {"mx": fac.track_slopes_x, "my": fac.track_slopes_y})
    add("boards_in_displays", fac.boards(m["runtype"]))
    add("wall_page", fac.wall_page)
    add("run_digits", fac.run_digits)
    for k in ("combine_butterfly", "combine_butterfly_center"):
        add(k, v[k])
    add("fit_kalman", v["fit_kalman"])
    add("fit_kalman_pMeV", v["fit_kalman_pMeV"] if v["fit_kalman_pMeV"] is not None else m["fit_theta2_pMeV"])
    check(m, warn)
    return m


def check_cuts(m: dict) -> None:
    """The cuts a job may leave out: a switched-on cut needs its keys; the cut-flow labels are stages of the
    reconstruction; the butterfly cut needs its Btrfly stage; the window and the dipole are all or nothing."""
    if m["runtype"] == "cosmics":   # the butterfly is a beam shape (the user, 23 Dec 2026)
        # (a Btrfly stage with the cut off counts nothing: the old cosmics configs list it, and they load)
        on = (["cut_RoI_btrfly"] if m["cut_RoI_btrfly"] else []) \
            + [f"CUTS.{k}" for k in BUTTERFLY_KEYS if k.startswith("combine_") and m.get(k)]
        if on:
            raise ConfigError(f"the butterfly cut is for beam runs, and this is a cosmics job (RUN.runtype = cosmics): "
                              f"leave out {', '.join(on)}")
    for switch, keys in CUT_GROUPS.items():
        if m[switch]:
            missing = [k for k in keys if MAP_NAMES.get(k, k) not in m]
            if missing:
                raise ConfigError(f"{switch} is on but {', '.join(missing)} {'is' if len(missing) == 1 else 'are'} not set")
    unknown = [c for c in m["cuts"] if c not in CUTFLOW_STAGES]
    if unknown:
        raise ConfigError(f"CUTS.cuts: unknown stage(s) {unknown}; the stages are {list(CUTFLOW_STAGES)}")
    if len(set(m["cuts"])) != len(m["cuts"]):
        raise ConfigError(f"CUTS.cuts lists a stage twice: {m['cuts']}")
    if m["cut_RoI_btrfly"] and "Btrfly" not in m["cuts"]:
        raise ConfigError('cut_RoI_btrfly is on but CUTS.cuts has no "Btrfly" stage: add it, or switch the cut off')
    present = [k for k in WINDOW_KEYS if MAP_NAMES[k] in m]
    if present and len(present) != len(WINDOW_KEYS):
        raise ConfigError(f"the window needs all of {', '.join(WINDOW_KEYS)} or none (set: {', '.join(present)})")
    for keys, what in ((NOISE_KEYS, "the noise mask needs all of the [NOISE] keys or none"),
                       (BEAMQUALITY_KEYS, "the beam-quality selection needs all of the [BEAMQUALITY] windows and directions or none")):
        present = [k for k in keys if k in m]
        if present and len(present) != len(keys):
            raise ConfigError(f"{what} (missing: {', '.join(k for k in keys if k not in m)})")
    if not m["skipmasking"] and "nSigma" not in m:
        raise ConfigError("RUN.skipmasking is off (the noise mask is applied) but there is no [NOISE] (pTrim, zeroSupp, "
                          "nSigma, the mask threshold): set them, or RUN.skipmasking = true")
    present = [k for k in DIPOLE_KEYS if k in m]
    if present and len(present) != len(DIPOLE_KEYS):
        raise ConfigError(f"the dipole needs all of the [DIPOLE] keys or none (missing: {', '.join(k for k in DIPOLE_KEYS if k not in m)})")


def check(m: dict, warn=print) -> None:
    """The consistency checks of the old Config.check_inputs (and check_cuts)."""
    check_cuts(m)
    if m["cut_dk_algn"] == 1 and m["cut_antidk_algn"] == 1:
        raise ConfigError("cut_dk_algn and cut_antidk_algn cannot be both ==1")
    if m["cut_allow_shared_clusters"] and m["cut_allow_shared_clusters_iterative"]:
        raise ConfigError("cut_allow_shared_clusters and cut_allow_shared_clusters_iterative cannot be both ==1 - pick one")
    if m["alignment_stave_tracks"] not in ("all", "single", "cross"):
        raise ConfigError(f'CUTS.combine_stave_tracks={m["alignment_stave_tracks"]} must be one of: all, single, cross')
    if m["alignment_stave"] != -1 and m["alignment_stave"] not in m["staves"]:
        raise ConfigError(f'CUTS.combine_stave_id={m["alignment_stave"]} must be -1 or one of the staves {m["staves"]}')
    if m["alignment_stave"] != -1 and m["alignment_stave_tracks"] != "single":
        raise ConfigError(f'CUTS.combine_stave_id={m["alignment_stave"]} needs combine_stave_tracks=single (it is {m["alignment_stave_tracks"]})')
    for par, mm in m["stave_move_pars"].items():
        for stv in mm:
            if stv not in m["staves"]:
                raise ConfigError(f'{par}: stave {stv} is not one of the staves {m["staves"]}')
    for stv in m["staves"]:
        pv = m["stave_move_pars"]["stavepivot"].get(stv, None)
        if pv is not None and len(pv) != 3:
            raise ConfigError(f"stavepivot of stave {stv} must be x,y,z (got {pv})")
    for k in ("plot_online_evtdisp_directoryORinline", "plot_offline_evtdisp_directoryORinline"):
        if m[k] not in ("directory", "inline"):
            raise ConfigError(f'{k} must be "directory" or "inline", got "{m[k]}"')
    if m["fit_fixtheta2"] and m["cut_theta2"]:
        raise ConfigError("if fit_fixtheta2 is 1 then cannot cut on cut_theta2")
    if m["cut_bdt"]:
        if not m["beam_line"]:
            raise ConfigError(f"cut_bdt is the E320 dark-current BDT: it cannot be used for {m['facility']}")
        if not m["cut_bdt_model"]:
            raise ConfigError("cut_bdt needs cut_bdt_model (a spec name in config/bdt/ or a model.pkl)")
        if not 0 < m["cut_bdt_wp"] <= 1:
            raise ConfigError(f'cut_bdt_wp must be in (0, 1], it is {m["cut_bdt_wp"]}')
    if m["use_const_clserr_for_algnmnt"] > 0 and m["use_large_clserr_for_algnmnt"]:
        raise ConfigError(f'use_const_clserr_for_algnmnt ({m["use_const_clserr_for_algnmnt"]}) and use_large_clserr_for_algnmnt cannot both be set - pick one')
    if m["use_const_clserr_for_algnmnt"] < 0:
        raise ConfigError("use_const_clserr_for_algnmnt must be >=0 (it is a sigma in mm, 0 means off)")
    if m["fit_material_layers"] and m["runtype"] == "cosmics" and m["fit_theta2_pMeV"] < 2000:
        warn(f'WARNING: fit_material_layers is on with fit_theta2_pMeV={m["fit_theta2_pMeV"]:g}. for the cosmics use 2400 with it')
    if m["plot_evtdisp_allcls"] and m["plot_offline_evtdisp"] and not m["saveprimitive_clusters"]:
        warn("WARNING: plot_evtdisp_allcls=1 with saveprimitive_clusters=0: a reco with this config keeps only the track clusters, "
             "so the offline event displays cannot draw the others")
