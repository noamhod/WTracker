# WTracker - written by Noam Tal Hod (noam.hod@weizmann.ac.il)
"""Pixels: reading them from a raw event, the pixel-matrix bin numbering, and the noise mask.

A port of the old tracker_lib/Pixels.py and noise.py. The pixel identity used by the noise mask is the
global bin number of the old pixel-occupancy TH2 (x and y axes from -0.5 to npix+0.5 with npix+1 bins);
PixelMatrix computes it without ROOT, exactly as TH2::FindBin does.
"""
from __future__ import annotations

import numpy as np

from ..objects import Hit


class PixelMatrix:
    """The global bin numbers of the old per-chip pixel-occupancy histogram (TH2 with under/overflow bins)."""

    def __init__(self, npix_x: int, npix_y: int):
        self.nx, self.xmin, self.xmax = npix_x + 1, -0.5, npix_x + 0.5
        self.ny, self.ymin, self.ymax = npix_y + 1, -0.5, npix_y + 0.5

    @classmethod
    def from_config(cls, cfg):
        return cls(cfg["npix_x"], cfg["npix_y"])

    @staticmethod
    def _axis_bin(v, n, vmin, vmax):
        # TAxis::FindBin for fixed bins
        if v < vmin:
            return 0
        if not v < vmax:
            return n + 1
        return 1 + int(n * (v - vmin) / (vmax - vmin))

    def find_bin(self, ix, iy) -> int:
        bx = self._axis_bin(ix, self.nx, self.xmin, self.xmax)
        by = self._axis_bin(iy, self.ny, self.ymin, self.ymax)
        return bx + (self.nx + 2) * by

    def bin_center_x(self, bx):
        return self.xmin + (bx - 0.5) * (self.xmax - self.xmin) / self.nx

    def bin_center_y(self, by):
        return self.ymin + (by - 0.5) * (self.ymax - self.ymin) / self.ny


# ----------------------------------------------------------------------------- reading the raw event
def _truth_map(evt) -> dict:
    """Fake-MC truth per (chip index, ix, iy)."""
    truth = {}
    n = evt.t_ix.size()
    for i in range(n):
        truth[(int(evt.t_det[i]), int(evt.t_ix[i]), int(evt.t_iy[i]))] = {
            "pid": int(evt.t_pid[i]),
            "xtrue": float(evt.t_xtrue[i]), "ytrue": float(evt.t_ytrue[i]),
            "xsmr": float(evt.t_xsmr[i]), "ysmr": float(evt.t_ysmr[i]),
            "E": float(evt.t_E[i]),
            "thx": float(evt.t_thx[i]), "thy": float(evt.t_thy[i]),
            "vx": float(evt.t_vx[i]), "vy": float(evt.t_vy[i]), "vz": float(evt.t_vz[i])}
    return truth


def pixels_from_event(evt, geo, matrix: PixelMatrix, roi=None, max_frac=1, preprocessed=False, log=print):
    """The fired pixels of one raw event (the tree entry, with .event.st_ev_buffer): returns
    (active tandem layers, active staves, active chips, {det: [Hit]}). Repeated pixels are kept once.
    roi: {"ix": {"min", "max"}, "iy": {...}} to keep only a region. max_frac: a chip with more than this fraction of
    its pixels fired is skipped. (old: Pixels.get_all_pixels)"""
    cfg = geo.cfg
    roi = roi or {}
    pixels = {det: [] for det in cfg["detectors"]}
    seen = {det: set() for det in cfg["detectors"]}
    truthmap = {}
    if cfg["isMC"] and cfg["isFakeMC"]:
        try:
            truthmap = _truth_map(evt)
        except Exception as e:
            log(f"isFakeMC is on but the truth branches could not be read: {e}")
    # how the pixel (ix, iy) is stored depends on the input
    as_pair = (not cfg["isMC"] and not preprocessed) or (cfg["isMC"] and cfg["isFakeMC"])
    n_active_staves = 0
    n_active_chips = 0
    staves = evt.event.st_ev_buffer
    for istv in range(staves.size()):
        staveid = staves[istv].stave_id
        chips = staves[istv].ch_ev_buffer
        for ichp in range(chips.size()):
            stvchp = (staveid, chips[ichp].chip_id)
            if stvchp not in cfg["stvchps"]:
                continue
            detector = cfg["stvchp2det"][stvchp]
            hits = chips[ichp].hits
            nhits = hits.size()
            if nhits > max_frac * cfg["npix_x"] * cfg["npix_y"]:
                log(f"Event {evt.event.trg_n} has too many pixels ({nhits}) in {detector} --> skipping")
                continue
            if nhits < 1 and cfg["iszerosuppressed"]:
                log(f"Problem with zero-suppression in stvchp={stvchp} --> detector={detector}, nhits={nhits}")
            n_active_chips += (nhits > 0)
            idet = cfg["detectors"].index(detector)
            for ipix in range(nhits):
                if as_pair:
                    ix, iy = hits[ipix]
                else:
                    ix, iy = hits[ipix].ix, hits[ipix].iy
                if roi:
                    if "ix" in roi and (ix < roi["ix"]["min"] or ix > roi["ix"]["max"]):
                        continue
                    if "iy" in roi and (iy < roi["iy"]["min"] or iy > roi["iy"]["max"]):
                        continue
                if (ix, iy) in seen[detector]:
                    continue
                seen[detector].add((ix, iy))
                raw = matrix.find_bin(ix, iy)
                tr = truthmap.get((idet, ix, iy), None) if truthmap else None
                pixels[detector].append(Hit(detector, ix, iy, raw, tr, geo=geo))
            # KNOWN QUIRK kept from the old code: counted per processed chip, not per stave (only fills h_nStaves)
            n_active_staves += 1
    n_active_layers = int(geo.count_active_layers(pixels))
    return n_active_layers, n_active_staves, n_active_chips, pixels


# ----------------------------------------------------------------------------- noise
def trim_noise(contents, p_trim, zero_suppression=False, log=print):
    """Mean and spread of the per-pixel hit counts without the busiest p_trim fraction. contents: the bin contents
    of the 1D occupancy histogram, bins 0..nbins (the underflow bin included, as the old code did)."""
    arr = sorted(y for y in contents if not (zero_suppression and y <= 0))
    npixels = len(arr)
    n_trim = int(p_trim * npixels)
    log(f"(fired npixels={npixels}) * (pTrim={p_trim}) --> nTrim={n_trim}")
    if npixels == 0:   # a chip with no hit (zero suppression): nothing to mask (was a NaN threshold and a crash)
        return 0.0, 0.0
    avg = np.average(arr[:-n_trim]) if (npixels and n_trim > 0) else np.average(arr)
    std = np.std(arr[:-n_trim]) if (npixels and n_trim > 0) else np.std(arr)
    if std == 0:
        std = avg
    return avg, std


def noise_threshold(contents, p_trim, nsigma, zero_suppression=False, log=print):
    """(mean, spread, threshold): a pixel with more hits than the threshold is noisy."""
    avg, std = trim_noise(contents, p_trim, zero_suppression, log)
    if avg < 0 and std < 0:
        log("Warning: no trimming")
        return avg, std, 0
    threshold = int(avg + nsigma * std) if std > 0 else int(avg + 1)
    return avg, std, threshold


def pixels_to_mask(h2_contents, matrix: PixelMatrix, threshold) -> dict:
    """{global bin: [x, y]} of the pixels with more hits than the threshold. h2_contents: the 2D occupancy contents
    indexed [bx, by] over bins 0..nbins of each axis (the underflow included, as the old code did)."""
    masked = {}
    for bx in range(matrix.nx + 1):
        for by in range(matrix.ny + 1):
            x = int(matrix.bin_center_x(bx))
            y = int(matrix.bin_center_y(by))
            if h2_contents[bx][by] > threshold:
                masked[matrix.find_bin(x, y)] = [x, y]
    return masked


def good_pixels(pixels, masked: dict, matrix: PixelMatrix) -> list:
    """The pixels that are not masked."""
    return [p for p in pixels if matrix.find_bin(p.x, p.y) not in masked]


def empty_mask(cfg) -> dict:
    return {det: {} for det in cfg["detectors"]}


# ----------------------------------------------------------------------------- DAQ errors
DAQ_ERRORS = ["BUSY_VIOLATION", "INCOMPLETE", "STROBE_EXTENDED", "BUSY_TRANSITION",
              "END_OF_RUN", "OVERFLOW", "TIMEOUT", "HEADER_ERROR",
              "DECODER_10B8B_ERROR", "EVENT_OVERSIZE_ERROR"]
_DAQ_FLAGS = [("is_busy_violation", "BUSY_VIOLATION"), ("is_flushed_incomplete", "INCOMPLETE"),
              ("is_strobe_extended", "STROBE_EXTENDED"), ("is_busy_transition", "BUSY_TRANSITION"),
              ("end_of_run", "END_OF_RUN"), ("overflow", "OVERFLOW"), ("timeout", "TIMEOUT"),
              ("header_error", "HEADER_ERROR"), ("decoder_10b8b_error", "DECODER_10B8B_ERROR"),
              ("event_oversize_error", "EVENT_OVERSIZE_ERROR")]


def daq_errors(evt, cfg):
    """(the number of chips with a DAQ error flag, {det: [error names]}); (0, {}) for MC. (old: errors.check_errors)"""
    errors: dict = {}
    nerrors = 0
    if cfg["isMC"]:
        return nerrors, errors
    errors = {det: [] for det in cfg["detectors"]}
    staves = evt.event.st_ev_buffer
    for istv in range(staves.size()):
        staveid = staves[istv].stave_id
        chips = staves[istv].ch_ev_buffer
        for ichp in range(chips.size()):
            stvchp = (staveid, chips[ichp].chip_id)
            if stvchp not in cfg["stvchps"]:
                continue
            detector = cfg["stvchp2det"][stvchp]
            for flag, name in _DAQ_FLAGS:
                if getattr(chips[ichp], flag):
                    errors[detector].append(name)
            nerrors += (len(errors[detector]) > 0)
    return nerrors, errors


def load_noise_mask(path, cfg, log=print) -> dict:
    """{det: {global bin: [x, y]}} of the noisy pixels, from a noise scan file (h_noisescan_pix_occ_1D/2D_<det>):
    threshold = mean + nSigma * spread of the per-pixel counts without the busiest pTrim fraction. (old:
    noise.GetNoiseMask)"""
    if "nSigma" not in cfg:
        from ..errors import WTrackerError
        raise WTrackerError("the noise mask needs the [NOISE] keys (pTrim, zeroSupp, nSigma: the threshold), which the "
                            "job leaves out: set them, or RUN.skipmasking = true")
    from ..io.rootenv import import_root
    ROOT = import_root()
    log(f"Reading noise scan histos from: {path}")
    f = ROOT.TFile(str(path), "READ")
    if not f or f.IsZombie():
        raise ValueError(f"cannot open {path}")
    matrix = PixelMatrix.from_config(cfg)
    masked = {}
    for det in cfg["detectors"]:
        h1, h2 = f.Get("h_noisescan_pix_occ_1D_" + det), f.Get("h_noisescan_pix_occ_2D_" + det)
        c1 = [h1.GetBinContent(b) for b in range(h1.GetNbinsX() + 1)]
        avg, std, thr = noise_threshold(c1, cfg["pTrim"], cfg["nSigma"], cfg["zeroSupp"], log)
        thr = thr if thr > -1 else -1
        log(f'Final noise threshold for {det} is: avg={avg:.3f}+(std={std:.3f})*(nSigma={cfg["nSigma"]}) = {thr}')
        c2 = [[h2.GetBinContent(bx, by) for by in range(h2.GetNbinsY() + 1)] for bx in range(h2.GetNbinsX() + 1)]
        masked[det] = pixels_to_mask(c2, matrix, thr)
        log(f"Overall {len(masked[det])} masked pixels for threshold of {thr} in {det}")
    f.Close()
    return masked
