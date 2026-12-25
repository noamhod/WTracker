# WTracker - written by Noam Tal Hod (noam.hod@weizmann.ac.il)
"""Small functions of the analysis step (from scripts/pickle_analyzer.py and tracker_lib/utils.py)."""
import array
import math

import numpy as np

from ..io.rootenv import import_root

ROOT = import_root()

zELIwall = -1000  # mm: the concrete wall upstream of the ELI setup, where the tracks are extrapolated back to
mm2m = 1e-3
TRKTYPES = ["all tracks", "stave 0 tracks", "stave 1 tracks", "cross-stave tracks"]


def get_error_graph(cfg, name, h0, hh, hl):
    """The band between the bin-by-bin minimum hl and maximum hh around h0, as a graph."""
    gx, gy, exl, exh, eyl, eyh = [], [], [], [], [], []
    for b in range(1, h0.GetNbinsX() + 1):
        x0 = h0.GetXaxis().GetBinCenter(b)
        xd = x0 - h0.GetXaxis().GetBinLowEdge(b)
        xu = h0.GetXaxis().GetBinUpEdge(b) - x0
        gx.append(x0)
        exl.append(xd)
        exh.append(xu)
        y0 = h0.GetBinContent(b)
        yh = hh.GetBinContent(b)
        yl = hl.GetBinContent(b)
        if cfg["dbg"]:
            print(f"{name} - b={b}:  yl={yl} <<< y0={y0} <<< yh={yh}")
        gy.append(y0)
        eyl.append(y0 - yl)
        eyh.append(yh - y0)
    gr = ROOT.TGraphAsymmErrors(len(gx), np.array(gx), np.array(gy), np.array(exl), np.array(exh), np.array(eyl), np.array(eyh))
    gr.SetFillColorAlpha(ROOT.kGray + 2, 0.3)
    gr.SetLineColor(ROOT.kGray + 2)
    gr.SetMarkerStyle(0)
    gr.SetName(name)
    return gr


_truth_keep = []


def draw_truth_overlay(cfg, histos, recname, truname):
    """Overlay the MC truth on a reconstructed distribution, with a legend; nothing for data."""
    if not (cfg["isMC"] and cfg["isFakeMC"]):
        return
    if recname not in histos or truname not in histos:
        return
    hr = histos[recname]
    ht = histos[truname]
    hr.SetLineColor(ROOT.kBlue)
    ht.SetLineColor(ROOT.kRed)
    ht.Draw("hist same")
    lg = ROOT.TLegend(0.62, 0.75, 0.88, 0.88)
    lg.SetBorderSize(0)
    lg.SetFillStyle(0)
    lg.AddEntry(hr, "Reco", "l")
    lg.AddEntry(ht, "Truth", "l")
    lg.Draw()
    _truth_keep.append(lg)


def get_pz_from_fit(theta_yz, B, LB, err_thet_yz=0, rnd=None):
    """The momentum [GeV] from the bending angle in the dipole: p = 0.3 B L / sin(theta). With err_thet_yz > 0 the
    angle is smeared by a truncated Gaussian (rnd: a TRandom)."""
    phi = theta_yz
    if err_thet_yz > 0:
        e = rnd.Gaus(0, err_thet_yz)
        while e < -err_thet_yz or e > err_thet_yz:
            e = rnd.Gaus(0, err_thet_yz)
        phi = theta_yz + e
    return (0.3 * B * LB) / math.sin(phi)


def get_toy(toy, T, htH, htL, err, rnd, B, LB, hpzH=None, hpzL=None, err_thet_yz=0, fOut=None):
    """One toy of the misalignment envelope: all angles T shifted by one truncated-Gaussian draw of width err; the
    bin-by-bin maxima/minima so far are kept in htH/htL (and hpzH/hpzL for the momentum)."""
    e = rnd.Gaus(0, err)
    while e < -err or e > err:
        e = rnd.Gaus(0, err)
    ht1 = htH.Clone(f"ht1_{toy}")
    ht1.Reset()
    hp1 = None
    if hpzH is not None:
        hp1 = hpzH.Clone(f"hp1_{toy}")
        hp1.Reset()
    for t in T:
        t1 = t + e
        ht1.Fill(t1)
        if hp1 is not None:
            hp1.Fill(get_pz_from_fit(t1, B, LB, err_thet_yz, rnd))
    for b in range(1, ht1.GetNbinsX() + 1):
        yH0, yL0, y1 = htH.GetBinContent(b), htL.GetBinContent(b), ht1.GetBinContent(b)
        if y1 > yH0:
            htH.SetBinContent(b, y1)
        if y1 < yL0:
            htL.SetBinContent(b, y1)
    if hp1 is not None:
        for b in range(1, hp1.GetNbinsX() + 1):
            yH0, yL0, y1 = hpzH.GetBinContent(b), hpzL.GetBinContent(b), hp1.GetBinContent(b)
            if y1 > yH0:
                hpzH.SetBinContent(b, y1)
            if y1 < yL0:
                hpzL.SetBinContent(b, y1)
    if fOut is not None:  # for diagnostics
        fOut.cd()
        ht1.Write()
        hp1.Write()


def h1h2max(h1, h2):
    y1, y2 = h1.GetMaximum(), h2.GetMaximum()
    return y1 if y1 > y2 else y2


def fit1(h, col, xmin, xmax):
    g1 = ROOT.TF1("g1", "gaus", xmin, xmax)
    g1.SetLineColor(col)
    h.Fit(g1, "EMRS")
    chi2dof = g1.GetChisquare() / g1.GetNDF() if g1.GetNDF() > 0 else -1
    print("g1 chi2/Ndof=", chi2dof)
    return g1


# The wave of one cluster is rho = k*sin(theta) + z*cos(theta), filled with plain arithmetic (one named TF1 per
# cluster kept ~1 MB per event alive in gROOT).
_wave_theta = {}


def wave_thetas(h):
    """The theta bin centres of a waves histogram (computed once per binning)."""
    key = (h.GetNbinsX(), h.GetXaxis().GetXmin(), h.GetXaxis().GetXmax())
    if key not in _wave_theta:
        _wave_theta[key] = np.array([h.GetXaxis().GetBinCenter(b) for b in range(1, h.GetNbinsX() + 1)])
    return _wave_theta[key]


def get_par_lin(theta_k, rho_k):
    """The line k = A z + B of a Hough point (theta, rho)."""
    if math.sin(theta_k) == 0 or math.tan(theta_k) == 0:
        raise ValueError(f"get_par_lin: degenerate Hough point theta={theta_k}")
    return -1. / math.tan(theta_k), rho_k / math.sin(theta_k)


def find_waves_intersect(k1, z1, k2, z2):
    dk = (k1 - k2) if abs(k1 - k2) > 1e-15 else 1e15 * np.sign(k1 - k2)
    theta = math.atan2((z2 - z1), dk)
    rho = k1 * math.sin(theta) + z1 * math.cos(theta)
    return theta, rho


def fill_pair(detA, detB, track, hx, hy):
    """The Hough point of the line through the clusters of two chips of a track (detA, detB: chip names)."""
    rA = [track.trkcls[detA].xTnoGmm, track.trkcls[detA].yTnoGmm, track.trkcls[detA].zTnoGmm]
    rB = [track.trkcls[detB].xTnoGmm, track.trkcls[detB].yTnoGmm, track.trkcls[detB].zTnoGmm]
    thetax, rhox = find_waves_intersect(rA[0], rA[2], rB[0], rB[2])
    thetay, rhoy = find_waves_intersect(rA[1], rA[2], rB[1], rB[2])
    hx.Fill(thetax, rhox)
    hy.Fill(thetay, rhoy)


def k_of_z(z, AK, BK):
    return AK * z + BK


def get_edges_from_theta_rho_corners(cfg, det, theta_x, rho_x, theta_y, rho_y):
    """The x and y extent at chip det of the lines through two corners of a Hough cell."""
    xmin, xmax, ymin, ymax = +1e20, -1e20, +1e20, -1e20
    for i in range(2):
        AX, BX = get_par_lin(theta_x[i], rho_x[i])
        AY, BY = get_par_lin(theta_y[i], rho_y[i])
        zdet = cfg["rdetectors"][det][2]
        XX = k_of_z(zdet, AX, BX)
        YY = k_of_z(zdet, AY, BY)
        xmin = XX if XX < xmin else xmin
        xmax = XX if XX > xmax else xmax
        ymin = YY if YY < ymin else ymin
        ymax = YY if YY > ymax else ymax
    return xmin, xmax, ymin, ymax


def fill_track_type(cfg, h, track):
    """The track type by the staves its clusters sit on: all, stave 0, stave 1, cross-stave."""
    staves = {cfg["det2stvchp"][det][0] for det in track.detectors}
    h.Fill(0)
    if len(staves) > 1:
        h.Fill(3)
    elif 0 in staves:
        h.Fill(1)
    elif 1 in staves:
        h.Fill(2)


def axis_findbin(v, nbins, vmin, vmax):
    """The bin of v on a uniform axis, ROOT convention (1..nbins, 0 underflow, nbins+1 overflow)."""
    if v < vmin:
        return 0
    if v >= vmax:
        return nbins + 1
    return int((v - vmin) / (vmax - vmin) * nbins) + 1


def axis_edges(b, nbins, vmin, vmax):
    w = (vmax - vmin) / nbins
    return (vmin + (b - 1) * w, vmin + b * w)


def th2_lsq_slope(h, nmin=20):
    """The least-squares line y = ym + b (x - xm) through the entries of a TH2, from its stored moments (unbinned,
    in-range entries): (b, its error, xm, ym), or Nones with fewer than nmin entries."""
    st = array.array('d', [0.] * 7)
    h.GetStats(st)  # sumw, sumw2, sumwx, sumwx2, sumwy, sumwy2, sumwxy
    n = st[0]
    if n < nmin:
        return None, None, None, None
    xm, ym = st[2] / n, st[4] / n
    vx = st[3] / n - xm * xm
    vy = st[5] / n - ym * ym
    cxy = st[6] / n - xm * ym
    if vx <= 0:
        return None, None, None, None
    b = cxy / vx
    e = math.sqrt(max(vy - b * cxy, 0.) / (n - 2) / vx)
    return b, e, xm, ym
