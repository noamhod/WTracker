# WTracker - written by Noam Tal Hod (noam.hod@weizmann.ac.il)
"""The multiplicity page of the analysis and the combine PDFs (the user, 25 Dec 2026): per event, the pixels and the
clusters per chip (their mean over the chips), the tunnels, the seeds and the tracks.

The histograms are those the analysis books and fills as in the old code (they were in <run>_allplots.root, on no
page). Its event loop stops at the first test an event fails, so each counts other events:
    pixels, clusters   the events with a pixel on every layer (the reconstruction keeps the counts only for those);
                       the pixels without the masked (noisy) ones, the clusters made from all of them (the
                       reconstruction clusters all the pixels)
    tunnels, seeds     the good triggers without DAQ errors with unmasked pixels and clusters on every layer
    tracks             of those, the events with at least one seed and one reconstructed track. The analysis counts
                       the tracks after its acceptance, tunnel and shared-cluster selection, before CUTS.cut_bdt; the
                       combine step counts the tracks its own cuts keep (tracks_of_step).
The analysis fills the pixels and the clusters as the mean over the tandem layers; the page scales the axis by
layers/chips (1 for E320, 1/2 for ELI with two chips in a layer) to give the mean over the chips. They are split by the
EPICS beam state (even/odd pulse id, shuttered), which only E320 beam data have: cosmics and ELI all fall in "odd", and
the page names the states only for E320 beam.

The page draws copies: the analysis histograms keep their ranges and styles (they are compared with the old code's)."""
from __future__ import annotations

from array import array

from ..io.rootenv import import_root

ROOT = import_root()

STATES = ("even", "odd", "shuttered")
STATE_LABEL = {"even": "even pulse id", "odd": "odd pulse id", "shuttered": "shuttered"}
STATE_COLOR = {"even": ROOT.kBlue + 1, "odd": ROOT.kRed + 1, "shuttered": ROOT.kGray + 2}
# the analysis histograms behind each pad, the narrowest range first (a pad takes the first without overflow)
PIXELS = ("h_nPixels_{s}", "h_nPixels_full_{s}")
CLUSTERS = ("h_nClusters_full_{s}",)
PER_EVENT = {what: tuple(f"h_n{what}{v}" for v in ("_zoom", "_mid", "", "_full"))
             for what in ("Tunnels", "Seeds", "Tracks")}
# the histograms of the page as written by the combine step (all the names it can write)
STEP_NAMES = tuple(f"h_mult_{w}_{s}" for w in ("pixels", "clusters") for s in STATES) + \
             ("h_mult_tunnels", "h_mult_seeds", "h_mult_tracks")


def source_names():
    """Every analysis histogram the page reads (the combine step sums them over the runs)."""
    out = [p.format(s=s) for s in STATES for p in PIXELS + CLUSTERS]
    for names in PER_EVENT.values():
        out += list(names)
    return out


def _copy(h, name):
    c = h.Clone(name)
    c.SetDirectory(0)
    c.GetXaxis().SetRange(0, 0)   # no range: the statistics are those of the fills
    return c


def _overflows(h):
    return h.GetBinContent(h.GetNbinsX() + 1) > 0


def pick(get, patterns, states):
    """The narrowest variant whose histograms of the given states have no overflow (else the widest)."""
    for p in patterns:
        hs = {s: get(p.format(s=s)) for s in states}
        if all(h is not None for h in hs.values()) and not any(_overflows(h) for h in hs.values()):
            return hs
    return {s: get(patterns[-1].format(s=s)) for s in states}


def _scaled(h, factor, name):
    """h with its x axis multiplied by factor (the per-layer mean -> the per-chip mean)."""
    ax = h.GetXaxis()
    edges = array("d", [ax.GetBinLowEdge(b) * factor for b in range(1, h.GetNbinsX() + 2)])
    out = ROOT.TH1D(name, "", h.GetNbinsX(), edges)
    out.SetDirectory(0)
    for b in range(h.GetNbinsX() + 2):
        out.SetBinContent(b, h.GetBinContent(b))
        out.SetBinError(b, h.GetBinError(b))
    stats = array("d", [0.] * 4)   # the exact sums of the fills (not the bin centres), with x scaled
    h.GetStats(stats)
    stats[2] *= factor
    stats[3] *= factor * factor
    out.PutStats(stats)
    out.SetEntries(h.GetEntries())
    return out


def per_chip_factor(cfg):
    return len(cfg["tandemlyrs"]) / len(cfg["detectors"])


def states_with_entries(get):
    return [s for s in STATES if (get(f"h_nPixels_full_{s}") is not None and get(f"h_nPixels_full_{s}").GetEntries() > 0)
            or (get(f"h_nClusters_full_{s}") is not None and get(f"h_nClusters_full_{s}").GetEntries() > 0)]


def page_histograms(cfg, get):
    """{pad: [(state or None, histogram copy)]} from get(name) -> the analysis histogram (or None)."""
    states = states_with_entries(get) or ["odd"]
    factor = per_chip_factor(cfg)
    out = {}
    for what, patterns in (("pixels", PIXELS), ("clusters", CLUSTERS)):
        hs = pick(get, patterns, states)
        out[what] = [(s, _scaled(hs[s], factor, f"h_mult_{what}_{s}")) for s in states if hs[s] is not None]
    for what, patterns in PER_EVENT.items():
        h = pick(get, patterns, [None])[None]
        out[what.lower()] = [(None, _copy(h, f"h_mult_{what.lower()}"))] if h is not None else []
    return out


def tracks_of_step(template, n_events, per_event_counts):
    """The track multiplicity of the combine step: per_event_counts holds the number of tracks it kept in each event
    with at least one; the other n_events - len(per_event_counts) events (those the analysis counted) go to 0.
    The binning is that of template (the analysis histogram of the same events: it has no fewer tracks)."""
    h = _copy(template, "h_mult_tracks")
    h.Reset()
    for n in per_event_counts:
        h.Fill(n)
    h.Fill(0, max(0, n_events - len(per_event_counts)))
    h.SetEntries(n_events)
    return h


def _xmax(hs):
    last = 0.
    for h in hs:
        for b in range(h.GetNbinsX(), 0, -1):
            if h.GetBinContent(b) > 0:
                last = max(last, h.GetXaxis().GetBinUpEdge(b))
                break
    ax = hs[0].GetXaxis()
    width = ax.GetBinWidth(1)
    return min(ax.GetXmax(), max(last + 2 * width, 1.1 * last, ax.GetXmin() + 10 * width))


def _rebin(h, xmax, nmax=80):
    """Merge bins of h (in place) until at most nmax lie below xmax, by a divisor of the number of bins (so no
    bin moves into the overflow); the statistics are kept."""
    n, ax = h.GetNbinsX(), h.GetXaxis()
    inrange = max(1, ax.FindBin(xmax - 1e-9 * ax.GetBinWidth(1)) - 0)
    for k in range(1, n + 1):
        if n % k == 0 and inrange / k <= nmax:
            if k > 1:
                h.Rebin(k)
            return


# the x titles end in "per trigger" (the user, 25 Dec 2026)
PADS = (("pixels", "pixels per chip (mean over the chips)", "N_{pixels} / chip per trigger"),
        ("clusters", "clusters per chip (mean over the chips)", "N_{clusters} / chip per trigger"),
        ("tunnels", "tunnels per event", "N_{tunnels} per trigger"),
        ("seeds", "seeds per event", "N_{seeds} per trigger"),
        ("tracks", "tracks per event", "N_{tracks} per trigger"))


def notes(cfg, tracks_note):
    nl, nd = len(cfg["tandemlyrs"]), len(cfg["detectors"])
    lines = [f"{nd} chips in {nl} layers" + ("" if nl == nd else f" (per chip = per layer x {nl}/{nd})"),
             "pixels, clusters: events with a pixel on every",
             "   layer; pixels without the masked (noisy) ones",
             "tunnels, seeds: good triggers, no DAQ error, with",
             "   unmasked pixels and clusters on every layer",
             "tracks: of those, the events with a seed and a",
             "   reconstructed track; counted:"]
    lines += ["   " + t for t in tracks_note]
    return lines


def draw_page(pdfname, cfg, pads, header, lines, beam_states):
    """One 3x2 canvas: the five pads and a pad of text (header, lines). beam_states: name the EPICS states."""
    cnv = ROOT.TCanvas("cnv_multiplicities", "", 1500, 900)
    cnv.Divide(3, 2)
    keep = []
    for ipad, (what, title, xtitle) in enumerate(PADS):
        cnv.cd(ipad + 1)
        ROOT.gPad.SetTicks(1, 1)
        ROOT.gPad.SetLogy()
        ROOT.gPad.SetRightMargin(0.05)
        entries = pads.get(what, [])
        if not entries or all(h.GetEntries() == 0 for _, h in entries):
            t = ROOT.TLatex(0.5, 0.5, f"{title}: no entries")
            t.SetNDC(); t.SetTextAlign(22); t.SetTextSize(0.045); t.Draw()
            keep.append(t)
            continue
        hs = [h for _, h in entries]
        xmax = _xmax(hs)
        for h in hs:
            _rebin(h, xmax)
        ymax = max(h.GetMaximum() for h in hs)
        # the range goes on a frame, not on the histograms: with a range set ROOT takes the mean from the bin
        # centres inside it (also for whoever reads the h_mult_* written by the combine step)
        frame = ROOT.gPad.DrawFrame(hs[0].GetXaxis().GetXmin(), 0.5, xmax, 5 * ymax, f"{title};{xtitle};Events")
        frame.GetXaxis().SetTitleOffset(1.1)
        wide = len(entries) > 1 and beam_states
        leg = ROOT.TLegend(0.30 if wide else 0.40, 0.89 - 0.06 * len(entries), 0.94, 0.89)
        leg.SetFillStyle(0); leg.SetBorderSize(0); leg.SetTextFont(42); leg.SetTextSize(0.035 if wide else 0.04)
        for state, h in entries:
            h.SetTitle(f"{title};{xtitle};Events")
            h.SetLineColor(STATE_COLOR[state] if (state and beam_states) else ROOT.kBlack)
            h.SetLineWidth(2)
            h.SetStats(0)
            h.Draw("hist same")
            leg.AddEntry(h, (f"{STATE_LABEL[state]}: " if (state and beam_states) else "") +
                         f"{h.GetEntries():.0f} events, mean {h.GetMean():.3g}", "l")
        leg.Draw()
        keep += hs + [leg, frame]
        ROOT.gPad.RedrawAxis()
    cnv.cd(6)
    txt = ROOT.TPaveText(0.02, 0.05, 0.98, 0.95, "NDC")
    txt.SetFillStyle(0); txt.SetBorderSize(0); txt.SetTextFont(42); txt.SetTextAlign(12); txt.SetTextSize(0.043)
    txt.AddText(header)
    for line in lines:
        txt.AddText(line)
    txt.Draw()
    keep.append(txt)
    cnv.Update()
    cnv.SaveAs(pdfname)
    del cnv


def beam_states(cfg):
    return bool(cfg["beam_line"] and cfg["runtype"] == "beam")


def draw_analysis_page(pdfname, cfg, histos, runnum, bdt=False):
    pads = page_histograms(cfg, histos.get)
    tracks = ["the tracks after the acceptance, tunnel and", "shared-cluster selection of the analysis"]
    if bdt:
        tracks[-1] += ","
        tracks.append("before its BDT cut")
    draw_page(pdfname, cfg, pads, f"Run {runnum}: multiplicities per event", notes(cfg, tracks), beam_states(cfg))


def summed_histograms(files, log=print):
    """{name: the sum over the files} of source_names() (the runs' <stem>_allplots.root); None if a file is missing."""
    out = {}
    for path in files:
        if not path.exists():
            log(f"WARNING: no {path.name}: the combine PDF has no multiplicity page")
            return None
        f = ROOT.TFile(str(path), "READ")
        for name in source_names():
            h = f.Get(name)
            if not h:
                continue
            if name in out:
                out[name].Add(h)
            else:
                out[name] = _copy(h, name)
        f.Close()
    return out
