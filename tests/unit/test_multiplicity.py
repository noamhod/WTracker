"""The multiplicity page of the analysis and combine PDFs (the user, 25 Dec 2026): pixels and clusters per chip, tunnels,
seeds and tracks per event, from the histograms the analysis books as in the old code."""
from pathlib import Path

import pytest

from wtracker.analysis import multiplicity as M
from wtracker.config import load

REPO = Path(__file__).resolve().parents[2]
ROOT = M.ROOT


def _h(name, nb, lo, hi, fills=()):
    h = ROOT.TH1D(name, "", nb, lo, hi)
    h.SetDirectory(0)
    for x in fills:
        h.Fill(x)
    return h


def test_the_analysis_books_every_histogram_of_the_page():
    from wtracker.analysis.booking import book_histos
    from wtracker.geometry import Geometry
    cfg = load(REPO / "config" / "jobs" / "e320_cosmics_Dec2026.toml", run=1304)
    histos = book_histos(cfg, Geometry(cfg))
    histos = histos[0] if isinstance(histos, tuple) else histos
    assert set(M.source_names()) <= set(histos)


def test_the_mean_per_chip_is_the_exact_mean_per_layer_scaled():
    h = _h("pix", 200, 0, 200, [0.4, 2.6, 2.6, 7.2])
    s = M._scaled(h, 0.5, "pix_chip")
    assert s.GetXaxis().GetXmax() == 100 and s.GetNbinsX() == 200 and s.GetEntries() == 4
    assert s.GetMean() == pytest.approx(0.5 * (0.4 + 2.6 + 2.6 + 7.2) / 4)       # the fills, not the bin centres


def test_a_pad_takes_the_narrowest_histogram_without_overflow():
    hs = {"h_nTunnels_zoom": _h("z", 40, 0, 40, [3, 50]), "h_nTunnels_mid": _h("m", 100, 0, 100, [3, 50]),
          "h_nTunnels": _h("p", 250, 0, 250, [3, 50]), "h_nTunnels_full": _h("f", 2000, 0, 20000, [3, 50])}
    assert M.pick(hs.get, M.PER_EVENT["Tunnels"], [None])[None] is hs["h_nTunnels_mid"]
    hs["h_nTunnels_mid"].Fill(500), hs["h_nTunnels"].Fill(500), hs["h_nTunnels_full"].Fill(500)
    assert M.pick(hs.get, M.PER_EVENT["Tunnels"], [None])[None] is hs["h_nTunnels_full"]


def test_the_tracks_of_combine_put_the_other_events_at_zero():
    tmpl = _h("t", 40, 0, 40, [0, 1, 1, 3])
    h = M.tracks_of_step(tmpl, 10, [1, 1, 2])          # 10 events counted by the analysis, 3 with tracks kept here
    assert [h.GetBinContent(b) for b in (1, 2, 3)] == [7, 2, 1]
    assert h.GetEntries() == 10 and h.GetMean() == pytest.approx(4 / 10) and h.GetName() == "h_mult_tracks"


def test_the_states_and_the_chips_per_layer():
    cfg = {"tandemlyrs": [0, 1, 2], "detectors": [f"ALPIDE_{i}" for i in range(6)]}       # ELI: two chips a layer
    hs = {}
    for s in M.STATES:
        hs[f"h_nPixels_{s}"] = _h(f"a{s}", 200, 0, 200)
        hs[f"h_nPixels_full_{s}"] = _h(f"b{s}", 300, 0, 3000)
        hs[f"h_nClusters_full_{s}"] = _h(f"c{s}", 1500, 0, 1500)
    for v in M.PER_EVENT.values():
        for n in v:
            hs[n] = _h(n, 40, 0, 40, [1])
    for x in (10, 30):                                  # cosmics and ELI: no EPICS, all in "odd"
        hs["h_nPixels_odd"].Fill(x), hs["h_nPixels_full_odd"].Fill(x), hs["h_nClusters_full_odd"].Fill(x / 10)
    pads = M.page_histograms(cfg, hs.get)
    assert [s for s, _ in pads["pixels"]] == ["odd"] and [s for s, _ in pads["clusters"]] == ["odd"]
    pix = pads["pixels"][0][1]
    assert pix.GetXaxis().GetXmax() == 100 and pix.GetMean() == pytest.approx(10)     # per chip = per layer x 3/6
    assert {k: [s for s, _ in v] for k, v in pads.items() if k not in ("pixels", "clusters")} == \
        {"tunnels": [None], "seeds": [None], "tracks": [None]}
    assert set(h.GetName() for v in pads.values() for _, h in v) <= set(M.STEP_NAMES)
    assert M.notes(cfg, ["x"])[0] == "6 chips in 3 layers (per chip = per layer x 3/6)"


def test_the_page_is_drawn(tmp_path):
    cfg = load(REPO / "config" / "jobs" / "e320_cosmics_Dec2026.toml", run=1304)
    pads = {"pixels": [("odd", _h("h_mult_pixels_odd", 200, 0, 200, [2, 3, 3]))],
            "clusters": [("odd", _h("h_mult_clusters_odd", 1500, 0, 1500, [1, 1, 1]))],
            "tunnels": [(None, _h("h_mult_tunnels", 40, 0, 40, [0, 1]))],
            "seeds": [(None, _h("h_mult_seeds", 40, 0, 40))],             # no entries: the pad says so
            "tracks": [(None, _h("h_mult_tracks", 40, 0, 40, [1]))]}
    M.draw_page(str(tmp_path / "m.pdf"), cfg, pads, "test", M.notes(cfg, ["x"]), M.beam_states(cfg))
    assert (tmp_path / "m.pdf").stat().st_size > 0
    assert pads["tunnels"][0][1].GetMean() == pytest.approx(0.5)      # the histograms keep no axis range
    assert not M.beam_states(cfg)
