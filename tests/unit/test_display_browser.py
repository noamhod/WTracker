"""The page to browse the event displays (display/browser.py, the user, 25 Dec 2026): the numbers each page carries
(largest number of clusters on a layer, tracks, cross-stave tracks), the same numbers read back from the drawing of
the pages made before, the index, and the server that shows only the display folders."""
import json
import re
import threading
import urllib.error
import urllib.request
from pathlib import Path
from types import SimpleNamespace

import pytest

from wtracker.config import load
from wtracker.display import browser

REPO = Path(__file__).resolve().parents[2]
pytest.importorskip("plotly")
ELI = ("eli_cosmics_dec2025_synced_wmatmap_2200MeV", 53)


def _event(cfg, ncls):
    """clusters {det: [...]} with ncls[det] each, and three tracks: one on stave 0 only, one across both staves, one
    above the chi2/dof cut (not drawn)."""
    clusters = {det: [SimpleNamespace(xTmm=0.3 * k + i, yTmm=0.2 * i, zTmm=10. * i, n=2, nx=1, ny=2, CID=k)
                      for k in range(ncls[det])] for i, det in enumerate(cfg["detectors"])}
    stv0 = [d for d in cfg["detectors"] if cfg["det2stv"][d] == 0]
    both = [d for d in cfg["detectors"] if cfg["det2tdm"][d] == 0] + [d for d in stv0 if cfg["det2tdm"][d] > 0]

    def trk(dets, chi2):
        return SimpleNamespace(chi2ndof=chi2, params=[0., 0.01, 0., 0.02], trkcls={d: clusters[d][0] for d in dets})
    return clusters, [trk(stv0, 0.5), trk(both, 0.7), trk(stv0, 50.)]


def _cfg():
    return load(REPO / "config" / "jobs" / f"{ELI[0]}.toml", run=ELI[1])


def _draw(tmp_path, allcls=True, nclusters=None):
    from wtracker.display.event import plot_event_3d
    from wtracker.geometry import Geometry
    cfg = _cfg()
    ncls = {d: 1 + i % 3 for i, d in enumerate(cfg["detectors"])}
    clusters, tracks = _event(cfg, ncls)
    f = plot_event_3d(cfg, Geometry(cfg), ELI[1], 0, 0, 4711, str(tmp_path / "Run53_offline_4711.html"), clusters, tracks,
                      chi2threshold=1., showtrkcls=True, showallcls=allcls, showwindow=False, showpipe=False,
                      shot_type="ODD PULSEID", jsmode="directory", nclusters=nclusters)
    return cfg, ncls, Path(f)


def _expected_layers(cfg, ncls):
    lay = {}
    for d in cfg["detectors"]:
        lay[cfg["det2tdm"][d]] = lay.get(cfg["det2tdm"][d], 0) + ncls[d]
    return [lay[k] for k in sorted(lay)]


def test_a_page_carries_its_numbers_and_the_drawing_gives_the_same(tmp_path):
    cfg, ncls, page = _draw(tmp_path)
    info = browser.page_info(page)
    layers = _expected_layers(cfg, ncls)
    assert (info["run"], info["trigger"], info["tracks"], info["cross"]) == (53, 4711, 2, 1)
    assert info["clusters_per_layer"] == layers and info["max_clusters_per_layer"] == max(layers)
    assert info["complete"] and info["staves"] == 2 and info["kind"] == "analysis" and info["shot"] == "ODD PULSEID"
    # a page of before 25 Dec 2026 has no JSON block: the same numbers come out of what it draws
    old = browser._META_RE.sub("", page.read_text())
    drawn = browser._from_drawing(old)
    for k in ("run", "trigger", "tracks", "cross", "clusters_per_layer", "max_clusters_per_layer", "complete", "staves", "shot"):
        assert drawn[k] == info[k], k


def test_the_counts_are_of_the_whole_event(tmp_path):
    """The analysis passes the event's own counts (its event files may hold only the track clusters); a drawing
    without the other clusters gives only a lower limit."""
    full = {d: 40 for d in _cfg()["detectors"]}
    cfg, ncls, page = _draw(tmp_path, allcls=False, nclusters=full)
    info = browser.page_info(page)
    assert info["clusters_per_layer"] == _expected_layers(cfg, full) == [80] * 5 and info["complete"]   # 2 chips a layer
    drawn = browser._from_drawing(browser._META_RE.sub("", page.read_text()))
    assert drawn["complete"] is False and drawn["max_clusters_per_layer"] == 2      # the drawn tracks' clusters only


def test_the_other_clusters_are_dark_and_the_fewer_the_bigger(tmp_path):
    """The user, 25 Dec 2026: the few clusters on no track of a cosmics event were lost among the chips and boards
    (1.6 px light gray); hundreds (ELI beam) stay fine dots so they do not bury the chips."""
    from wtracker.display.event import plot_event_3d
    from wtracker.geometry import Geometry
    cfg = _cfg()
    styles = {}
    for per_chip in (1, 8, 30):
        clusters, tracks = _event(cfg, {d: per_chip for d in cfg["detectors"]})
        f = plot_event_3d(cfg, Geometry(cfg), ELI[1], 0, 0, 4711, str(tmp_path / f"Run53_offline_{per_chip}.html"),
                          clusters, tracks, chi2threshold=1., showtrkcls=True, showallcls=True, showwindow=False,
                          showpipe=False, jsmode="directory")
        traces, _ = browser._figure(Path(f).read_text())
        other = next(t for t in traces if t.get("name", "").startswith("other clusters"))
        n = int(re.search(r"\((\d+)\)", other["name"]).group(1))
        styles[n] = (other["marker"]["size"], other["marker"]["color"], other["marker"]["opacity"])
    (few, mid, many) = sorted(styles)
    assert few <= 20 < mid <= 100 < many
    assert styles[few] == (3.2, "#333", 0.9) and styles[mid][0] == 2.4 and styles[many][0] == 1.8
    assert all(c == "#333" for _, c, _ in styles.values())


def test_the_index_lists_the_pages_and_skips_itself(tmp_path):
    _, _, page = _draw(tmp_path)
    (tmp_path / "Run53_offline_17.html").write_text("<html>not a display</html>")
    idx = browser.write_index(tmp_path, title="J / run 53")
    assert idx == tmp_path / browser.INDEX and browser.pages(tmp_path) == sorted([page, tmp_path / "Run53_offline_17.html"])
    data = json.loads(re.search(r"const EVENTS = (\[.*?\]);\n", idx.read_text()).group(1))
    assert [e["trigger"] for e in data] == [17, 4711] and "error" in data[0] and data[1]["src"] == page.name
    assert browser.write_index(tmp_path / "nothing") is None
    assert browser.write_index(tmp_path).read_text().count("<!DOCTYPE html>") == 1     # the index is not one of its pages


def test_the_server_shows_the_list_and_only_the_display_folders(tmp_path):
    import socketserver
    from wtracker.display.serve import make_handler
    root = tmp_path / "out" / "J"
    d = root / "run_0000053" / "event_displays"
    d.mkdir(parents=True)
    _, _, page = _draw(d)
    (root / "run_0000053" / "secret_alltrks.pkl").write_bytes(b"x")
    httpd = socketserver.ThreadingTCPServer(("127.0.0.1", 0), make_handler(root, [d], "J, run 53"))
    threading.Thread(target=httpd.serve_forever, daemon=True).start()
    url = f"http://127.0.0.1:{httpd.server_address[1]}"

    def get(path):
        try:
            with urllib.request.urlopen(url + path) as r:
                return r.status, r.read().decode()
        except urllib.error.HTTPError as e:
            return e.code, ""
    try:
        status, text = get("/")
        assert status == 200 and '"src":"run_0000053/event_displays/Run53_offline_4711.html"' in text
        assert get("/run_0000053/event_displays/Run53_offline_4711.html")[0] == 200
        assert get("/run_0000053/secret_alltrks.pkl")[0] == 404 and get("/run_0000053/event_displays/")[0] == 404
        assert get("/../../" + page.name)[0] == 404
    finally:
        httpd.shutdown()
        httpd.server_close()
