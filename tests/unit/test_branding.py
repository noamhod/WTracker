"""The WTracker logo (the user, 25 Dec 2026: the Weizmann tree as a detector - layers, curved tracks from the bottom of
the trunk, the hit leaves green): the shipped drawings are those tools/make_logo.py makes, every track lands on a leaf
on every layer, and every page gets its tab icon and logo - the configuration editor, the event-display list and each
event display."""
import base64
import importlib.util
import xml.etree.ElementTree as ET
from pathlib import Path

from wtracker import branding

REPO = Path(__file__).resolve().parents[2]


def _maker():
    spec = importlib.util.spec_from_file_location("make_logo", REPO / "tools" / "make_logo.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def test_the_shipped_drawings_are_those_of_the_generator():
    mod = _maker()
    for rel, make in mod.FILES.items():
        data = make()
        if isinstance(data, bytes):
            assert (REPO / rel).read_bytes() == data, f"{rel} is not what tools/make_logo.py makes: run it again"
            continue
        text = (REPO / rel).read_text()
        assert text == data, f"{rel} is not what tools/make_logo.py makes: run it again"
        root = ET.fromstring(text)
        W, H, ox, oy = mod.box()
        assert root.get("viewBox") == f"0 0 {W} {H}" and root.find("{http://www.w3.org/2000/svg}title").text == "WTracker"
        assert ox == oy == mod.MARGIN - 6                                       # the frame is MARGIN from the tree
    assert "currentColor" in (REPO / "src/wtracker/web/logo.svg").read_text()       # follows a dark theme
    from PIL import Image
    icon = Image.open(REPO / "src/wtracker/web/favicon.png")
    assert icon.size == (64, 64) and icon.mode == "RGBA"
    assert icon.getpixel((32, 3)) == (255, 255, 255, 255) and icon.getpixel((0, 0))[3] == 0   # a white rounded tile


def test_every_track_lands_on_a_leaf_on_every_layer():
    """Each track crosses each layer inside a leaf (the hit, drawn green), a different leaf on each layer."""
    mod = _maker()
    h = mod.check_hits()
    assert len(h) == len(mod.TRACKS) * len(mod.LAYERS) and 4 <= len(mod.LAYERS) <= 5 and all(h.values())
    gray, lab, trunk = mod._source()
    assert trunk not in h.values()                                              # leaves, not the trunk
    assert lab[int(mod.VERTEX[1]) + 5, int(mod.VERTEX[0])] == trunk             # the vertex sits inside the trunk


def test_the_middle_track_bends_the_other_way():
    """The user's choice: three tracks bend one way, the one that ends in the middle the other way."""
    mod = _maker()
    signs = [r > 0 for _, r in mod.TRACKS]
    odd = [i for i, s in enumerate(signs) if signs.count(s) == 1]
    assert len(mod.TRACKS) == 4 and len(odd) == 1
    order = sorted(range(4), key=lambda i: mod.crossing(mod.TRACKS[i], mod.LAYERS[0]))     # on the top layer
    assert order.index(odd[0]) in (1, 2)


def test_brand_fills_the_marks_and_the_icon_is_the_favicon():
    page = f"<html><head>{branding.FAVICON}</head><body>{branding.LOGO}</body></html>"
    out = branding.brand(page)
    assert branding.FAVICON not in out and branding.LOGO not in out and "<svg" in out
    href = out.split('href="', 1)[1].split('"', 1)[0]
    assert href.startswith("data:image/png;base64,")
    assert base64.b64decode(href.split(",", 1)[1]) == (REPO / "src/wtracker/web/favicon.png").read_bytes()


def test_every_page_carries_them(tmp_path):
    from wtracker.display.browser import index_html
    from wtracker.web.server import Editor
    ed = Editor(REPO / "config", tmp_path / "out")
    for html in (ed.page().decode(), index_html([], "J / run 1")):
        assert 'rel="icon"' in html and 'aria-label="WTracker"' in html
        assert branding.FAVICON not in html and branding.LOGO not in html
