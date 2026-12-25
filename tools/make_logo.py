#!/usr/bin/env python
# WTracker - written by Noam Tal Hod (noam.hod@weizmann.ac.il)
"""The WTracker logo (the user, 25 Dec 2026): the tree of the Weizmann Institute logo as a tracking detector.

The tree is traced from tools/logo/weizmann_tree.png (cut out of the institute's logo) into vector shapes, unchanged.
On it:
  - horizontal gold lines across the top of the tree are the detector layers (LAYERS);
  - four red curved tracks start from one vertex inside the trunk, a little above its bottom (VERTEX), and go up:
    three bend one way and the middle one the other way, like particles of both charges in a dipole field;
  - where a track crosses a layer it lands on a leaf: that leaf is the hit, drawn green.
The layers and tracks were chosen by a search (layers near-evenly spaced, tracks circles from the vertex) for tracks
whose crossing of every layer falls inside a leaf, a different leaf each time; check_hits() asserts it. The frame
sits MARGIN from the tree on all four sides; the layers and the tracks stop GAP short of it. Writes:

    src/wtracker/web/logo.svg      next to the page titles (~40 px high): ink = currentColor (it follows the page's
                                   text colour, also in a dark theme), no background, thicker lines
    src/wtracker/web/favicon.png   the tab icon, 64 x 64, no frame, on a white tile (a PNG: the traced SVG would add ~20 kB to
                                   every event-display page)
    docs/logo.svg                  for the README: black ink on white

Needs numpy, scipy, matplotlib and pillow (all WTracker dependencies). Run from the repository:
python tools/make_logo.py
"""
import io
from functools import lru_cache
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
SOURCE = REPO / "tools" / "logo" / "weizmann_tree.png"
TRACK = "#d62828"                           # the tracks
HIT = "#22a04b"                             # the hits (leaves)
LAYER = "#d4a62a"                           # the layers (gold; reads on a light and a dark page)
MARGIN = 26.0                               # from the outer edge of the frame to the tree, on every side [px]
FRAME_W = 4.6                               # the frame line
GAP = 8.0                                   # the layers and the tracks end this far inside the frame line
# all in SOURCE pixels, x right, y down
VERTEX = (150.0, 243.0)                     # inside the trunk, 12 px above its bottom
LAYERS = (14, 36, 58, 78)                   # the heights of the layers
TRACKS = ((-35.0, 725.8), (57.2, -163.5),   # (angle from the vertical at the vertex [deg], > 0 to the right;
          (-3.9, 232.7), (18.3, 402.1))     #  radius of curvature [px], > 0 bends to the right); the second bends
                                            #  left and ends in the middle, the other three bend right
UP = 4                                      # the tracing is done on the source upsampled this many times


@lru_cache(maxsize=None)
def _source():
    """The source gray image, its labelled ink (the leaves and the trunk) and the label of the trunk."""
    from PIL import Image
    from scipy import ndimage
    gray = np.asarray(Image.open(SOURCE).convert("L")).astype(float)
    ink = gray < 128
    lab, n = ndimage.label(ink)
    trunk = int(np.argmax(ndimage.sum(ink, lab, range(1, n + 1)))) + 1     # the trunk with its branches: the big one
    return gray, lab, trunk


@lru_cache(maxsize=None)
def box():
    """(width, height, x offset, y offset): the frame's box and where SOURCE sits in it, MARGIN from the tree."""
    gray, lab, trunk = _source()
    ys, xs = np.nonzero(lab > 0)
    return (round(xs.max() - xs.min() + 1 + 2 * MARGIN), round(ys.max() - ys.min() + 1 + 2 * MARGIN),
            MARGIN - xs.min(), MARGIN - ys.min())


def crossing(track, y):
    """Where a track crosses the height y (x in SOURCE pixels)."""
    phi, radius = np.radians(track[0]), track[1]
    s = np.sin(phi) + (VERTEX[1] - y) / radius
    return VERTEX[0] + radius * (np.cos(phi) - np.cos(np.arcsin(s)))


def hits():
    """{(track index, layer index): label of the leaf that track lands on at that layer} (1 px inside the leaf)."""
    from scipy import ndimage
    gray, lab, trunk = _source()
    inner = np.where(ndimage.binary_erosion(lab > 0, iterations=1) & (lab != trunk), lab, 0)
    return {(t, k): int(inner[y, int(round(crossing(tr, y)))]) for t, tr in enumerate(TRACKS)
            for k, y in enumerate(LAYERS)}


def check_hits():
    h = hits()
    assert all(h.values()), f"a track misses the leaves on a layer: {h}"
    for t in range(len(TRACKS)):
        assert len({h[t, k] for k in range(len(LAYERS))}) == len(LAYERS), f"track {t} hits one leaf twice"
    return h


def hit_mask():
    """The pixels of the hit leaves (dilated a little, to take their anti-aliased edges)."""
    from scipy import ndimage
    gray, lab, trunk = _source()
    return ndimage.binary_dilation(np.isin(lab, list(set(check_hits().values()))), iterations=2)


def _rdp(pts, tol):
    """Ramer-Douglas-Peucker: the polygon with the points that matter for its shape at this tolerance."""
    if len(pts) < 3:
        return pts
    a, b = pts[0], pts[-1]
    ab = b - a
    n = np.hypot(*ab)
    v = pts - a
    d = (np.abs(ab[0] * v[:, 1] - ab[1] * v[:, 0]) / n) if n > 0 else np.hypot(v[:, 0], v[:, 1])
    i = int(np.argmax(d))
    if d[i] <= tol:
        return np.array([a, b])
    return np.vstack([_rdp(pts[:i + 1], tol)[:-1], _rdp(pts[i:], tol)])


def trace(gray, offset) -> str:
    """The SVG path data of the dark parts of a grayscale image, moved by offset (to box coordinates)."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from PIL import Image
    h, w = gray.shape
    big = np.asarray(Image.fromarray(gray.astype(np.uint8)).resize((w * UP, h * UP), Image.BICUBIC)).astype(float)
    fig = plt.figure()
    cs = plt.contourf(big, levels=[-1, 128])
    plt.close(fig)
    out = []
    for path in cs.get_paths():
        for ring in path.to_polygons(closed_only=True):
            ring = (ring + 0.5) / UP - 0.5 + np.array(offset)        # upsampled pixels -> box coordinates
            ring = _rdp(np.vstack([ring, ring[:1]]), 0.3)[:-1]
            if len(ring) >= 3:
                out.append("M" + " ".join(f"{x:.1f} {y:.1f}" for x, y in ring) + "Z")
    return "".join(out)


def _box(x, y):
    W, H, ox, oy = box()
    return x + ox, y + oy


def arc(track, step=0.5):
    """The points of a track (SOURCE pixels) from the vertex until it leaves the area GAP inside the frame (at the
    top, or at a side if it bends out first)."""
    W, H, ox, oy = box()
    inset = FRAME_W + GAP
    phi, radius = np.radians(track[0]), track[1]
    pts = []
    for t in np.arange(0, 2000, step):
        th = phi + t / radius
        x = VERTEX[0] + radius * (np.cos(phi) - np.cos(th))
        y = VERTEX[1] - radius * (np.sin(th) - np.sin(phi))
        pts.append((x, y))
        if not (inset - ox <= x <= W - inset - ox and y >= inset - oy):
            break
    return pts


def svg(ink="currentColor", tile=None, track_w=4.0, layer_w=3.5, vertex_r=5.0) -> str:
    gray, lab, trunk = _source()
    hm = hit_mask()
    tree = trace(np.where(hm, 255., gray), _box(0, 0))         # the tree without the hits
    green = trace(np.where(hm, gray, 255.), _box(0, 0))        # the hits
    W, H, ox, oy = box()
    m, inset = FRAME_W / 2, FRAME_W + GAP
    o = [f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" role="img" aria-label="WTracker">',
         "<title>WTracker</title>"]
    if tile:
        o.append(f'<rect width="{W}" height="{H}" fill="{tile}"/>')
    for y in LAYERS:
        yb = _box(0, y)[1]
        o.append(f'<line x1="{inset}" y1="{yb}" x2="{W - inset}" y2="{yb}" stroke="{LAYER}" stroke-width="{layer_w}"/>')
    o.append(f'<rect x="{m}" y="{m}" width="{W - FRAME_W}" height="{H - FRAME_W}" fill="none" stroke="{ink}" '
             f'stroke-width="{FRAME_W}"/>')
    o.append(f'<path d="{tree}" fill="{ink}" fill-rule="evenodd"/>')
    o.append(f'<path d="{green}" fill="{HIT}" fill-rule="evenodd"/>')
    vx, vy = _box(*VERTEX)
    o.append(f'<clipPath id="wtracker-logo-in"><rect x="{inset}" y="{inset}" width="{W - 2 * inset}" '
             f'height="{H - 2 * inset}"/></clipPath>')       # a track that bends out ends GAP inside the frame
    o.append('<g clip-path="url(#wtracker-logo-in)">')
    for tr in TRACKS:
        ex, ey = _box(*arc(tr)[-1])
        sweep = 1 if tr[1] > 0 else 0              # bending right while going up = clockwise on the page
        o.append(f'<path d="M{vx:.1f} {vy:.1f}A{abs(tr[1]):.1f} {abs(tr[1]):.1f} 0 0 {sweep} {ex:.1f} {ey:.1f}" '
                 f'fill="none" stroke="{TRACK}" stroke-width="{track_w}" stroke-linecap="round"/>')
    o.append("</g>")
    o.append(f'<circle cx="{vx:.1f}" cy="{vy:.1f}" r="{vertex_r}" fill="{TRACK}"/>')
    o.append("</svg>")
    return "\n".join(o) + "\n"


def favicon_png(size=64, scale=8) -> bytes:
    """The tab icon: the drawing without its frame, on a white rounded tile, lines thick enough for 16-32 px."""
    from PIL import Image, ImageDraw
    gray, lab, trunk = _source()
    hm = hit_mask()
    h, w = gray.shape
    n = size * scale
    k = 0.96 * n / w                               # the tree fills the width
    x0, y0 = (n - w * k) / 2, (n - h * k) / 2

    def px(x, y):
        return x0 + x * k, y0 + y * k
    im = Image.new("RGB", (n, n), "white")
    dr = ImageDraw.Draw(im)
    tile = Image.new("L", (n, n), 0)
    ImageDraw.Draw(tile).rounded_rectangle([0, 0, n - 1, n - 1], radius=round(0.14 * n), fill=255)
    for y in LAYERS:
        dr.line([(0.03 * n, px(0, y)[1]), (0.97 * n, px(0, y)[1])], fill=LAYER, width=round(0.03 * n))
    g = Image.fromarray(gray.astype(np.uint8)).resize((round(w * k), round(h * k)), Image.BICUBIC)
    hmask = np.asarray(Image.fromarray((hm * 255).astype(np.uint8)).resize(g.size, Image.NEAREST)) > 0
    ink = np.asarray(g) < 128
    rgba = np.zeros((g.size[1], g.size[0], 4), np.uint8)
    rgba[ink & ~hmask] = (17, 17, 17, 255)
    rgba[ink & hmask] = tuple(int(HIT[i:i + 2], 16) for i in (1, 3, 5)) + (255,)
    tree = Image.fromarray(rgba, "RGBA")
    im.paste(tree, (round(x0), round(y0)), tree)
    for tr in TRACKS:
        pts = [px(x, y) for x, y in arc(tr, step=2.0)]
        dr.line([p for p in pts if 0.03 * n <= p[0] <= 0.97 * n], fill=TRACK, width=round(0.045 * n), joint="curve")
    cx, cy = px(*VERTEX)
    r = 0.035 * n
    dr.ellipse([cx - r, cy - r, cx + r, cy + r], fill=TRACK)
    im.putalpha(tile)
    out = io.BytesIO()
    im.resize((size, size), Image.LANCZOS).save(out, "PNG", optimize=True)
    return out.getvalue()


FILES = {"src/wtracker/web/logo.svg": lambda: svg(track_w=7.0, layer_w=5.5, vertex_r=7.5),
         "src/wtracker/web/favicon.png": favicon_png,
         "docs/logo.svg": lambda: svg(ink="#111", tile="#fff")}

if __name__ == "__main__":
    for rel, make in FILES.items():
        data = make()
        (REPO / rel).write_bytes(data if isinstance(data, bytes) else data.encode())
        print(f"wrote {rel} ({len(data) / 1e3:.1f} kB)")
