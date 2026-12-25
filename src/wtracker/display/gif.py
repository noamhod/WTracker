# WTracker - written by Noam Tal Hod (noam.hod@weizmann.ac.il)
"""A rotating GIF of an event display page (the HTML that plot_event_3d writes; port of scripts/evtdisp_gif.py).
The figure is read out of the page and the frames are rendered by plotly itself (kaleido: pip install kaleido)."""
from __future__ import annotations

import io
import json
import math
from pathlib import Path

from ..errors import WTrackerError


def _block(t, k, op, cl):
    """The text of the bracketed block that starts at t[k] (strings skipped)."""
    d, n = 0, k
    while n < len(t):
        c = t[n]
        if c == '"':
            n += 1
            while t[n] != '"' or t[n - 1] == '\\':
                n += 1
        elif c == op:
            d += 1
        elif c == cl:
            d -= 1
            if d == 0:
                return t[k:n + 1]
        n += 1
    raise WTrackerError("could not parse the figure out of the html")


def figure_from_html(path):
    import plotly.graph_objects as go
    s = Path(path).read_text()
    i = s.find("Plotly.newPlot(")
    if i < 0:
        raise WTrackerError(f"{path} does not look like a plotly page")
    sdata = _block(s, s.index("[", i), "[", "]")
    slayout = _block(s, s.index("{", s.index("[", i) + len(sdata)), "{", "}")
    return go.Figure(data=json.loads(sdata), layout=json.loads(slayout))


def html_to_gif(html, out=None, nframes=36, ms=80, width=700, height=700, scale=1., colors=128, elev=None, log=print):
    """One full turn around z at the distance and height of the page's camera (elev: another camera height).
    scale renders bigger and grows the fonts and line widths with it (kaleido's own scale only enlarges the webgl
    canvas, which is no sharper). colors: the GIF palette size, 2..256, taken from the first frame."""
    from PIL import Image
    import importlib.util
    if importlib.util.find_spec("kaleido") is None:
        raise WTrackerError("the GIF needs kaleido: pip install kaleido")
    if not 2 <= colors <= 256:
        raise WTrackerError(f"colors must be between 2 and 256, got {colors}")
    html = Path(html)
    if not html.is_file():
        raise WTrackerError(f"no such file: {html}")
    out = Path(out) if out else html.with_suffix(".gif")
    fig = figure_from_html(html)
    cam = fig.layout.scene.camera
    eye = cam.eye if (cam is not None and cam.eye is not None) else None
    r = math.hypot(eye.x, eye.y) if eye is not None else 2.1
    z = eye.z if (eye is not None and elev is None) else (elev if elev is not None else 0.9)
    if scale != 1.:
        width, height = int(round(width * scale)), int(round(height * scale))
        for tr in fig.data:
            mk = getattr(tr, "marker", None)
            if mk is not None and getattr(mk, "size", None) is not None:
                tr.marker.size = mk.size * scale
            ln = getattr(tr, "line", None)
            if ln is not None and getattr(ln, "width", None) is not None:
                tr.line.width = ln.width * scale
        base = fig.layout.font.size if fig.layout.font.size is not None else 12
        fig.update_layout(font=dict(size=base * scale))
        for ax in ("xaxis", "yaxis", "zaxis"):
            a = fig.layout.scene[ax]
            if a is None:
                continue
            tf = a.tickfont.size if (a.tickfont is not None and a.tickfont.size is not None) else base
            a.tickfont = dict(size=tf * scale)
            tl = (a.title.font.size if (a.title is not None and a.title.font is not None and a.title.font.size is not None)
                  else base)
            a.title.font = dict(size=tl * scale)
    fig.update_layout(width=width, height=height, showlegend=False, title=None, margin=dict(l=0, r=0, t=0, b=0))
    frames = []
    for k in range(nframes):
        a = 2. * math.pi * k / nframes
        fig.update_layout(scene_camera=dict(eye=dict(x=r * math.cos(a), y=r * math.sin(a), z=z)))
        frames.append(Image.open(io.BytesIO(fig.to_image(format="png"))).convert("RGB"))
        log(f"  rendering {k + 1}/{nframes}")
    pal = frames[0].quantize(colors=colors, method=Image.MEDIANCUT)  # one palette: stable colours, small file
    gif = [f.quantize(palette=pal) for f in frames]
    gif[0].save(out, save_all=True, append_images=gif[1:], duration=ms, loop=0, optimize=True)
    w, h = gif[0].size
    log(f"  wrote {out}  ({out.stat().st_size / 1e6:.2f} MB, {nframes} frames of {w}x{h}, {colors} colours, {ms} ms each)")
    return out
