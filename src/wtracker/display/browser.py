# WTracker - written by Noam Tal Hod (noam.hod@weizmann.ac.il)
"""The page to browse the event displays (the user, 25 Dec 2026): the events in a list on the left, filtered by the
largest number of clusters on a layer, the number of tracks and the number of cross-stave tracks; the display of the
event clicked on the right. `wtracker displays serve` serves it at /, and the reconstruction and the analysis write it
as index.html into each event_displays folder they draw into (it also opens straight from the disk).

The numbers of a page: pages drawn since 25 Dec 2026 carry them in a JSON block (META_ID), written by plot_event_3d
from the event's own cluster counts. Older pages are read from what they draw: the title (tracks), the blue trace
(cross-stave tracks) and the hover texts of the clusters (chip, layer). A page drawn without plot_evtdisp_allcls shows
only the clusters on its tracks, so its cluster counts are a lower limit ("complete": false).

A layer is a tandem layer (det2tdm): the chips at one z, one chip in the E320 setups, one chip per stave at ELI."""
from __future__ import annotations

import base64
import json
import re
from collections import Counter
from pathlib import Path

INDEX = "index.html"
META_ID = "wtracker-event"
CROSS_TRACE = "tracks, crossing BOTH staves"   # the trace name plot_event_3d gives the cross-stave tracks
_META_RE = re.compile(r'<script type="application/json" id="' + META_ID + r'">(.*?)</script>', re.S)


# ------------------------------------------------------------------------------------------- the numbers of a page
def event_meta(cfg, run, trigger, shot_type, nclusters: dict, tracks: int, cross: int) -> dict:
    """What the browser filters on, for one event: nclusters is {chip: clusters} of the whole event."""
    per_layer = Counter()
    for det in cfg["detectors"]:
        per_layer[cfg["det2tdm"][det]] += int(nclusters.get(det, 0))
    layers = [per_layer[k] for k in sorted(set(cfg["det2tdm"][d] for d in cfg["detectors"]))]
    return {"run": int(run), "trigger": int(trigger), "shot": shot_type, "tracks": int(tracks), "cross": int(cross),
            "clusters_per_layer": layers, "max_clusters_per_layer": max(layers) if layers else 0,
            "clusters_per_chip": {det: int(nclusters.get(det, 0)) for det in cfg["detectors"]},
            "staves": len(set(cfg["det2stv"][d] for d in cfg["detectors"])), "complete": True}


def meta_block(meta: dict) -> str:
    """The JSON block that carries the numbers inside the display page."""
    text = json.dumps(meta).replace("</", "<\\/")
    return f'<script type="application/json" id="{META_ID}">{text}</script>'


def _block(t, k, op, cl):
    """The bracketed block that starts at t[k] (strings skipped)."""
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
    raise ValueError("unbalanced brackets")


def _figure(text):
    """(traces, layout) of the plotly figure of a page (the last newPlot call: an inline plotly.js comes before it)."""
    i = text.rfind("Plotly.newPlot(")
    if i < 0:
        raise ValueError("no plotly figure in the page")
    k = text.index("[", i)
    data = _block(text, k, "[", "]")
    layout = _block(text, text.index("{", k + len(data)), "{", "}")
    return json.loads(data), json.loads(layout)


def _values(v):
    """A plotly array: a list, or {"dtype", "bdata"} (base64 of a numpy array)."""
    if isinstance(v, dict) and "bdata" in v:
        import numpy as np
        return np.frombuffer(base64.b64decode(v["bdata"]), dtype=np.dtype(v["dtype"])).tolist()
    return list(v or [])


def _from_drawing(text) -> dict:
    """The numbers of a page that has no JSON block, from what it draws."""
    traces, layout = _figure(text)
    title = layout.get("title", "")
    title = title.get("text", "") if isinstance(title, dict) else str(title)
    out = {}
    if m := re.search(r"Run(\d+), Trig:(\d+)", title):
        out["run"], out["trigger"] = int(m.group(1)), int(m.group(2))
    if m := re.search(r"(\d+) tracks with chi2/dof", title):
        out["tracks"] = int(m.group(1))
    subs = [s for s in re.findall(r"<sub>(.*?)</sub>", title) if "tracks with" not in s]
    if subs:
        out["shot"] = subs[0]
    cross, complete, seen, per_chip, layer_of, staves = 0, False, set(), Counter(), {}, set()
    for tr in traces:
        name = tr.get("name") or ""
        if name == CROSS_TRACE:
            cross = len(_values(tr.get("x"))) // 3       # each track is drawn as [start, end, None]
        allcls = re.fullmatch(r"(other )?clusters \(\d+\)", name)
        if allcls:
            complete = True
        if allcls or re.fullmatch(r"track clusters \(\d+\)", name):
            for x, y, z, t in zip(_values(tr.get("x")), _values(tr.get("y")), _values(tr.get("z")), tr.get("text") or []):
                parts = str(t).split("<br>")
                det = parts[0]
                key = (det, round(x, 5), round(y, 5), round(z, 5))   # a cluster on two tracks is listed twice
                if key in seen:
                    continue
                seen.add(key)
                per_chip[det] += 1
                if len(parts) > 1 and (m := re.match(r"tandem (\d+), stave (\d+)", parts[1])):
                    layer_of[det] = int(m.group(1))
                    staves.add(int(m.group(2)))
    per_layer = Counter()
    for det, n in per_chip.items():
        per_layer[layer_of.get(det, 0)] += n
    layers = [per_layer[k] for k in range(max(per_layer) + 1)] if per_layer else []
    out.update(cross=cross, clusters_per_layer=layers, max_clusters_per_layer=max(layers) if layers else 0,
               clusters_per_chip=dict(per_chip), complete=complete)
    if staves:
        out["staves"] = len(staves)
    return out


def page_info(path) -> dict:
    """The numbers of one display page; never raises (a page it cannot read gets "error" and no numbers)."""
    path = Path(path)
    info = {"file": path.name, "kind": "analysis" if "_offline_" in path.name else "reconstruction"}
    try:
        text = path.read_text(errors="replace")
        m = _META_RE.search(text)
        info.update(json.loads(m.group(1)) if m else _from_drawing(text))
    except Exception as e:       # noqa: BLE001 - one odd page must not take the whole list down
        info["error"] = f"{type(e).__name__}: {e}"
    if "trigger" not in info and (m := re.search(r"_(\d+)\.html$", path.name)):
        info["trigger"] = int(m.group(1))
    return info


def pages(folder) -> list[Path]:
    """The display pages of a folder (not the index)."""
    folder = Path(folder)
    return sorted(p for p in folder.glob("*.html") if p.name != INDEX) if folder.is_dir() else []


def collect(root, folders, cache=None) -> list[dict]:
    """The numbers of every page in the folders, with "src" (its path relative to root, for the page's links),
    in the order run, trigger. cache: {(path, mtime): info}, so a server reads each page once."""
    root, out = Path(root), []
    for folder in folders:
        for p in pages(folder):
            key = (str(p), p.stat().st_mtime_ns)
            info = cache.get(key) if cache is not None else None
            if info is None:
                info = page_info(p)
                if cache is not None:
                    cache[key] = info
            out.append({**info, "src": p.relative_to(root).as_posix()})
    out.sort(key=lambda e: (e.get("run") or 0, e.get("trigger") or 0, e.get("kind", "")))
    return out


def write_index(folder, title: str = "", log=None) -> Path | None:
    """index.html in an event_displays folder (None if it has no pages)."""
    folder = Path(folder)
    entries = collect(folder, [folder])
    if not entries:
        return None
    path = folder / INDEX
    path.write_text(index_html(entries, title or f"{folder.parent.parent.name} / {folder.parent.name}"))
    if log is not None:
        log(f"event displays: {len(entries)} pages, to browse in {path}")
    return path


# ------------------------------------------------------------------------------------------- the page
def index_html(entries: list[dict], title: str) -> str:
    esc = title.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")
    data = json.dumps(entries, separators=(",", ":")).replace("</", "<\\/")
    from ..branding import brand
    return brand(_PAGE.replace("__TITLE__", esc)).replace("__DATA__", data)


_PAGE = r"""<!DOCTYPE html>
<!-- WTracker - written by Noam Tal Hod (noam.hod@weizmann.ac.il) -->
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>__TITLE__ - event displays</title>
<!--WTRACKER-FAVICON-->
<style>
:root{--side:#f6f7f9;--line:#dde1e6;--text:#1f2328;--muted:#656d76;--sel:#dbe9ff;--accent:#2f62c9;--hover:#eceff3;--warn:#9a6700}
*{box-sizing:border-box}
html,body{height:100%;margin:0}
body{font:13px/1.4 -apple-system,BlinkMacSystemFont,"Segoe UI",Helvetica,Arial,sans-serif;color:var(--text);background:#fff}
#app{display:flex;height:100%}
#side{width:360px;flex:none;display:flex;flex-direction:column;background:var(--side);border-right:1px solid var(--line)}
header{padding:12px 14px 6px;display:flex;gap:10px;align-items:center}
header .logo svg{width:55px;height:42px;display:block}
h1{font-size:15px;margin:0}
.sub{color:var(--muted);font-size:12px;margin-top:2px;overflow-wrap:anywhere}
#filters{padding:4px 14px 10px;border-bottom:1px solid var(--line)}
.f{display:grid;grid-template-columns:1fr 56px 12px 56px;align-items:center;gap:4px;margin:5px 0}
.f input,.f select{width:100%;padding:3px 5px;border:1px solid var(--line);border-radius:4px;font:inherit;background:#fff;color:var(--text)}
.f select{grid-column:2/5}
.dash{text-align:center;color:var(--muted)}
.row2{display:flex;justify-content:space-between;align-items:center;margin-top:8px;color:var(--muted)}
button{font:inherit;color:var(--text);border:1px solid var(--line);background:#fff;border-radius:4px;padding:2px 9px;cursor:pointer}
button:hover:not(:disabled){background:var(--hover)}
button:disabled{opacity:.4;cursor:default}
#list{flex:1;overflow:auto;outline:none}
table{width:100%;border-collapse:collapse}
th{position:sticky;top:0;background:var(--side);text-align:right;font-weight:600;padding:5px 7px;border-bottom:1px solid var(--line);cursor:pointer;user-select:none;white-space:nowrap}
th:first-child,td:first-child{text-align:left}
td{padding:4px 7px;text-align:right;border-bottom:1px solid #edf0f3;font-variant-numeric:tabular-nums;white-space:nowrap}
tbody tr{cursor:pointer}
tbody tr:hover{background:var(--hover)}
tbody tr.sel{background:var(--sel);box-shadow:inset 3px 0 0 var(--accent)}
.lo{color:var(--warn)}
#note{padding:8px 14px;color:var(--muted);font-size:11.5px;border-top:1px solid var(--line)}
#note p{margin:0 0 4px}
main{flex:1;display:flex;flex-direction:column;min-width:0}
#bar{display:flex;align-items:center;gap:8px;padding:6px 12px;border-bottom:1px solid var(--line);min-height:38px}
#what{flex:1;min-width:0;overflow:hidden;text-overflow:ellipsis;white-space:nowrap}
#bar a{color:var(--accent);text-decoration:none;white-space:nowrap}
#stage{flex:1;position:relative}
iframe{position:absolute;inset:0;width:100%;height:100%;border:0}
#msg{position:absolute;inset:0;display:flex;align-items:center;justify-content:center;color:var(--muted);pointer-events:none}
@media (max-width:760px){#app{flex-direction:column}#side{width:auto;max-height:50vh;border-right:0;border-bottom:1px solid var(--line)}#note{display:none}}
</style>
</head>
<body>
<div id="app">
 <aside id="side">
  <header><span class="logo" title="WTracker"><!--WTRACKER-LOGO--></span><div><h1>Event displays</h1><div class="sub">__TITLE__</div></div></header>
  <div id="filters">
   <div class="f" title="the largest number of clusters on one layer of the event (a layer: the chips at one z)"><label for="cl0">max clusters on a layer</label><input id="cl0" type="number" min="0" placeholder="min"><span class="dash">&ndash;</span><input id="cl1" type="number" min="0" placeholder="max"></div>
   <div class="f" title="the tracks the display draws (those below the chi2/dof cut)"><label for="tr0">tracks</label><input id="tr0" type="number" min="0" placeholder="min"><span class="dash">&ndash;</span><input id="tr1" type="number" min="0" placeholder="max"></div>
   <div class="f" title="the drawn tracks with clusters on both staves"><label for="cr0">cross-stave tracks</label><input id="cr0" type="number" min="0" placeholder="min"><span class="dash">&ndash;</span><input id="cr1" type="number" min="0" placeholder="max"></div>
   <div class="f" id="runrow"><label for="run">run</label><select id="run"></select></div>
   <div class="f" id="kindrow" title="reconstruction: all fitted tracks below the chi2/dof cut; analysis: the tracks it selects"><label for="kind">drawn by</label><select id="kind"></select></div>
   <div class="row2"><span id="count"></span><button id="reset">clear filters</button></div>
  </div>
  <div id="list" tabindex="0"><table><thead><tr id="head"></tr></thead><tbody id="rows"></tbody></table></div>
  <div id="note"></div>
 </aside>
 <main>
  <div id="bar"><button id="prev" title="previous event (up arrow or k)">&#9664;</button><button id="next" title="next event (down arrow or j)">&#9654;</button><span id="what"></span><a id="alone" target="_blank" rel="noopener">open alone &#8599;</a></div>
  <div id="stage"><iframe id="view" title="event display"></iframe><div id="msg"></div></div>
 </main>
</div>
<script>
const EVENTS = __DATA__;
const $ = id => document.getElementById(id);
const esc = s => String(s).replace(/[&<>"]/g, c => ({"&":"&amp;","<":"&lt;",">":"&gt;",'"':"&quot;"}[c]));
const runs = [...new Set(EVENTS.map(e => e.run))].sort((a, b) => a - b);
const kinds = [...new Set(EVENTS.map(e => e.kind))].sort();
const COLS = [
  runs.length > 1 && {key: "run", label: "run"},
  {key: "trigger", label: "trigger"},
  {key: "tracks", label: "tracks", title: "tracks drawn"},
  {key: "cross", label: "cross", title: "cross-stave tracks"},
  {key: "max_clusters_per_layer", label: "max cls/layer", title: "the largest number of clusters on one layer"},
].filter(Boolean);
const RANGES = [["cl", "max_clusters_per_layer"], ["tr", "tracks"], ["cr", "cross"]];
let shown = [], cur = -1, sortKey = null, sortDir = 1;

function num(id) { const v = $(id).value.trim(); return v === "" ? null : Number(v); }
function passes(e) {
  for (const [p, k] of RANGES) {
    const lo = num(p + "0"), hi = num(p + "1"), v = e[k];
    if (lo === null && hi === null) continue;
    if (v === undefined || v === null) return false;
    if ((lo !== null && v < lo) || (hi !== null && v > hi)) return false;
  }
  if ($("run").value !== "all" && String(e.run) !== $("run").value) return false;
  if ($("kind").value !== "all" && e.kind !== $("kind").value) return false;
  return true;
}
function value(e, k) {
  const v = e[k];
  if (v === undefined || v === null) return "?";
  return (k === "max_clusters_per_layer" && e.complete === false) ? `<span class="lo">${v}*</span>` : v;
}
function tip(e) {
  if (e.error) return "could not read this page: " + e.error;
  let t = "clusters per layer: " + (e.clusters_per_layer || []).join(", ");
  if (e.complete === false) t += "\n(only the clusters on the drawn tracks: the page was drawn without plot_evtdisp_allcls)";
  return t;
}
function plural(n, w) { return `${n} ${w}${n === 1 ? "" : "s"}`; }
function describe(e) {
  const bits = [`<b>Run ${esc(e.run ?? "?")}</b>`, `trigger <b>${esc(e.trigger ?? "?")}</b>`];
  if (e.tracks !== undefined) bits.push(plural(e.tracks, "track"));
  if (e.cross !== undefined) bits.push(`${e.cross} cross-stave`);
  if (e.clusters_per_layer) bits.push(`clusters per layer ${e.clusters_per_layer.join(", ")}${e.complete === false ? " (on tracks only)" : ""}`);
  if (e.shot) bits.push(esc(e.shot));
  if (kinds.length > 1) bits.push(esc(e.kind));
  return bits.join(" &middot; ");
}
function render() {
  $("head").innerHTML = COLS.map(c => `<th data-k="${c.key}" title="${esc(c.title || "")}">${c.label}${sortKey === c.key ? (sortDir > 0 ? " &#9650;" : " &#9660;") : ""}</th>`).join("");
  const rows = $("rows");
  rows.innerHTML = "";
  shown.forEach((e, i) => {
    const tr = document.createElement("tr");
    tr.innerHTML = COLS.map(c => `<td>${value(e, c.key)}</td>`).join("");
    tr.title = tip(e);
    tr.onclick = () => select(i);
    rows.appendChild(tr);
  });
}
function select(i) {
  const rows = $("rows").children;
  if (cur >= 0 && rows[cur]) rows[cur].classList.remove("sel");
  cur = i;
  $("prev").disabled = i <= 0;
  $("next").disabled = i < 0 || i >= shown.length - 1;
  if (i < 0) {
    $("view").removeAttribute("src");
    $("msg").textContent = EVENTS.length ? "no event passes the filters" : "no event displays here yet";
    $("what").textContent = "";
    $("alone").style.visibility = "hidden";
    return;
  }
  const e = shown[i];
  rows[i].classList.add("sel");
  rows[i].scrollIntoView({block: "nearest"});
  $("what").innerHTML = describe(e);
  $("what").title = tip(e);
  $("alone").href = e.src;
  $("alone").style.visibility = "visible";
  if ($("view").getAttribute("src") !== e.src) {
    $("msg").textContent = "loading\u2026";
    $("view").src = e.src;
  }
  history.replaceState(null, "", "#" + encodeURIComponent(e.src));
}
function apply() {
  const was = cur >= 0 ? shown[cur] : null;
  shown = EVENTS.filter(passes);
  if (sortKey) shown.sort((a, b) => sortDir * (((a[sortKey] ?? -1) - (b[sortKey] ?? -1)) || ((a.run ?? 0) - (b.run ?? 0)) || ((a.trigger ?? 0) - (b.trigger ?? 0))));
  render();
  $("count").textContent = `${shown.length} of ${plural(EVENTS.length, "event")}`;
  const i = shown.indexOf(was);
  select(i >= 0 ? i : (shown.length ? 0 : -1));
}
$("view").onload = () => { $("msg").textContent = ""; };
$("head").onclick = ev => {
  const k = ev.target.closest("th")?.dataset.k;
  if (!k) return;
  if (sortKey === k) sortDir = -sortDir; else { sortKey = k; sortDir = k === "trigger" || k === "run" ? 1 : -1; }
  apply();
};
for (const [p] of RANGES) for (const s of ["0", "1"]) $(p + s).oninput = apply;
$("prev").onclick = () => { if (cur > 0) select(cur - 1); };
$("next").onclick = () => { if (cur < shown.length - 1) select(cur + 1); };
$("reset").onclick = () => {
  for (const [p] of RANGES) for (const s of ["0", "1"]) $(p + s).value = "";
  $("run").value = "all"; $("kind").value = "all";
  apply();
};
document.addEventListener("keydown", ev => {
  if (ev.target.matches("input, select") || ev.metaKey || ev.ctrlKey || ev.altKey) return;
  if ((ev.key === "ArrowDown" || ev.key === "j") && cur < shown.length - 1) { select(cur + 1); ev.preventDefault(); }
  else if ((ev.key === "ArrowUp" || ev.key === "k") && cur > 0) { select(cur - 1); ev.preventDefault(); }
});
$("run").innerHTML = `<option value="all">all ${runs.length} runs</option>` + runs.map(r => `<option value="${r}">${r}</option>`).join("");
$("kind").innerHTML = `<option value="all">both</option>` + kinds.map(k => `<option value="${k}">the ${k}</option>`).join("");
if (runs.length < 2) $("runrow").style.display = "none";
if (kinds.length < 2) $("kindrow").style.display = "none";
const partial = EVENTS.filter(e => e.complete === false).length, broken = EVENTS.filter(e => e.error).length;
$("note").innerHTML = "<p>Up/down arrows (or j/k) step through the list; click a column to sort by it.</p>"
  + (partial ? `<p><span class="lo">*</span> ${plural(partial, "page")} drawn without PLOT.plot_evtdisp_allcls: only the clusters on the drawn tracks are counted.</p>` : "")
  + (broken ? `<p>${plural(broken, "page")} could not be read (? in the list).</p>` : "");
const want = decodeURIComponent(location.hash.slice(1));
shown = EVENTS.filter(passes);
render();
$("count").textContent = `${shown.length} of ${plural(EVENTS.length, "event")}`;
const start = shown.findIndex(e => e.src === want);
select(start >= 0 ? start : (shown.length ? 0 : -1));
$("list").focus();
</script>
</body>
</html>
"""
