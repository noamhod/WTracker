# WTracker - written by Noam Tal Hod (noam.hod@weizmann.ac.il)
"""Event displays: an interactive plotly HTML page of one event (port of tracker_lib/evtdisp.py; the matplotlib PDF
version was removed on 25 Dec 2026, the user). Drawn by the reconstruction (plot_online_evtdisp: all fitted tracks)
and by the analysis (plot_offline_evtdisp: the selected tracks), into <run dir>/event_displays/, where browser.py
lists them (index.html)."""
import numpy as np

from .. import geometry as G
from .browser import event_meta, meta_block


### the carrier boards of ELI and of the E320 cosmics (the user, 25 Dec 2026: E320 cosmics drawn like ELI): the geometry
### is the one of the track fit (fit_board_* in [FIT]), or the same numbers if the fit does not use it. the thickness and
### the connector tongue are from the CAD "2 9CA pack". E320 beam displays draw none.
BOARD_THICK  = 1.6              ### mm
BOARD_TONGUE = (35.,48.7,27.)   ### mm, chip frame: from,to along the short side (readout y), half width along the long side
BOARD_COLORS = {0:"#8f7a3d", 1:"#4f7f8c"}
def get_boards(cfg, geo):
    ### {det: 24 corners (12 on each face) of its board in the same frame as geo.chips_3d}, or {} if there are no boards
    if(not cfg["boards_in_displays"]): return {}   ### the facility's (config/facilities.toml): ELI-NP, WLAB, E320 cosmics
    board = cfg["fit_board"] if("fit_board" in cfg) else {"dz":{0:+0.8,1:-0.8}, "half":[35.,35.], "hole":[-15.5,15.5,-8.4,4.6]}
    (hu,hv),(u0,u1,v0,v1),(t0,t1,tu) = board["half"],board["hole"],BOARD_TONGUE
    out  = [(-hu,-hv),(hu,-hv),(hu,hv),(tu,hv),(tu,hv+t1-t0),(-tu,hv+t1-t0),(-tu,hv),(-hu,hv)]
    hole = [(u0,v0),(u1,v0),(u1,v1),(u0,v1)]
    boards = {}
    for det in cfg["detectors"]:
        zc  = board["dz"][cfg["det2stvchp"][det][0]]
        pts = [geo.to_lab([u,v,0.],det) for u,v in out+hole]
        boards[det] = np.array([[x,y,z+zc+s*BOARD_THICK/2.] for s in (-1,+1) for x,y,z in pts])
    return boards

### the faces of one board as quads of corner numbers: both surfaces around the opening, the outer edge, the edge of the opening
def board_quads():
    flat  = [(0,1,9,8),(1,2,10,9),(2,7,11,10),(7,0,8,11),(3,4,5,6)]
    outer = [0,1,2,3,4,5,6,7]
    hole  = [8,9,10,11]
    quads = [tuple(i+s for i in q) for s in (0,12) for q in flat]
    for loop in (outer,hole): quads += [(a,b,b+12,a+12) for a,b in zip(loop,loop[1:]+loop[:1])]
    return quads

### the same loops as closed lines, to draw the outline of the board
def board_loops():
    return [[i+s for i in loop+loop[:1]] for s in (0,12) for loop in ([0,1,2,3,4,5,6,7],[8,9,10,11])]

### the box of the display: the world of the config. the E320 cosmics (the user, 25 Dec 2026: drawn like ELI) have the
### world of the beam line (~200 x 250 x 250 mm), so their box is the boards with a margin, as the ELI world is
def disp_world(cfg, boards):
    if(cfg["beam_line"] and cfg["runtype"]=="cosmics" and len(boards)>0):
        pts = np.concatenate(list(boards.values()))
        return {a:[float(pts[:,i].min()-10.), float(pts[:,i].max()+10.)] for i,a in enumerate("xyz")}
    return cfg["world"]

### the z where the dashed extrapolations of a track end: the window and the dump direction of the beam line, or for
### the E320 cosmics the two ends of their box
def extrap_z(cfg, world):
    if(cfg["beam_line"] and cfg["runtype"]=="cosmics"): return world["z"][0], world["z"][1]
    return world["z"][0], world["z"][1]*0.55

### the axes: the box of the display, widened to the boards if there are any
def axis_ranges(cfg, boards):
    world = disp_world(cfg, boards)
    rng = [list(world[a]) for a in ("x","y","z")]
    if(len(boards)>0):
        pts = np.concatenate(list(boards.values()))
        rng = [[float(min(r[0],pts[:,i].min()-2)), float(max(r[1],pts[:,i].max()+2))] for i,r in enumerate(rng)]
    return rng


### the clusters on the tracks a display draws (chi2/dof <= chi2threshold), as (det,CID): these are drawn with their
### track, so the layer of all clusters only shows the others (in gray)
def drawn_track_clusters(tracks,chi2threshold):
    return {(det,c.CID) for t in tracks if(t.chi2ndof<=chi2threshold) for det,c in t.trkcls.items()}

###################################################################################
### the event, drawn with plotly into one interactive html page (webgl: correct   ###
### depth per pixel, so the two ELI staves ~5mm apart in z do not z-fight).      ###
### nclusters: {chip: clusters} of the whole event, for the numbers the browser  ###
### filters on (default: the clusters passed, which the reco has in full).       ###
###################################################################################
def plot_event_3d(cfg,geo,run,start,duration,evt,fname,clusters,tracks,chi2threshold=1.,showtrkcls=False,showallcls=False,showwindow=True,showpipe=True,ismultiproc=False,shot_type="",jsmode="directory",nclusters=None):
    import plotly.graph_objects as go
    data = []
    
    ### the chips, one mesh per detector so each can be hovered and toggled by name
    L1verts = geo.chips_3d()
    boards = get_boards(cfg,geo)
    ranges = axis_ranges(cfg,boards)
    for idet,det in enumerate(cfg["detectors"]):
        if(idet>=len(L1verts)): break
        v = np.asarray(L1verts[idet])
        data.append( go.Mesh3d(x=v[:,0], y=v[:,1], z=v[:,2],
                               i=[0,0], j=[1,2], k=[2,3],   ### the quad as two triangles
                               color="green", opacity=(0.20 if(len(boards)==0) else 0.45), name="chips",
                               legendgroup="chips", showlegend=(idet==0),
                               hovertemplate=f"{det}<extra></extra>") )
    
    ### the carrier boards (ELI), one mesh each, toggled per stave. the outline is a line, so the edges stay visible
    tri = np.array([t for q in board_quads() for t in ((q[0],q[1],q[2]),(q[0],q[2],q[3]))])
    for stv in sorted({cfg["det2stvchp"][det][0] for det in boards}):
        col,first,edge = BOARD_COLORS[stv%len(BOARD_COLORS)],True,[[],[],[]]
        for det,v in boards.items():
            if(cfg["det2stvchp"][det][0]!=stv): continue
            data.append( go.Mesh3d(x=v[:,0], y=v[:,1], z=v[:,2], i=tri[:,0], j=tri[:,1], k=tri[:,2],
                                   color=col, opacity=0.13, flatshading=True, name=f"carrier boards, stave {stv}",
                                   legendgroup=f"boards{stv}", showlegend=first,
                                   hovertemplate=f"carrier board of {det}<br>{BOARD_THICK:g} mm FR-4<extra></extra>") )
            first = False
            for l in board_loops():
                for i in range(3): edge[i] += list(v[l,i])+[None]
        data.append( go.Scatter3d(x=edge[0], y=edge[1], z=edge[2], mode="lines", hoverinfo="skip", showlegend=False,
                                  legendgroup=f"boards{stv}", line=dict(color=col, width=1)) )
    
    ### the window
    if(showwindow and geo.has_window):
        for w in geo.window_outline():
            w = np.asarray(w)
            data.append( go.Mesh3d(x=w[:,0], y=w[:,1], z=w[:,2], i=[0,0], j=[1,2], k=[2,3],
                                   color="gray", opacity=0.20, name="window",
                                   hovertemplate="window<extra></extra>") )
    
    ### the beampipe
    if(showpipe and geo.has_pipe):
        us = np.linspace(0, 2.*np.pi, 60)
        zs = np.linspace(cfg["world"]["z"][0], cfg["world"]["z"][1], 60)
        us,zs = np.meshgrid(us,zs)
        xs = cfg["Rpipe"]*np.cos(us)
        ys = cfg["Rpipe"]*np.sin(us) - cfg["Rpipe"] + cfg["yWindowMin"]
        data.append( go.Surface(x=xs, y=ys, z=zs, opacity=0.25, showscale=False,
                                colorscale=[[0,"blue"],[1,"blue"]], name="beampipe",
                                hoverinfo="skip") )
    
    ### all the clusters on no drawn track (gray), with the chip and the tandem layer in the hover
    if(showallcls):
        ontrk = drawn_track_clusters(tracks,chi2threshold) if(showtrkcls) else set()
        cx,cy,cz,ct = [],[],[],[]
        for det in cfg["detectors"]:
            for cluster in clusters[det]:
                if((det,cluster.CID) in ontrk): continue
                cx.append(cluster.xTmm); cy.append(cluster.yTmm); cz.append(cluster.zTmm)
                ct.append(f"{det}<br>tandem {cfg['det2tdm'][det]}, stave {cfg['det2stv'][det]}"
                          f"<br>{cluster.n} pixels ({cluster.nx}x{cluster.ny})")
        ### mid-gray, and the fewer the bigger and the more solid (the user, 25 Dec 2026): with the carrier boards drawn
        ### the chips are more opaque, and the few clusters of a cosmics event were lost in them (1.6 px light gray);
        ### then 3.2 px near-black was too heavy. Hundreds (ELI beam) stay fine faint dots, as before
        n = len(cx)
        size,opac = (2.4,0.7) if(n<=20) else ((2.0,0.6) if(n<=100) else (1.6,0.5))
        data.append( go.Scatter3d(x=cx, y=cy, z=cz, mode="markers", name=f"{'other ' if(showtrkcls) else ''}clusters ({len(cx)})",
                                  marker=dict(size=size, color="#555", opacity=opac),
                                  text=ct, hovertemplate="%{text}<br>(%{x:.3f}, %{y:.3f}, %{z:.3f})<extra></extra>") )
    
    ### the tracks. the segments are batched into a few traces with None separators,
    ### since an event can hold thousands of them and one trace each is far too slow.
    seg = {"red":{"trk":[[],[],[]], "ext":[[],[],[]]}, "orange":{"trk":[[],[],[]], "ext":[[],[],[]]},
           "blue":{"trk":[[],[],[]], "ext":[[],[],[]]}}
    tx,ty,tz,tt = [],[],[],[]
    goodtrk,ncross = 0,0
    for track in tracks:
        if(track.chi2ndof>chi2threshold): continue
        goodtrk += 1
        r0,rN,rW,rF,rD = geo.track_at_extremes(track.params)
        zwin,zdmp = extrap_z(cfg, disp_world(cfg, boards))
        xw,yw,zw = G.line(zwin, track.params)        ### window
        xd,yd,zd = G.line(zdmp, track.params)        ### dump
        ### red/orange is nothing but the inclination in y-z: rising or falling with z
        ### clusters on chips of more than one stave = the track crossed the two staves
        iscross = (len(set(cfg["det2stv"][det] for det in track.trkcls))>1)
        ncross += int(iscross)
        col = "blue" if(iscross) else ("red" if(rN[1]>=r0[1]) else "orange")
        for a,b,which in ((r0,rN,"trk"), (rN,(xw,yw,zw),"ext"), ((xd,yd,zd),rN,"ext")):
            for i in range(3):
                seg[col][which][i] += [a[i], b[i], None]
        if(showtrkcls):
            for det in cfg["detectors"]:
                if(det not in track.trkcls): continue
                c = track.trkcls[det]
                tx.append(c.xTmm); ty.append(c.yTmm); tz.append(c.zTmm)
                tt.append(f"{det}<br>tandem {cfg['det2tdm'][det]}, stave {cfg['det2stv'][det]}"
                          f"<br>{c.n} pixels<br>track #{goodtrk}, chi2/dof={track.chi2ndof:.2f}")
    inclin = {"red":"y rising with z", "orange":"y falling with z", "blue":"crossing BOTH staves"}
    for col in ("red","orange","blue"):
        if(len(seg[col]["trk"][0])>0):
            data.append( go.Scatter3d(x=seg[col]["trk"][0], y=seg[col]["trk"][1], z=seg[col]["trk"][2],
                                      mode="lines", name=f"tracks, {inclin[col]}", hoverinfo="skip",
                                      line=dict(color=col, width=(3 if col=="blue" else 2))) )
        if(len(seg[col]["ext"][0])>0):
            data.append( go.Scatter3d(x=seg[col]["ext"][0], y=seg[col]["ext"][1], z=seg[col]["ext"][2],
                                      mode="lines", name=f"extrapolation, {inclin[col]}", hoverinfo="skip",
                                      line=dict(color=col, width=1, dash="dash")) )
    if(len(tx)>0):
        data.append( go.Scatter3d(x=tx, y=ty, z=tz, mode="markers", name=f"track clusters ({len(tx)})",
                                  marker=dict(size=2.6, color="red"),
                                  text=tt, hovertemplate="%{text}<br>(%{x:.3f}, %{y:.3f}, %{z:.3f})<extra></extra>") )
    
    ### short lines rather than one long one: plotly centres the title and does not wrap
    ### it, so on a phone a single long line gets clipped at both ends. shot_type can be
    ### the whole file name, so it gets a line of its own.
    titl = f"Run{run}, Trig:{evt}"
    if(shot_type!=""): titl = f"{titl}<br><sub>{shot_type}</sub>"
    titl = f"{titl}<br><sub>{goodtrk} tracks with chi2/dof<{chi2threshold:g}</sub>"
    fig = go.Figure(data=data)
    fig.update_layout(title=dict(text=titl, x=0.5, font=dict(size=13)),
                      template="plotly_white", showlegend=True,
                      ### horizontal, so it does not eat half of a phone screen
                      legend=dict(orientation="h", yanchor="bottom", y=-0.08, xanchor="left", x=0,
                                  font=dict(size=10)),
                      margin=dict(l=0,r=0,t=58,b=0),
                      scene=dict(xaxis=dict(title="x [mm]", range=ranges[0]),
                                 yaxis=dict(title="y [mm]", range=ranges[1]),
                                 zaxis=dict(title="z [mm]", range=ranges[2]),
                                 ### with the boards: true proportions
                                 **(dict(aspectmode="cube") if(len(boards)==0) else
                                    dict(aspectmode="manual", aspectratio={a:(r[1]-r[0])/115. for a,r in zip("xyz",ranges)})),
                                 camera=dict(eye=dict(x=-1.5,y=-1.5,z=0.9))))
    ### goes into the event_displays folder of the run dir.
    ### jsmode="directory" drops ONE plotly.min.js there and every event page points at it,
    ### so the folder works with no server and no network but the pages stay ~50kB.
    ### jsmode="inline" bakes the js into the page: ~5MB, but it is ONE file that opens
    ### anywhere on its own - use it when sending a single event to someone.
    fout = fname if(fname.endswith(".html")) else fname+".html"
    fig.write_html(fout, include_plotlyjs=jsmode, full_html=True,
                   config={"responsive":True, "displaylogo":False, "scrollZoom":True})
    ### make it readable on a phone: without a viewport meta a phone lays the page out at a
    ### ~980px virtual width and then shrinks it, and the plot div is height:100% which needs
    ### html and body to have a height of their own.
    head = ('<meta charset="utf-8" />'
            '<meta name="viewport" content="width=device-width, initial-scale=1, maximum-scale=5" />'
            '<style>html,body{height:100%;width:100%;margin:0;padding:0;overflow:hidden}'
            '.plotly-graph-div{width:100vw !important;height:100vh !important}</style>')
    from ..branding import favicon_link
    head += favicon_link()
    html = open(fout).read().replace('<meta charset="utf-8" />', head, 1)
    ### with jsmode="directory" the page needs plotly.min.js next to it. if the file was moved
    ### out of the folder on its own the page just comes up blank, which looks like a broken
    ### display - say so instead.
    guard = ("""<script>window.addEventListener("load",function(){
  if(window.Plotly) return;
  document.body.innerHTML = '<div style="font:14px/1.6 -apple-system,sans-serif;padding:2em;max-width:34em;margin:auto">'
    + '<h3 style="margin:0 0 .6em">The plot library did not load</h3>'
    + '<p>This page was written with the shared-library option, so it needs '
    + '<code>plotly.min.js</code> sitting in the same folder. Copy the whole '
    + '<code>event_displays</code> folder, not just this file.</p>'
    + '<p>For a file that stands on its own, write it with <code>jsmode="inline"</code>.</p></div>';
});</script>
</body>""")
    html = html.replace("</body>", guard, 1)
    ### the numbers the event list filters on (browser.py), from the whole event
    ncls = dict(nclusters) if(nclusters) else {det:len(clusters.get(det,[])) for det in cfg["detectors"]}
    html = html.replace("</body>", meta_block(event_meta(cfg,run,evt,shot_type,ncls,goodtrk,ncross))+"\n</body>", 1)
    open(fout,"w").write(html)
    if(cfg["dbg"]): print(f"In event display 3d: plotted {goodtrk} good tracks --> {fout}")
    return fout



class EventDisplay:
    """plot_event_3d bound to one configuration and geometry."""

    def __init__(self, cfg, geo):
        self.cfg, self.geo = cfg, geo

    def plot_event_3d(self, *a, **k):
        return plot_event_3d(self.cfg, self.geo, *a, **k)
