#!/usr/bin/python
import time
import sys
import os
import pickle
import numpy as np
import matplotlib
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d import Axes3D
from mpl_toolkits.mplot3d.art3d import Poly3DCollection, Line3DCollection

sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), '..')))
from tracker_lib import config
from tracker_lib import objects, utils

features = [
    "trk_theta_xz", "trk_theta_yz",
    "bpm_3156_x",   "bpm_3156_y",
    "bpm_3218_x",   "bpm_3218_y",
    "bpm_3265_x",   "bpm_3265_y",
    "bpm_3315_x",   "bpm_3315_y",
    "trk_xDipole",  "trk_yDipole",
    "trk_xLayer0",  "trk_yLayer0",
    "trk_xClsLyr0",  "trk_yClsLyr0",
    "trk_xClsLyr4",  "trk_yClsLyr4",
]

runs = [1212,1217,1218,1219,
        1220,1221,1223,1226,1227,1228,1229,
        1230,1231,1232,1233,1234,1235,1236,1237,1238,1239,
        1240,1241,1242,1243,1244,1245,1246,1247,1248,1249,
        1250,1251,1252,1253,1254,1255,1256,1257,1258,1259,
        1260,1261,1262,1263,1264,1265,1266,1267,1268,1269,
        1270,1271,1272,1273,1275,1276,1277,1279,1280,1281
]

#############################
#############################
#############################


def collect(data, require_btrfly=False, require_chi2dof3=False):
    """Split unshuttered tracks into even/odd populations, optionally requiring butterfly."""
    keys = features + ["trk_chi2ndof"]
    evn = {k: [] for k in keys}
    odd = {k: [] for k in keys}
    for pkl_event in data:
        if pkl_event["epics_shutter"] == 1:
            continue
        if require_btrfly and pkl_event["trk_in_btrfly"] != 1:
            continue
        if require_chi2dof3 and pkl_event["trk_chi2ndof"] >= 3:
            continue
        target = evn if pkl_event["epics_parity"] == 0 else odd
        for k in keys:
            target[k].append(pkl_event[k])
    for d in (evn, odd):
        for k in keys:
            d[k] = np.asarray(d[k], dtype=float)
    return evn, odd


def plot_grid(evn, odd, suptitle, outname):
    fig, axes = plt.subplots(4, 3, figsize=(15, 16))
    for ax, feat in zip(axes.flat, features):
        ax.scatter(evn[feat], evn["trk_chi2ndof"], s=2, alpha=0.3, c="tab:blue", label=f"Even ({len(evn[feat])})")
        ax.scatter(odd[feat], odd["trk_chi2ndof"], s=2, alpha=0.3, c="tab:red",  label=f"Odd ({len(odd[feat])})")
        ax.set_xlabel(feat)
        ax.set_ylabel(r"$\chi^2/N_{\rm dof}$")
        leg = ax.legend(fontsize=8, markerscale=4)
        for lh in leg.legend_handles:
            lh.set_alpha(1)
    fig.suptitle(suptitle, fontsize=14)
    fig.tight_layout(rect=[0, 0, 1, 0.98])
    fig.savefig(outname)
    print(f"wrote {outname}")


def plot_layer0_xy(evn, odd, suptitle, outname):
    """2D scatter plot of yLayer0 vs xLayer0, even and odd overlaid."""
    xmin, xmax = -512 * 0.02688 / 2, +512 * 0.02688 / 2
    ymin, ymax = 75.05, 75.05 + 29.4
    fig, ax = plt.subplots(figsize=(8, 6))
    ax.scatter(evn["trk_xLayer0"], evn["trk_yLayer0"], s=2, alpha=0.3, c="tab:blue", label=f"Even ({len(evn['trk_xLayer0'])})")
    ax.scatter(odd["trk_xLayer0"], odd["trk_yLayer0"], s=2, alpha=0.3, c="tab:red",  label=f"Odd ({len(odd['trk_xLayer0'])})")
    ax.set_xlim(xmin, xmax)
    ax.set_ylim(ymin, ymax)
    ax.set_xlabel("trk_xLayer0")
    ax.set_ylabel("trk_yLayer0")
    ax.set_aspect("equal")
    leg = ax.legend(fontsize=8, markerscale=4)
    for lh in leg.legend_handles:
        lh.set_alpha(1)
    ax.set_title(suptitle, fontsize=14)
    fig.tight_layout()
    fig.savefig(outname)
    print(f"wrote {outname}")


def plot_xy(evn, odd, xfeat, yfeat, suptitle=None, outname=None,
            xrange=None, yrange=None, equal_aspect=False):
    """Scatter plot of yfeat vs xfeat for the even/odd populations, overlaid.
    xrange/yrange: optional (min, max) tuples; axes are auto-scaled if None.
    """
    fig, ax = plt.subplots(figsize=(8, 6))
    ax.scatter(evn[xfeat], evn[yfeat], s=6, alpha=0.5, c="tab:blue", label=f"Even ({len(evn[xfeat])})")
    ax.scatter(odd[xfeat], odd[yfeat], s=6, alpha=0.5, c="tab:red",  label=f"Odd ({len(odd[xfeat])})")
    if xrange is not None:
        ax.set_xlim(*xrange)
    if yrange is not None:
        ax.set_ylim(*yrange)
    if equal_aspect:
        ax.set_aspect("equal")
    ax.set_xlabel(xfeat)
    ax.set_ylabel(yfeat)
    leg = ax.legend(fontsize=8, markerscale=4)
    for lh in leg.legend_handles:
        lh.set_alpha(1)
    if suptitle is not None:
        ax.set_title(suptitle, fontsize=14)
    fig.tight_layout()
    if outname is None:
        outname = f"{yfeat}_vs_{xfeat}.pdf"
    fig.savefig(outname)
    print(f"wrote {outname}")


def create_butterfly_lines(xrange,det,Npoints=1000):
    ### Solves the tilted hyperbola equation analytically for y given x.
    ### Returns two tuples of arrays: (x, y_upper) and (x, y_lower)
    # Define x range exactly covering the histogram width
    
    ### FOR RUN 1160 (Dipole at 14.8 GeV, E_img=3 GeV)
    X0 = {"ALPIDE_0":512,"ALPIDE_1":517,"ALPIDE_2":523,"ALPIDE_3":528,"ALPIDE_4":532} ### x center
    Y0 = {"ALPIDE_0":223,"ALPIDE_1":230,"ALPIDE_2":232,"ALPIDE_3":233,"ALPIDE_4":228} ### y center
    a  = 500            ### long radius
    b  = 27             ### short radius  
    t  = 2*(np.pi/180.) ### angle wrt the x axis
    c  = 300            ### NEW: Opening curvature. Smaller c = wider "wings". (Physically similar to the Rayleigh length or beta*)
    
    xmin = xrange[0]
    xmax = xrange[1]
    x_arr = np.linspace(xmin,xmax,Npoints)
    
    ### Precompute constants for the quadratic solution A*dy^2 + B*dy + C = 0, where dy = y - Y0
    S = math.sin(t)
    C = math.cos(t)
    K = (b/c)**2
    ### quadratic coeff A (constant for all x), derived from: (dy*C - dx*S)^2 = b^2 + K*(dx*C + dy*S)^2
    Aq = C**2 - K * S**2
    y_upper = []
    y_lower = []
    for x in x_arr:
        dx = x - X0[det]
        ### quadratic coeffs B and C (depend on x)
        Bq = -2 * dx * S * C * (1 + K)
        Cq = (dx**2) * (S**2 - K * C**2) - b**2
        ### discriminant
        delta = Bq**2 - 4 * Aq * Cq
        if delta >= 0:
            dy1 = (-Bq + math.sqrt(delta)) / (2 * Aq)
            dy2 = (-Bq - math.sqrt(delta)) / (2 * Aq)
            ### sort so we know which is top/bottom
            y_upper.append(Y0[det] + max(dy1, dy2))
            y_lower.append(Y0[det] + min(dy1, dy2))
        else:
            ### should not happen for a hyperbola that spans x, but handles cases where beam doesn't exist
            y_upper.append(Y0[det])
            y_lower.append(Y0[det])
    return (x_arr, np.array(y_upper)), (x_arr, np.array(y_lower))




########################################################
########################################################
########################################################
def plot_event(fname,title,tracks,color,showtrkcls=False,showwindow=True,showpipe=True,ismultiproc=False):
    # cfg = config.Config().map
    config.init_config("conf/config_beam_data_E320_prototype_tracker_Jun242026_noalignment.txt", False)
    cfg = config.Config().map
    config.show_config(cfg)
    
    ### turn interactive plotting off
    plt.ioff()
    matplotlib.use('Agg')
    ### define the plot
    fig = plt.figure(figsize=(15,15),frameon=False)
    plt.title(title, fontdict=None, loc='center', pad=None)
    plt.box(False)
    plt.axis('off')
    plt.subplots_adjust(wspace=0, hspace=-0.01)
    
    ## the views
    ax1 = fig.add_subplot(221, projection='3d', facecolor='none')
    ax2 = fig.add_subplot(222, projection='3d', facecolor='none')
    ax3 = fig.add_subplot(223, projection='3d', facecolor='none')
    ax4 = fig.add_subplot(224, projection='3d', facecolor='none')
    ax1.set_xlabel("x [mm]")
    ax1.set_ylabel("y [mm]")
    ax1.set_zlabel("z [mm]")
    ax2.set_xlabel("x [mm]")
    ax2.set_ylabel("y [mm]")
    ax2.set_zlabel("z [mm]")
    ax3.set_xlabel("x [mm]")
    ax3.set_ylabel("y [mm]")
    ax3.set_zlabel("z [mm]")
    ax4.set_xlabel("x [mm]")
    ax4.set_ylabel("y [mm]")
    ax4.set_zlabel("z [mm]")
    
    ### avoid ticks and lables for projections
    ax2.zaxis.set_label_position('none')
    ax2.zaxis.set_ticks_position('none')
    ax3.xaxis.set_label_position('none')
    ax3.xaxis.set_ticks_position('none')
    ax4.yaxis.set_label_position('none')
    ax4.yaxis.set_ticks_position('none')
        
    ### the chips
    L1verts = utils.getChips() ### TODO: add here the global offsets and rotations via apply_global_alignment_to_r if(not ismultiproc)
    ax1.add_collection3d(Poly3DCollection(L1verts, facecolors='green', linewidths=0.5, edgecolors='g', alpha=.20))
    ax2.add_collection3d(Poly3DCollection(L1verts, facecolors='green', linewidths=0.5, edgecolors='g', alpha=.20))
    ax3.add_collection3d(Poly3DCollection(L1verts, facecolors='green', linewidths=0.5, edgecolors='g', alpha=.20))
    ax4.add_collection3d(Poly3DCollection(L1verts, facecolors='green', linewidths=0.5, edgecolors='g', alpha=.20))
    ax1.set_box_aspect((1, 1, 1))
    ax2.set_box_aspect((1, 1, 1))
    ax3.set_box_aspect((1, 1, 1))
    ax4.set_box_aspect((1, 1, 1))
    
    ### the window
    if(showwindow):
        window = utils.getWindowRealSpace()
        ax1.add_collection3d(Poly3DCollection(window, facecolors='gray', linewidths=0.5, edgecolors='k', alpha=.20))
        ax2.add_collection3d(Poly3DCollection(window, facecolors='gray', linewidths=0.5, edgecolors='k', alpha=.20))
        ax3.add_collection3d(Poly3DCollection(window, facecolors='gray', linewidths=0.5, edgecolors='k', alpha=.20))
        ax4.add_collection3d(Poly3DCollection(window, facecolors='gray', linewidths=0.5, edgecolors='k', alpha=.20))

    ### then the track
    goodtrk = 0
    trkcol = 'r'
    linewidth = 0.1
    for track in tracks:
        
        goodtrk += 1
        
        ### Plot the points and the fitted line
        r0,rN,rW,rF,rD = utils.get_track_point_at_extremes(track,ismultiproc=False)
        xFrst=r0[0]
        yFrst=r0[1]
        zFrst=r0[2]
        xLast=rN[0]
        yLast=rN[1]
        zLast=rN[2]
        
        xw,yw,zw = utils.line(cfg["world"]["z"][0], track.params) ### window
        xd,yd,zd = utils.line(cfg["world"]["z"][1]*0.55, track.params) ### dump direction
        
        trkcol = color
        linewidth = 0.4
        
        # plot only the tracks clusters
        if(showtrkcls):
            clsx = []
            clsy = []
            clsz = []
            for det in cfg["detectors"]:
                cluster = track.trkcls[det]
                clsx.append( cluster.xTmm )
                clsy.append( cluster.yTmm )
                clsz.append( cluster.zTmm )
            
            ax1.scatter(clsx,clsy,clsz,s=0.92,c='r',marker='o')
            ax2.scatter(clsx,clsy,clsz,s=0.92,c='r',marker='o')
            ax3.scatter(clsx,clsy,clsz,s=0.92,c='r',marker='o')
            ax4.scatter(clsx,clsy,clsz,s=0.92,c='r',marker='o')

        ### plot the tracks lines in the detector volume only
        ax1.plot([xFrst, xLast], [yFrst, yLast], [zFrst, zLast], c=trkcol, linewidth=linewidth)
        ax2.plot([xFrst, xLast], [yFrst, yLast], [zFrst, zLast], c=trkcol, linewidth=linewidth)
        ax3.plot([xFrst, xLast], [yFrst, yLast], [zFrst, zLast], c=trkcol, linewidth=linewidth)
        ax4.plot([xFrst, xLast], [yFrst, yLast], [zFrst, zLast], c=trkcol, linewidth=linewidth)
        ### plot the extrapolated tracks lines to the window direction
        ax1.plot([xLast, xw], [yLast, yw], [zLast, zw], c=trkcol, linewidth=linewidth, linestyle='dashed')
        ax2.plot([xLast, xw], [yLast, yw], [zLast, zw], c=trkcol, linewidth=linewidth, linestyle='dashed')
        ax3.plot([xLast, xw], [yLast, yw], [zLast, zw], c=trkcol, linewidth=linewidth, linestyle='dashed')
        ax4.plot([xLast, xw], [yLast, yw], [zLast, zw], c=trkcol, linewidth=linewidth, linestyle='dashed')
        ### plot the extrapolated tracks lines to the dump direction
        ax1.plot([xd, xLast], [yd, yLast], [zd, zLast], c=trkcol, linewidth=linewidth, linestyle='dashed')
        ax2.plot([xd, xLast], [yd, yLast], [zd, zLast], c=trkcol, linewidth=linewidth, linestyle='dashed')
        ax3.plot([xd, xLast], [yd, yLast], [zd, zLast], c=trkcol, linewidth=linewidth, linestyle='dashed')
        ax4.plot([xd, xLast], [yd, yLast], [zd, zLast], c=trkcol, linewidth=linewidth, linestyle='dashed')
    
    ### add beampipe
    if(showpipe):
        us = np.linspace(0, 2.*np.pi, 100)
        zs = np.linspace(cfg["world"]["z"][0],cfg["world"]["z"][1], 100)
        us, zs = np.meshgrid(us,zs)
        Radius = cfg["Rpipe"]
        xs = Radius * np.cos(us)
        ys = Radius * np.sin(us)
        ys = ys-cfg["Rpipe"]+cfg["yWindowMin"]
        ax2.plot_surface(xs, ys, zs, color='b',alpha=0.3)
        ax3.plot_surface(xs, ys, zs, color='b',alpha=0.3)
    
    ## world limits
    ax1.set_xlim(cfg["world"]["x"])
    ax1.set_ylim(cfg["world"]["y"])
    ax1.set_zlim(cfg["world"]["z"])
    
    ax2.set_xlim(cfg["world"]["x"])
    ax2.set_ylim(cfg["world"]["y"])
    ax2.set_zlim(cfg["world"]["z"])
    
    ax3.set_xlim(cfg["world"]["x"])
    ax3.set_ylim(cfg["world"]["y"])
    ax3.set_zlim(cfg["world"]["z"])
    
    ax4.set_xlim(cfg["world"]["x"])
    ax4.set_ylim(cfg["world"]["y"])
    ax4.set_zlim(cfg["world"]["z"])

    ### change view of the 2nd plot: 270 is xz view, 0 is yz view, and -90 is xy view
    ax1.elev = 40
    ax1.azim = 230
    ### x-y view:
    ax2.elev = 90
    ax2.azim = 270
    ### y-z view:
    ax3.elev = 0
    ax3.azim = 0
    ### x-z view:
    ax4.elev = 0
    ax4.azim = 270

    ### finish
    plt.savefig(fname)
    plt.close(fig)


def plot_event_all(fname,title,tracks,flags,showtrkcls=False,showwindow=True,showpipe=True,ismultiproc=False):
    # cfg = config.Config().map
    config.init_config("conf/config_beam_data_E320_prototype_tracker_Jun242026_noalignment.txt", False)
    cfg = config.Config().map
    config.show_config(cfg)
    
    ### turn interactive plotting off
    plt.ioff()
    matplotlib.use('Agg')
    ### define the plot
    fig = plt.figure(figsize=(15,15),frameon=False)
    plt.title(title, fontdict=None, loc='center', pad=None)
    plt.box(False)
    plt.axis('off')
    plt.subplots_adjust(wspace=0, hspace=-0.01)
    
    ## the views
    ax1 = fig.add_subplot(221, projection='3d', facecolor='none')
    ax2 = fig.add_subplot(222, projection='3d', facecolor='none')
    ax3 = fig.add_subplot(223, projection='3d', facecolor='none')
    ax4 = fig.add_subplot(224, projection='3d', facecolor='none')
    ax1.set_xlabel("x [mm]")
    ax1.set_ylabel("y [mm]")
    ax1.set_zlabel("z [mm]")
    ax2.set_xlabel("x [mm]")
    ax2.set_ylabel("y [mm]")
    ax2.set_zlabel("z [mm]")
    ax3.set_xlabel("x [mm]")
    ax3.set_ylabel("y [mm]")
    ax3.set_zlabel("z [mm]")
    ax4.set_xlabel("x [mm]")
    ax4.set_ylabel("y [mm]")
    ax4.set_zlabel("z [mm]")
    
    ### avoid ticks and lables for projections
    ax2.zaxis.set_label_position('none')
    ax2.zaxis.set_ticks_position('none')
    ax3.xaxis.set_label_position('none')
    ax3.xaxis.set_ticks_position('none')
    ax4.yaxis.set_label_position('none')
    ax4.yaxis.set_ticks_position('none')
        
    ### the chips
    L1verts = utils.getChips() ### TODO: add here the global offsets and rotations via apply_global_alignment_to_r if(not ismultiproc)
    ax1.add_collection3d(Poly3DCollection(L1verts, facecolors='green', linewidths=0.5, edgecolors='g', alpha=.20))
    ax2.add_collection3d(Poly3DCollection(L1verts, facecolors='green', linewidths=0.5, edgecolors='g', alpha=.20))
    ax3.add_collection3d(Poly3DCollection(L1verts, facecolors='green', linewidths=0.5, edgecolors='g', alpha=.20))
    ax4.add_collection3d(Poly3DCollection(L1verts, facecolors='green', linewidths=0.5, edgecolors='g', alpha=.20))
    ax1.set_box_aspect((1, 1, 1))
    ax2.set_box_aspect((1, 1, 1))
    ax3.set_box_aspect((1, 1, 1))
    ax4.set_box_aspect((1, 1, 1))
    
    ### the window
    if(showwindow):
        window = utils.getWindowRealSpace()
        ax1.add_collection3d(Poly3DCollection(window, facecolors='gray', linewidths=0.5, edgecolors='k', alpha=.20))
        ax2.add_collection3d(Poly3DCollection(window, facecolors='gray', linewidths=0.5, edgecolors='k', alpha=.20))
        ax3.add_collection3d(Poly3DCollection(window, facecolors='gray', linewidths=0.5, edgecolors='k', alpha=.20))
        ax4.add_collection3d(Poly3DCollection(window, facecolors='gray', linewidths=0.5, edgecolors='k', alpha=.20))

    ### then the track
    goodtrk = 0
    trkcol = 'r'
    linewidth = 0.1
    for itrk,track in enumerate(tracks):
        
        goodtrk += 1
        
        ### Plot the points and the fitted line
        r0,rN,rW,rF,rD = utils.get_track_point_at_extremes(track,ismultiproc=False)
        xFrst=r0[0]
        yFrst=r0[1]
        zFrst=r0[2]
        xLast=rN[0]
        yLast=rN[1]
        zLast=rN[2]
        
        xw,yw,zw = utils.line(cfg["world"]["z"][0], track.params) ### window
        xd,yd,zd = utils.line(cfg["world"]["z"][1]*0.55, track.params) ### dump direction
        
        linewidth = 0.4
        trkcol = 'red'
        if(flags[itrk]==0):   trkcol = 'blue'
        elif(flags[itrk]==1): trkcol = 'red'
        elif(flags[itrk]==2): trkcol = 'orange'
        else:
            print(f"Problem with flag value {flags[itrk]}")
        
        
        # plot only the tracks clusters
        if(showtrkcls):
            clsx = []
            clsy = []
            clsz = []
            for det in cfg["detectors"]:
                cluster = track.trkcls[det]
                clsx.append( cluster.xTmm )
                clsy.append( cluster.yTmm )
                clsz.append( cluster.zTmm )
            
            ax1.scatter(clsx,clsy,clsz,s=0.92,c='r',marker='o')
            ax2.scatter(clsx,clsy,clsz,s=0.92,c='r',marker='o')
            ax3.scatter(clsx,clsy,clsz,s=0.92,c='r',marker='o')
            ax4.scatter(clsx,clsy,clsz,s=0.92,c='r',marker='o')

        ### plot the tracks lines in the detector volume only
        ax1.plot([xFrst, xLast], [yFrst, yLast], [zFrst, zLast], c=trkcol, linewidth=linewidth)
        ax2.plot([xFrst, xLast], [yFrst, yLast], [zFrst, zLast], c=trkcol, linewidth=linewidth)
        ax3.plot([xFrst, xLast], [yFrst, yLast], [zFrst, zLast], c=trkcol, linewidth=linewidth)
        ax4.plot([xFrst, xLast], [yFrst, yLast], [zFrst, zLast], c=trkcol, linewidth=linewidth)
        ### plot the extrapolated tracks lines to the window direction
        ax1.plot([xLast, xw], [yLast, yw], [zLast, zw], c=trkcol, linewidth=linewidth, linestyle='dashed')
        ax2.plot([xLast, xw], [yLast, yw], [zLast, zw], c=trkcol, linewidth=linewidth, linestyle='dashed')
        ax3.plot([xLast, xw], [yLast, yw], [zLast, zw], c=trkcol, linewidth=linewidth, linestyle='dashed')
        ax4.plot([xLast, xw], [yLast, yw], [zLast, zw], c=trkcol, linewidth=linewidth, linestyle='dashed')
        ### plot the extrapolated tracks lines to the dump direction
        ax1.plot([xd, xLast], [yd, yLast], [zd, zLast], c=trkcol, linewidth=linewidth, linestyle='dashed')
        ax2.plot([xd, xLast], [yd, yLast], [zd, zLast], c=trkcol, linewidth=linewidth, linestyle='dashed')
        ax3.plot([xd, xLast], [yd, yLast], [zd, zLast], c=trkcol, linewidth=linewidth, linestyle='dashed')
        ax4.plot([xd, xLast], [yd, yLast], [zd, zLast], c=trkcol, linewidth=linewidth, linestyle='dashed')
    
    ### add beampipe
    if(showpipe):
        us = np.linspace(0, 2.*np.pi, 100)
        zs = np.linspace(cfg["world"]["z"][0],cfg["world"]["z"][1], 100)
        us, zs = np.meshgrid(us,zs)
        Radius = cfg["Rpipe"]
        xs = Radius * np.cos(us)
        ys = Radius * np.sin(us)
        ys = ys-cfg["Rpipe"]+cfg["yWindowMin"]
        ax2.plot_surface(xs, ys, zs, color='b',alpha=0.3)
        ax3.plot_surface(xs, ys, zs, color='b',alpha=0.3)
    
    ## world limits
    ax1.set_xlim(cfg["world"]["x"])
    ax1.set_ylim(cfg["world"]["y"])
    ax1.set_zlim(cfg["world"]["z"])
    
    ax2.set_xlim(cfg["world"]["x"])
    ax2.set_ylim(cfg["world"]["y"])
    ax2.set_zlim(cfg["world"]["z"])
    
    ax3.set_xlim(cfg["world"]["x"])
    ax3.set_ylim(cfg["world"]["y"])
    ax3.set_zlim(cfg["world"]["z"])
    
    ax4.set_xlim(cfg["world"]["x"])
    ax4.set_ylim(cfg["world"]["y"])
    ax4.set_zlim(cfg["world"]["z"])

    ### change view of the 2nd plot: 270 is xz view, 0 is yz view, and -90 is xy view
    ax1.elev = 40
    ax1.azim = 230
    ### x-y view:
    ax2.elev = 90
    ax2.azim = 270
    ### y-z view:
    ax3.elev = 0
    ax3.azim = 0
    ### x-z view:
    ax4.elev = 0
    ax4.azim = 270

    ### finish
    plt.savefig(fname)
    plt.close(fig)


########################################################
########################################################
########################################################



if __name__ == "__main__":
    
    ###################################
    ### first bundle the files into one
    basepath = "data/e320_prototype_beam_Jun242026_noalignment/runs"
    runpath  = "run_000"
    fprfx    = "tree_Run"
    fsufx    = "_allplots.root"
    pklfiles = [] # tree_Run1281_alltrks
    for run in runs:
        pklfiles.append( f"{basepath}/{runpath}{run}/{fprfx}{run}_alltrks.pkl" )
    all_tracks = []
    for path in pklfiles:
        with open(path,'rb') as handle:
            data = pickle.load(handle)
            for ievt,pkl_event in enumerate(data):
                all_tracks.append(pkl_event)
    fpklname = "plots/e320_Jun232026_Jun242026_alltracks.pkl"
    fpkltrks = open(fpklname,'wb')
    pickle.dump(all_tracks,fpkltrks,protocol=pickle.HIGHEST_PROTOCOL) ### dump to pickle
    fpkltrks.close()
    
    
    ###########################
    ### now open it for reading
    with open(fpklname, "rb") as handle: data = pickle.load(handle)
    
    tflags = []
    tracks_all = []
    tracks_odd = []
    tracks_evn = []
    tracks_sht = []
    for trkevt in data:
        track = trkevt["track"]
        if(track.chi2ndof>3):           continue
        if(trkevt["trk_in_btrfly"]==0): continue
        tracks_all.append( track )
        if(trkevt["epics_shutter"]==1):
            tracks_odd.append( track )
            tflags.append( 2 )
        else:
            if(trkevt["epics_parity"]==0):
                tracks_evn.append( track )
                tflags.append( 0 )
            else:
                tracks_odd.append( track )
                tflags.append( 1 )
    plot_event("plots/tracks_3D_even.pdf",f"{len(tracks_evn)} selected tracks from EVEN shots",tracks_evn,'blue',showtrkcls=False,showwindow=True,showpipe=True,ismultiproc=False)
    plot_event("plots/tracks_3D_odd.pdf",f"{len(tracks_odd)} selected tracks from ODD shots",tracks_odd,'red',showtrkcls=False,showwindow=True,showpipe=True,ismultiproc=False)
    plot_event("plots/tracks_3D_shuttered.pdf",f"{len(tracks_sht)} selected tracks from shuttered shots",tracks_sht,'orange',showtrkcls=False,showwindow=True,showpipe=True,ismultiproc=False)
    plot_event_all("plots/tracks_3D_allgood.pdf",f"{len(tracks_all)} all selected tracks",tracks_all,tflags,showtrkcls=False,showwindow=True,showpipe=True,ismultiproc=False)
    print(f"N_even={len(tracks_evn)}, N_odd={len(tracks_odd)}, N_sht={len(tracks_sht)}")


    ######################
    ### now start plotting
    evn, odd = collect(data, require_btrfly=False, require_chi2dof3=False)
    plot_xy(evn, odd, "trk_xClsLyr0", "trk_yClsLyr0",
            suptitle=r"Tracks' clusters at 1st layer, $\chi^2/N_{\rm dof}<20$", outname="plots/layer0_xLoc_yLoc_chi2dof20.pdf",
            xrange=(0,1023), yrange=(0,511), equal_aspect=True)
    
    evn, odd = collect(data, require_btrfly=True, require_chi2dof3=False)
    plot_xy(evn, odd, "trk_xClsLyr0", "trk_yClsLyr0",
            suptitle=r"Tracks' clusters at 1st layer, $\chi^2/N_{\rm dof}<20$ in butterfly", outname="plots/layer0_xLoc_yLoc_chi2dof20_butterfly.pdf",
            xrange=(0,1023), yrange=(0,511), equal_aspect=True)
            
    evn, odd = collect(data, require_btrfly=True, require_chi2dof3=True)
    plot_xy(evn, odd, "trk_xClsLyr0", "trk_yClsLyr0",
            suptitle=r"Tracks' clusters at 1st layer, $\chi^2/N_{\rm dof}<3$ in butterfly", outname="plots/layer0_xLoc_yLoc_chi2dof3_butterfly.pdf",
            xrange=(0,1023), yrange=(0,511), equal_aspect=True)
            
    
    
    evn, odd = collect(data, require_btrfly=False, require_chi2dof3=False)
    plot_xy(evn, odd, "trk_xClsLyr4", "trk_yClsLyr4",
            suptitle=r"Tracks' clusters at 5th layer, $\chi^2/N_{\rm dof}<20$", outname="plots/layer4_xLoc_yLoc_chi2dof20.pdf",
            xrange=(0,1023), yrange=(0,511), equal_aspect=True)
    
    evn, odd = collect(data, require_btrfly=True, require_chi2dof3=False)
    plot_xy(evn, odd, "trk_xClsLyr4", "trk_yClsLyr4",
            suptitle=r"Tracks' clusters at 5th layer, $\chi^2/N_{\rm dof}<20$ in butterfly", outname="plots/layer4_xLoc_yLoc_chi2dof20_butterfly.pdf",
            xrange=(0,1023), yrange=(0,511), equal_aspect=True)
            
    evn, odd = collect(data, require_btrfly=True, require_chi2dof3=True)
    plot_xy(evn, odd, "trk_xClsLyr4", "trk_yClsLyr4",
            suptitle=r"Tracks' clusters at 5th layer, $\chi^2/N_{\rm dof}<3$ in butterfly", outname="plots/layer4_xLoc_yLoc_chi2dof3_butterfly.pdf",
            xrange=(0,1023), yrange=(0,511), equal_aspect=True)
    
    
    
    evn, odd = collect(data, require_btrfly=False, require_chi2dof3=False)
    plot_layer0_xy(evn, odd, r"Layer 0 occupancy, $\chi^2/N_{\rm dof}<20$", "plots/layer0_xy_chi2dof20.pdf")
    
    evn, odd = collect(data, require_btrfly=True, require_chi2dof3=False)
    plot_layer0_xy(evn, odd, r"Layer 0 occupancy, $\chi^2/N_{\rm dof}<20$", "plots/layer0_xy_btrfly_chi2dof20.pdf")

    # level 1: chi2/dof<20 (already applied when writing the pickle)
    evn, odd = collect(data, require_btrfly=False, require_chi2dof3=False)
    plot_grid(evn, odd, r"$\chi^2/N_{\rm dof}<20$", "plots/chi2dof_vs_features_chi2dof20.pdf")

    # level 2: butterfly tracks
    evn_b, odd_b = collect(data, require_btrfly=True, require_chi2dof3=False)
    plot_grid(evn_b, odd_b, r"Tracks in butterfly and $\chi^2/N_{\rm dof}<20$", "plots/chi2dof_vs_features_btrfly_chi2dof20.pdf")
    
    # level 2: butterfly tracks
    evn_b, odd_b = collect(data, require_btrfly=True, require_chi2dof3=True)
    plot_grid(evn_b, odd_b, r"Tracks in butterfly and $\chi^2/N_{\rm dof}<3$", "plots/chi2dof_vs_features_btrfly_chi2dof3.pdf")

    # plt.show()