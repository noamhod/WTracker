import os; LEGACY_ROOT = os.environ["WTRACKER_LEGACY_ROOT"]  # the folder of the old code (legacy_root in local.toml)
### what a weak mode is: the same two straight tracks seen by chips that are displaced together. left: shear, right: stretch (hits stay on a line). displacements exaggerated
### 12 Dec: the bow panel is removed (not used by the fitter, removed from the note at the user's request)
import numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams.update({"font.size":8,"font.family":"DejaVu Sans"}); INK,GR,B,O,RED="#191919","#666666","#257de0","#f47230","#c2185b"
OUT=LEGACY_ROOT + "/notes/eli_cosmics_pulls_chi2/fig_weak_modes"
z=np.arange(5)*20.; zr=z-80.; T=((3.,-.085),(-5.4,.04)); fig,ax=plt.subplots(1,2,figsize=(4.9,2.95),gridspec_kw=dict(left=.015,right=.985,bottom=.2,top=.9,wspace=.05))
for a,(tt,dx,dz,txt,c) in zip(ax,(("(a) Shear: shift grows with z",-.045*zr,0*z,"all hits still on a line:\nthe tracks cannot see it",INK),("(b) Stretch: spacing changes",0*z,.22*zr,"all hits still on a line:\nthe tracks cannot see it",INK))):
    for i in range(5):
        a.plot([z[i]]*2,[-7,7],color="#c9c9c9",lw=3.2,solid_capstyle="butt",zorder=1); a.plot([z[i]+dz[i]]*2,np.array([-7,7])+dx[i],color=B if i<4 else GR,lw=3.2,solid_capstyle="butt",zorder=2)
    for x0,m in T:
        h=x0+m*z+dx; zz=z+dz; a.plot([-24,90],[x0+m*-24,x0+m*90],color=GR,lw=.9,ls=(0,(4,3)),zorder=3); k=np.polyfit(zz,h,1); e=np.array([zz[0]-6,90]); a.plot(e,np.polyval(k,e),color=O,lw=1.4,zorder=4); a.plot(zz,h,"o",color=INK,ms=4.6,mec="white",mew=.6,zorder=5)
    a.set_title(tt,loc="left",fontsize=8.5,weight="bold"); a.text(33,-14.6,txt,ha="center",va="center",fontsize=8,color=c); a.set_xlim(-26,93); a.set_ylim(-17,15.5); a.axis("off")
ax[0].text(80,8.2,"reference\nchip",ha="center",va="bottom",fontsize=7,color=GR); ax[0].annotate("",(16,-10.9),(-8,-10.9),arrowprops=dict(arrowstyle="-|>",lw=.8,color=GR,mutation_scale=7)); ax[0].text(18,-10.9,"z",color=GR,va="center")
from matplotlib.lines import Line2D
fig.legend(handles=[Line2D([],[],color="#c9c9c9",lw=3.2,label="chips where they are assumed"),Line2D([],[],color=B,lw=3.2,label="chips after the movement"),Line2D([],[],color=GR,lw=.9,ls=(0,(4,3)),label="track before"),Line2D([],[],color=O,lw=1.4,label="straight-line fit to the moved hits")],loc="lower center",ncol=2,frameon=False,fontsize=7.2,bbox_to_anchor=(.5,-.015),handlelength=2.)
fig.savefig(OUT+".pdf"); fig.savefig(OUT+".png",dpi=200)
