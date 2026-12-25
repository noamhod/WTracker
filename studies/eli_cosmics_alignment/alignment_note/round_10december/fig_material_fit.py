import os; LEGACY_ROOT = os.environ["WTRACKER_LEGACY_ROOT"]  # the folder of the old code (legacy_root in local.toml)
### how each layer of material enters the track fit: the layers, kick sizes and covariance come from tracker_lib/mle_fit.py
import sys,os,numpy as np
from types import SimpleNamespace as NS
P=LEGACY_ROOT; sys.path.insert(0,P); os.chdir(P)
OUT=P+"/notes/eli_cosmics_pulls_chi2/fig_material_fit.pdf"
from tracker_lib import config,utils,mle_fit
config.init_config("conf/config_cosmics_data_ELI-NP_Dec_2025_synced.txt",False); cfg=config.Config().map
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams.update({"font.size":8,"font.family":"DejaVu Sans","axes.spines.top":False,"axes.spines.right":False,"axes.edgecolor":"#666666","xtick.color":"#666666","ytick.color":"#666666"})
INK,GR,B0,OR,RED="#191919","#666666","#257de0","#f47230","#c2185b"
F=mle_fit.chip_frames()
def track(y,x=1.):
    return [NS(det=d,xTnoGmm=x,yTnoGmm=y,zTnoGmm=F[d]["z"]) for d in sorted((d for d in cfg["detectors"] if cfg["det2stvchp"][d][0]==0),key=lambda q:F[q]["z"])]
def summary(y,p):
    c=track(y); L=mle_fit.MSLayers(c); z=np.array([q.zTnoGmm for q in c]); Cx,Cy=mle_fit.scattering_structure(z,L)
    th2=np.exp(mle_fit.highland_log_theta_sq(p)); return z-z[0],L,np.sqrt(th2*np.diag(Cy))*1e3,np.sqrt(th2*L.w)*1e6
z,L,sA,kA=summary(25.,2400.); _,LB,sB,kB=summary(39.,2400.)
full=cfg["fit_material"]["full"]; th=lambda p: np.sqrt(np.exp(mle_fit.highland_log_theta_sq(p)))
sO=th(1100.)*np.sqrt(np.diag(mle_fit.build_covariance_matrix_structure(z)))*1e3
for n,l,k in (("A (y=25)",L,kA),("B (y=39)",LB,kB)):
    print(n,"total x/X0 %.4f"%l.xX0.sum())
    for i in np.argsort(l.z): print("   z %6.1f  x/X0 %.5f  kick %6.1f urad  %s"%(l.z[i],l.xX0[i],k[i],l.det[i]))
print("shift of the hits [um]: A",sA.round(1),"B",sB.round(1),"old map at 1.1 GeV",sO.round(1)); print("kick of one chip at 1.1 GeV, old map: %.0f urad"%(th(1100.)*1e6))
isair=np.array([d is None for d in L.det]); isb=(L.xX0>5*full)&~isair
fig,ax=plt.subplots(3,1,figsize=(6.9,6.0),sharex=True,gridspec_kw=dict(height_ratios=[1.75,1,1],hspace=.30,left=.095,right=.985,top=.955,bottom=.075))
### a: the path with its kinks (sizes and signs chosen for the drawing)
a=ax[0]; lay=sorted((l for l in zip(L.z,isb,isair) if not l[2]),key=lambda q:q[0])
bz=np.sort(L.z[isb]); kick={0.:-.004,bz[0]:.022,20.:.004,bz[1]:.018,40.:-.006,bz[2]:-.024,60.:.004,bz[3]:-.012}
zz=np.linspace(-6,84,900); y=lambda q: sum(v*np.clip(q-k,0,None) for k,v in kick.items())
for k in z: a.plot([k,k],[-.55,2.62],color=B0,lw=3,solid_capstyle="butt",zorder=2)
for k in L.z[isb]: a.axvspan(k-.8,k+.8,ymin=.03,ymax=.86,color="#f7c3a2",lw=0,zorder=1)
a.plot([-6,84],[0,0],color=GR,lw=1,ls=(0,(5,3)),zorder=3); a.plot(zz,y(zz),color=INK,lw=1.4,zorder=4)
h=np.array([.05,-.06,.07,-.05,.06]); a.errorbar(z,y(z)+h,yerr=.13,fmt="o",ms=5,color=INK,mec="white",mew=.7,lw=1.1,zorder=5)
k=bz[1]; i=80.; y0=y(k); s=sum(v for q,v in kick.items() if q<k); ln=lambda q: y0+s*(q-k)
a.plot([k,i+1.5],[ln(k),ln(i+1.5)],color=RED,lw=.9,ls=":",zorder=4); sh=kick[k]*(i-k)
a.plot([k,i+1.5],[ln(k),ln(k)+(s+kick[k])*(i+1.5-k)],color=RED,lw=.9,zorder=4)
a.annotate("",(i+1.2,ln(i)),(i+1.2,ln(i)+sh),arrowprops=dict(arrowstyle="<|-|>",lw=.9,color=RED,mutation_scale=7,shrinkA=0,shrinkB=0),zorder=6)
a.text(i+1.2,2.93,r"shift of hit $i$:  $\theta_k\,(z_i-z_k)$",color=RED,ha="center",va="center",fontsize=8)
a.annotate("",(i,-.40),(k,-.40),arrowprops=dict(arrowstyle="<|-|>",lw=.8,color=GR,mutation_scale=7,shrinkA=0,shrinkB=0),zorder=6); a.text((k+i)/2+3,-.40,r"lever arm  $z_i-z_k$",ha="center",va="center",fontsize=8,color=GR,bbox=dict(fc="white",ec="none",pad=1.5),zorder=7)
a.annotate(r"layer $k$: random kink $\theta_k$",(k,y0),(k+6.8,1.85),fontsize=8,color=RED,ha="center",arrowprops=dict(arrowstyle="-|>",lw=.8,color=RED,mutation_scale=7,shrinkB=3),zorder=8,bbox=dict(fc="white",ec="none",pad=1))
a.annotate("the line the fit reports:\nthe path before the first chip",(13.,0.),(10.,1.0),fontsize=7.5,color=GR,ha="center",arrowprops=dict(arrowstyle="-",lw=.6,color=GR),bbox=dict(fc="white",ec="none",pad=1),zorder=8)
a.text(0,2.82,"chips of stave 0",color="#1b5ba6",fontsize=7.8,ha="center"); a.text(bz[1],2.82,"boards of stave 1",color="#b5501c",fontsize=7.8,ha="center")
a.set_ylim(-.65,3.15); a.set_yticks([]); a.spines["left"].set_visible(False); a.set_title("(a) A muon of stave 0 (track A) and its kinks. Sideways scale exaggerated",loc="left",fontsize=8.5,weight="bold")
### b: rms kick of each layer
b=ax[1]; c=~isb&~isair
b.bar(L.z[c],kA[c],width=1.7,color=B0,label="chips (50 µm Si + 50 µm Kapton)"); b.bar(L.z[isb],kA[isb],width=1.7,color=OR,label="boards of the other stave (1.6 mm FR-4)")
for q,v in zip(L.z[~isair],kA[~isair]): b.text(q,v+14,"%.0f"%v,ha="center",fontsize=7.2,color=INK)
b.set_ylabel("rms kink [µrad]"); b.set_ylim(0,680); b.legend(frameon=False,fontsize=7.5,loc="upper right",ncol=2,bbox_to_anchor=(1.,1.06)); b.set_title("(b) Size of the kinks the fit expects, at 2.4 GeV",loc="left",fontsize=8.5,weight="bold")
### c: rms shift of each hit
d=ax[2]; d.plot(z,sA,"o-",color=OR,ms=5,lw=1.6); d.plot(z,sB,"s-",color=B0,ms=4.5,lw=1.6); d.plot(z,sO,"^--",color=GR,ms=4.5,lw=1.3)
d.text(58.8,sA[3]+1.5,"track A: crosses the\nother stave's boards",ha="right",fontsize=7.5,color="#b5501c"); d.text(81.2,sB[4]+1,"track B:\nmisses them",fontsize=7.5,color="#1b5ba6",va="center"); d.text(81.2,sO[4]-.5,"old map\n(1.1 GeV)",fontsize=7.5,color=GR,va="center")
d.axhline(5,color=INK,lw=.7,ls=":"); d.text(-5.6,5.9,"5 µm cluster error",fontsize=7.2,color=INK)
d.set_ylabel("rms shift [µm]"); d.set_xlabel("z [mm]"); d.set_xlim(-6,91); d.set_ylim(0,None); d.set_title("(c) Expected sideways shift of each hit from all the layers before it",loc="left",fontsize=8.5,weight="bold")
fig.savefig(OUT); fig.savefig(OUT.replace(".pdf",".png"),dpi=200); print(OUT)
