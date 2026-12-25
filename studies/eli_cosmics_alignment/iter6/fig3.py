import os; LEGACY_ROOT = os.environ["WTRACKER_LEGACY_ROOT"]  # the folder of the old code (legacy_root in local.toml)
### kink of 3 neighbouring hits (20 mm apart) against y: data, and simulations with today's map and with the CAD boards. both simulations use their own best-fit free momentum spectrum and 5 um hit errors
from fitmat import *
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
OUT=LEGACY_ROOT + "/notes/eli_cosmics_pulls_chi2/figures_iter6/cad_boards_vs_kinks.png"
sel=[i for i in range(NT) if TY[i]<2 and n[i]==5]; e5=(.005,.005)
def spec(cf):
    for g in mix.G: g["C"]=np.stack([cf(i) for i in g["r"]])
    L=logL(e5,"const")[sel]; return em(L,nit=800)[0]
Lr=[boards.layers(i) for i in range(NT)]; R=18.4; CAD=[cov(i,l,R,R) for i,l in enumerate(Lr)]; OLD=list(C)
w1,w0=spec(lambda i:CAD[i]),spec(lambda i:OLD[i]); rng=np.random.default_rng(5)
def kinks(XYf):
    o=[]
    for i in sel:
        k=T[i]; st=k[:,hc["py"]]>=432; x,y=XYf(i)
        for j in (1,2,3):
            if not st[j-1:j+2].any(): o.append((TY[i],j,k[j,4],x[j-1]-2*x[j]+x[j+1],y[j-1]-2*y[j]+y[j+1]))
    o=np.array(o)
    for s in (0,1):
        for j in (1,2,3):
            m=(o[:,0]==s)&(o[:,1]==j); o[m,3:]-=np.median(o[m,3:],0)
    return o
def sim(CC,w):
    def f(i):
        V=rng.choice(TH,p=w)**2*CC[i]+np.eye(5)*.005**2; Lc=np.linalg.cholesky(V); return Lc@rng.normal(size=5),Lc@rng.normal(size=5)
    return f
D=kinks(lambda i:(T[i][:,3],T[i][:,4])); S1=np.concatenate([kinks(sim(CAD,w1)) for _ in range(8)]); S0=np.concatenate([kinks(sim(OLD,w0)) for _ in range(8)])
q=lambda a: 1e3*np.quantile(np.abs(a[:,3:]).ravel(),.68)
B,I,G_,GR="#257de0","#191919","#666666","#00916e"
plt.rcParams.update({"font.size":9,"axes.edgecolor":G_,"axes.labelcolor":G_,"xtick.color":G_,"ytick.color":G_,"text.color":I,"axes.spines.top":False,"axes.spines.right":False,"axes.linewidth":.7})
f,ax=plt.subplots(1,3,figsize=(13,4.1),dpi=170,gridspec_kw=dict(width_ratios=[.95,1,1]))
a=ax[0]; FR,CH_="#b9c98f","#191919"; h_=15.725
for zc,yc,s in ((0,27.4,0),(7.2,0,1),(20,27.4,0)):
    zb=zc if s==0 else zc-1.6
    for lo,hi in ((yc-35,yc-h_),(yc+h_,yc+35)): a.add_patch(plt.Rectangle((zb,lo),1.6,hi-lo,fc=FR,ec="#7d8f4e",lw=.5))
    a.plot([zc,zc],[yc-15,yc+15],color=B if s==0 else "#f47230",lw=3,solid_capstyle="butt")
a.annotate("",xy=(21.8,31),xytext=(-2,27),arrowprops=dict(arrowstyle="->",color=I,lw=1)); a.text(8.6,31.3,"track",fontsize=8.5)
a.text(19.4,18,"stave 0\nchips",color=B,fontsize=8.5,ha="right",va="center"); a.text(8.2,0,"stave 1\nchip",color="#c9520f",fontsize=8.5,va="center"); a.text(8.,24.5,"stave 1 board\n(1.6 mm FR-4)",fontsize=8.5,color="#5d6d33",va="center")
a.set_xlim(-3,23); a.set_ylim(-38,66); a.set_xlabel("z along the telescope [mm]"); a.set_ylabel("y, long side of the chips [mm]"); a.set_title("Geometry from the CAD (side view)",fontsize=9.5,loc="left")
for s,ed,bd,tt in ((0,[15.7,18,21,24,27,30,33,35,37,39,42.5],(15.725,35),"Stave-0 tracks"),(1,[-15,-12.5,-10,-7.6,-5,-2,1,4,7,11],(-7.6,11.675),"Stave-1 tracks")):
    a=ax[1+s]; a.axvspan(*bd,color=FR,alpha=.45,lw=0); c=[];v=[];er=[];m1=[];m0=[]
    for lo,hi in zip(ed[:-1],ed[1:]):
        g=lambda A_: A_[(A_[:,0]==s)&(A_[:,2]>=lo)&(A_[:,2]<hi)]
        d_=g(D); bs=[q(d_[rng.integers(0,len(d_),len(d_))]) for _ in range(200)]; c.append((lo+hi)/2); v.append(q(d_)); er.append(np.std(bs)); m1.append(q(g(S1))); m0.append(q(g(S0)))
    a.plot(c,m0,"--",color=G_,lw=1.6,label="simulation, today's material map"); a.plot(c,m1,"-",color=GR,lw=1.8,label="simulation, with the CAD boards"); a.errorbar(c,v,yerr=er,fmt="o",ms=5,color=B,lw=1.5,label="data")
    a.set_ylim(8,30); a.set_xlabel("y of the middle hit [mm]"); a.set_ylabel("kink containing 68% of the hits [µm]"); a.set_title(tt+" (green band: other stave's board)",fontsize=9.5,loc="left"); print(s,np.round(v,1),np.round(er,1),"cad",np.round(m1,1),"old",np.round(m0,1))
    if s==0: a.legend(frameon=False,fontsize=8.5,loc="upper right")
f.tight_layout(w_pad=1.6); f.savefig(OUT)
