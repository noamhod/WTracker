### 15 Dec: step 3 (per-chip tilts about x and y) of the 2.2 GeV round, for the note.
### (1) the constants of every iteration of step 3 (config comment log) and their errors (the Hesse errors of the check fit on the final reco,
###     plotruns_2200/log_tiltscheck.txt: one more iteration with the final constants, chi2/dof<3, all tracks, reference ALPIDE_4)
### (2) the same tracks (all tracks of the final reco, no chi2 cut) with the constants before step 3 (step 2, iteration 4) and after each of its
###     iterations: chi2/dof of the single- and cross-stave tracks, and the widths of the LOO residuals and pulls at chi2/dof<3
### (3) fig_step3_tilts: tilts per chip with errors, and the change per iteration
from step2_common import *
from types import SimpleNamespace as NS
import json
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams.update({"font.size":8,"font.family":"DejaVu Sans","axes.spines.top":False,"axes.spines.right":False,"axes.edgecolor":"#666666","xtick.color":"#666666","ytick.color":"#666666"})
INK,GR,B,O,LG="#191919","#666666","#257de0","#f47230","#e3e3e3"; OUT=P+"/notes/eli_cosmics_pulls_chi2/"
DET=[f"ALPIDE_{i}" for i in range(10)]; FREE=[d for d in DET if d!="ALPIDE_4"]
### (1) constants and errors
TX={k:np.array([S3[k][d].get("tiltx",0.) for d in DET])*1e3 for k in S3}; TY={k:np.array([S3[k][d].get("tilty",0.) for d in DET])*1e3 for k in S3}   ### mrad
log=open(S+"/plotruns_2200/log_tiltscheck.txt").read(); e=log[log.index("Errors:")+7:log.index("]",log.index("Errors:"))]
E=np.array([float(v) for v in e.replace("[","").split()])*1e3; EX=np.zeros(10); EY=np.zeros(10)
for i,d in enumerate(FREE): EX[int(d[7:])]=E[i]; EY[int(d[7:])]=E[9+i]
p=log[log.index("Parameters:")+11:log.index("]",log.index("Parameters:"))]; INC=np.array([float(v) for v in p.replace("[","").split()])*1e3
J={"tiltx":TX[4].tolist(),"tilty":TY[4].tolist(),"err_x":EX.tolist(),"err_y":EY.tolist(),"check_increment_max":float(np.abs(INC).max()),
   "check_increment_x":INC[:9].tolist(),"check_increment_y":INC[9:].tolist()}
print("final tilts [mrad] (error from the check fit), and z displacement at the chip ends [um]: tiltx x 14.95 mm, tilty x 6.9 mm")
for i,d in enumerate(DET): print(f"  {d}: tiltx {TX[4][i]:+.3f} +- {EX[i]:.3f}  ({TX[4][i]*14.95:+.0f} um)   tilty {TY[4][i]:+.3f} +- {EY[i]:.3f}  ({TY[4][i]*6.9:+.0f} um)")
J["step_max"]={}
for k in sorted(S3):
    prev=(np.zeros(10),np.zeros(10)) if k==0 else (TX[k-1],TY[k-1]); dx_,dy_=np.abs(TX[k]-prev[0]),np.abs(TY[k]-prev[1])
    J["step_max"][k]=[float(dx_.max()),DET[dx_.argmax()],float(dy_.max()),DET[dy_.argmax()]]
    print(f"iteration {k}: largest change tiltx {dx_.max():.3f} mrad ({DET[dx_.argmax()]}), tilty {dy_.max():.3f} mrad ({DET[dy_.argmax()]})")
print("check fit: largest increment %.3f mrad"%np.abs(INC).max())
### (2) the same tracks with the constants before and after each iteration of step 3
T=load(FIN["all"]); N=len(T); cr=np.array([len({stave(q) for q in t.detectors})==2 for t in T]); s0=np.array([stave(t.detectors[0]) for t in T])
w=lambda v:float((np.quantile(v,.84)-np.quantile(v,.16))/2)
KEYS=[("2",4)]+[("3",k) for k in sorted(S3)]; RES={}
if os.environ.get("FIGONLY"): KEYS=[]; RES=json.load(open(S+"/numbers_step3.json"))["tracks"]
for key in KEYS:
    set_constants(key); c2=np.zeros(N); H=[]
    for it,t in enumerate(T):
        ds=sorted(t.detectors,key=lambda q:cfg["rdetectors"][q][2]); c=[]
        for q in ds:
            kl=t.trkcls[q]; r=local_hit(kl,q); c.append(NS(det=q,xTnoGmm=r[0],yTnoGmm=r[1],zTnoGmm=r[2]))
        X=np.array([[q.xTnoGmm,q.yTnoGmm,q.zTnoGmm] for q in c]); o=np.argsort(X[:,2],kind="stable"); X=X[o]; c=[c[j] for j in o]; ds=[ds[j] for j in o]
        L=mle_fit.MSLayers(c); CC,M=weights(X,L); c2[it]=chi2dof(X,M); n=len(X)
        if key==FINAL and it<500: assert abs(c2[it]-t.chi2ndof)<2e-3*max(1,c2[it]),(it,c2[it],t.chi2ndof)
        rx,ry,vx,vy=mle_fit.loo_residuals(X[:,0],X[:,1],X[:,2],[SIG]*n,[SIG]*n,L,TH2); e=np.zeros(n,int); e[0]=e[-1]=1
        H.append(np.column_stack([np.full(n,it),e,rx,ry,rx/np.sqrt(SIG**2+vx),ry/np.sqrt(SIG**2+vy)]))
    H=np.vstack(H); ok=c2[H[:,0].astype(int)]<3; R={}
    for nm,m in (("stave 0",~cr&(s0==0)),("stave 1",~cr&(s0==1)),("single-stave",~cr),("cross-stave",cr)):
        hm=m[H[:,0].astype(int)]&ok
        R[nm]=dict(n=int(m.sum()),median=float(np.median(c2[m])),f3=float(np.mean(c2[m]>3)),f10=float(np.mean(c2[m]>10)),
                   middle=[w(H[hm&(H[:,1]==0),j])*(1e3 if j<4 else 1) for j in (2,3,4,5)],end=[w(H[hm&(H[:,1]==1),j])*(1e3 if j<4 else 1) for j in (2,3,4,5)])
    RES["%s|%d"%key]=R
    print(f"constants {key}: "+" | ".join(f"{nm} N={r['n']} median {r['median']:.3f} >3 {100*r['f3']:.1f}% >10 {100*r['f10']:.1f}% chi2<3 widths middle res {r['middle'][0]:.2f} {r['middle'][1]:.2f} pull {r['middle'][2]:.3f} {r['middle'][3]:.3f} end res {r['end'][0]:.2f} {r['end'][1]:.2f} pull {r['end'][2]:.3f} {r['end'][3]:.3f}" for nm,r in R.items()),flush=True)
J["tracks"]=RES; json.dump(J,open(S+"/numbers_step3.json","w"),indent=1)
set_constants(FINAL)
### (3) the figure
f,ax=plt.subplots(1,2,figsize=(7.2,2.6),gridspec_kw=dict(wspace=.62))
xs=np.arange(10)
for a,(nm,V,EE,lab,L_) in zip(ax,(("tiltx",TX,EX,"(a) tilt about x (tiltx)",14.95),("tilty",TY,EY,"(b) tilt about y (tilty)",6.9))):
    a.axhline(0,color=LG,lw=.8,zorder=0); a.axvline(4.5,color=LG,lw=.8,ls=(0,(3,2)),zorder=0)
    for k in range(4): a.plot(xs+.18*(k-3.5)/3.5*0+(-.27+.09*k),V[k],"o",ms=2.6,color=GR,alpha=.25+.15*k,mew=0,label="iterations 0-3" if k==3 else None)
    a.errorbar(xs+.12,V[4],yerr=EE,fmt="o",ms=4,color=B if nm=="tiltx" else O,ecolor=INK,elinewidth=.8,capsize=1.8,label="final (iteration 4), Hesse error")
    a.plot([4+.12],[0],"s",ms=5,mfc="white",mec=INK,mew=.9,label="ALPIDE_4: fixed (reference)")
    a.set_xticks(xs); a.set_xticklabels([str(i) for i in xs]); a.set_xlabel("chip (ALPIDE_k)",color=GR); a.set_ylabel(f"{nm} [mrad]",color=GR)
    a.set_title(lab,loc="left",fontsize=8.5,weight="bold",color=INK)
    s=a.secondary_yaxis("right",functions=(lambda v,L_=L_:v*L_,lambda v,L_=L_:v/L_)); s.set_ylabel(f"z shift at the chip {'ends' if nm=='tiltx' else 'edges'} [µm]",color=GR); s.tick_params(colors=GR)
    a.text(2,a.get_ylim()[1]*.97 if nm=="tilty" else a.get_ylim()[0]*.97,"stave 0",ha="center",va="top" if nm=="tilty" else "bottom",color=GR,fontsize=7)
    a.text(7,a.get_ylim()[1]*.97 if nm=="tilty" else a.get_ylim()[0]*.97,"stave 1",ha="center",va="top" if nm=="tilty" else "bottom",color=GR,fontsize=7)
h,l=ax[1].get_legend_handles_labels(); f.legend(h,l,frameon=False,fontsize=7,loc="lower center",ncol=3,bbox_to_anchor=(.5,-.17))
f.savefig(OUT+"fig_step3_tilts.pdf",bbox_inches="tight"); f.savefig("/private/tmp/claude-501/s/118996329043/scratchpad/n22/fig_step3_tilts.png",dpi=160,bbox_inches="tight"); print("written",OUT+"fig_step3_tilts.pdf")
