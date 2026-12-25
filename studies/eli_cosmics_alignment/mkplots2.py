### final figures: needs ht20_fit.pkl (from ana10 on the full HT20 set), ht500_mp9.npz, and the match pickle
import sys, pickle, numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from scipy import stats
RES="/private/tmp/claude-501/s/118996329043/scratchpad/res/"; OUT=sys.argv[1]
sys.argv=[sys.argv[0],RES+"ht500_mp9.npz"]
exec(open(RES+"ana6.py").read().split("def show(")[0])
F=pickle.load(open(RES+"ht20_fit.pkl","rb")); D20,D500,E,eff,best=F["D20"],F["D500"],F["E"],F["eff"],F["best"]
pmin,K,cx1,cx2,cy1,cy2=best; cc={0:(cx1,cx2),1:(cy1,cy2)}
def toyarr(K,pmin,c,base,nrep=3,seed=11):
    rng=np.random.default_rng(seed); n=len(base["Z"]); T={k:np.tile(v,(nrep,1)) for k,v in base.items()}
    p=sample_p(n*nrep,pmin,rng); th0=1e-3*K/p
    for ax,(E_,W_,V_) in enumerate((("EX","WX","VX"),("EY","WY","VY"))):
        sig=T[E_]*np.where(T[W_]==1,c[ax][0],c[ax][1]); kick=rng.normal(size=T["Z"].shape)*th0[:,None]; v=rng.normal(size=T["Z"].shape)*sig
        for j in range(5):
            for i in range(j): v[:,j]+=kick[:,i]*(T["Z"][:,j]-T["Z"][:,i])
        T[V_]=v
    return T
fs=lambda a:fitstats(a["VX"],a["VY"],a["EX"],a["EY"],a["Z"])
T=toyarr(K,pmin,cc,D20); oT=fs(T); cT=(oT[0][0]+oT[1][0])/6
acc=lambda c:eff[np.clip(np.searchsorted(E,c,side="right")-1,0,len(eff)-1)]
keep=np.random.default_rng(7).random(len(cT))<acc(cT); TK={k:v[keep] for k,v in T.items()}; oK=fs(TK)
o20=fs(D20); o500=fs(D500); oN=fs(toyarr(0,pmin,cc,D20))
c6=lambda o:(o[0][0]+o[1][0])/6
plt.rcParams.update({"font.size":11,"axes.labelsize":12,"legend.fontsize":8.5})
### fig: chi2/ndof, HT20 and HT500
fig,ax=plt.subplots(1,2,figsize=(11,4.3))
for a,(hi,nb,logy) in zip(ax,((4,40,False),(30,60,True))):
    bins=np.linspace(0,hi,nb+1); w=bins[1]-bins[0]; xc=0.5*(bins[1:]+bins[:-1])
    for o,toy,col,lab in ((o20,oT,"tab:blue","HT $20^4$/mp3"),(o500,oK,"k","HT $500^4$/mp9")):
        c=c6(o); N=len(c); h,_=np.histogram(c,bins); a.errorbar(xc,h,yerr=np.sqrt(h),fmt="o",ms=3.2,color=col,label=f"data {lab} ({N} trk)")
        ht,_=np.histogram(c6(toy),bins); a.step(xc,ht*N/len(c6(toy)),where="mid",color=col,lw=1.2,alpha=0.8,label=f"toy {lab}"+(" (x HT500 acceptance)" if "500" in lab else ""))
        g=np.linspace(1e-3,hi,400); a.plot(g,N*w*6*stats.chi2.pdf(6*g,6),":",color=col,lw=1.4)
    hn,_=np.histogram(c6(oN),bins); a.step(xc,hn*len(c6(o500))/len(c6(oN)),where="mid",color="tab:orange",lw=1.4,label="toy, resolution only (no MS), HT500 norm.")
    a.plot([],[],":",color="0.3",label=r"$\chi^2_6/6$ with the assigned errors")
    a.set_xlabel(r"$\chi^2/N_{\rm dof}$ ($N_{\rm dof}=6$)"); a.set_ylabel(f"tracks / {w:.2g}")
    if(logy): a.set_yscale("log"); a.set_ylim(0.5,None)
ax[0].legend(loc="upper right"); fig.tight_layout(); fig.savefig(OUT+"/fig_chi2_ht20_ht500.pdf"); plt.close(fig)
### fig: quantile ratios
Q=np.array([0.05,0.10,0.25,0.5,0.75,0.9,0.95,0.99]); qr=lambda c,k:np.quantile(c/k,Q)/(stats.chi2.ppf(Q,k)/k)
fig,ax=plt.subplots(1,2,figsize=(11,4.3),sharey=True)
for a,(o,toy,tit) in zip(ax,((o20,oT,"HT $20^4$/mp3 (unsculpted)"),(o500,oK,"HT $500^4$/mp9"))):
    for oo,ls,mk in ((o,"-","o"),(toy,"--",None)):
        cx,cy=oo[0][0],oo[1][0]; lx=cy<=np.percentile(cy,25); ly=cx<=np.percentile(cx,25)
        a.plot(Q,qr(cx+cy,6),ls,marker=mk,color="k",label=r"$\chi^2$ (6 dof)" if mk else None)
        a.plot(Q,qr(cx[lx],3),ls,marker="^" if mk else None,color="tab:blue",label=r"$\chi^2_x$ | $\chi^2_y$ lowest 25%" if mk else None)
        a.plot(Q,qr(cy[ly],3),ls,marker="v" if mk else None,color="tab:green",label=r"$\chi^2_y$ | $\chi^2_x$ lowest 25%" if mk else None)
    a.plot([],[],"--",color="0.3",label="toy (dashed)"); a.axhline(1,color="0.6",lw=0.8); a.set_yscale("log"); a.set_title(tit); a.set_xlabel("quantile")
    a.set_yticks([0.5,0.7,1,2,5,10,30,100]); a.set_yticklabels(["0.5","0.7","1","2","5","10","30","100"])
ax[0].set_ylabel("observed / expected quantile"); ax[0].legend(loc="upper left"); fig.tight_layout(); fig.savefig(OUT+"/fig_qratio_ht20_ht500.pdf"); plt.close(fig)
### fig: acceptance + residuals
M=pickle.load(open(sys.argv[2],"rb")) if len(sys.argv)>2 else None
fig,ax=plt.subplots(1,2,figsize=(11,4.2))
xc=np.sqrt(np.maximum(E[:-1],0.03)*np.minimum(E[1:],400)); craw,found=F["craw"],F["found"]
n=np.array([((craw>=a)&(craw<b)).sum() for a,b in zip(E[:-1],E[1:])]); ok=n>=20
ax[0].errorbar(xc[ok],eff[ok],yerr=np.sqrt(eff[ok]*(1-eff[ok])/n[ok]),fmt="o-",color="k",ms=4,label="single-stave 5-hit tracks")
ax[0].set_xscale("log"); ax[0].set_xlabel(r"$\chi^2/N_{\rm dof}$ of the HT $20^4$/mp3 track (unaligned)"); ax[0].set_ylabel("fraction also found by HT $500^4$/mp9"); ax[0].set_ylim(0,1); ax[0].grid(alpha=0.3); ax[0].legend()
bins=np.linspace(-60,60,121)
def bres(a):   ### biased x and y residuals in um
    out=[]
    for V_,E_ in (("VX","EX"),("VY","EY")):
        W=1/a[E_]**2; Z=a["Z"]; S=W.sum(1); Sz=(W*Z).sum(1); Szz=(W*Z*Z).sum(1); D=S*Szz-Sz**2
        b=(S*(W*Z*a[V_]).sum(1)-Sz*(W*a[V_]).sum(1))/D; aa=((W*a[V_]).sum(1)-b*Sz)/S; out.append(1e3*(a[V_]-aa[:,None]-b[:,None]*Z).ravel())
    return np.concatenate(out)
for a_,lab,col in ((D20,"HT $20^4$/mp3","tab:blue"),(D500,"HT $500^4$/mp9","k")):
    r=bres(a_); ax[1].hist(r,bins,histtype="step",lw=1.5,color=col,density=True,label=f"{lab}: robust $\\sigma$ = {rs(r):.1f} $\\mu$m, rms(|r|<60) = {np.std(r[np.abs(r)<60]):.1f} $\\mu$m")
ax[1].set_yscale("log"); ax[1].set_xlabel(r"biased residual $x$ and $y$, all planes [$\mu$m]"); ax[1].set_ylabel("normalised"); ax[1].legend(fontsize=8)
fig.tight_layout(); fig.savefig(OUT+"/fig_ht_acceptance_residuals.pdf"); plt.close(fig)
### fig: per-position unbiased pull widths
fig,ax=plt.subplots(1,2,figsize=(11,4.1),sharey=True); pos=np.arange(1,6)
for k,(a,lab) in enumerate(zip(ax,"xy")):
    for o,ls,col,nm in ((o20,"-o","tab:blue","HT20 data"),(oT,"--","tab:blue","HT20 toy"),(o500,"-s","k","HT500 data"),(oK,"--","k","HT500 toy (x acceptance)"),(oN,":","tab:orange","toy, no MS")):
        a.plot(pos,[rs(o[k][1][:,j]) for j in range(5)],ls,color=col,label=nm)
    a.axhline(1,color="0.6",lw=0.8); a.set_xticks(pos); a.set_xlabel("plane position along the track (z order)"); a.set_title(f"unbiased pull width, {lab}")
ax[0].set_ylabel("robust width (1.4826 MAD)"); ax[0].set_ylim(0.5,3.1); ax[0].legend(fontsize=8.5,ncol=2,loc="upper center"); fig.tight_layout(); fig.savefig(OUT+"/fig_pull_position.pdf"); plt.close(fig)
print("toy acc",keep.mean(),"| best",best)
for nm,o in (("HT20",o20),("HT20toy",oT),("HT500",o500),("HT500toy",oK),("noMS",oN)):
    c=c6(o); print(f"{nm:9s} N={len(c)} median {np.median(c):.3f} mean {c.mean():.2f} >3 {np.mean(c>3):.3f}")
