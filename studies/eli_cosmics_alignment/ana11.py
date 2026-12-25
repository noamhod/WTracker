### re-analysis with the reco's fit model after the chi2 fix: per projection V = diag(e^2) + theta2*C(z), theta2 FIXED,
### generalised least squares, chi2 = r^T V^-1 r, corrected pull r_i/sqrt(Cov(r)_ii) (= leave-one-out pull when theta2=0).
### lenses: theta2 of the old reco (100 GeV), of the new reco (bare 50um Si at 1.1 GeV), and the data-implied one (K=1.87 at 1.1 GeV)
### args: ht500.npz ht20.npz match.pkl OUTDIR
import sys, pickle, numpy as np
from scipy import stats, optimize
RES="/private/tmp/claude-501/s/118996329043/scratchpad/res/"
f500,f20,fmatch,OUT=sys.argv[1:5]
sys.argv=[sys.argv[0],f500,f20,fmatch,"0.15"]
exec(open(RES+"ana10.py").read().split("rng=np.random.default_rng(5); bs=[]")[0])
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
rng=np.random.default_rng(3)
### ---------------- helpers
def hsm(x):
    x=np.sort(x)
    while len(x)>3:
        m=(len(x)+1)//2; w=x[m-1:]-x[:len(x)-m+1]; i=int(np.argmin(w)); x=x[i:i+m]
    if(len(x)==3): return x[:2].mean() if (x[1]-x[0])<(x[2]-x[1]) else x[1:].mean()
    return x.mean()
def gfit(c2,k,qcut=0.75):
    C=np.percentile(c2,100*qcut); x=c2[c2<C]
    def nll(p): a,th=np.exp(p); return -(stats.gamma.logpdf(x,a,scale=th).sum()-len(x)*stats.gamma.logcdf(C,a,scale=th))
    a,th=np.exp(optimize.minimize(nll,[np.log(k/2),np.log(2.)],method="Nelder-Mead").x); return 2*a
def Cgeom(Zs):
    n=Zs.shape[1]; Cm=np.zeros((len(Zs),n,n))
    for k in range(n):
        v=(Zs-Zs[:,[k]])*(np.arange(n)>k); Cm+=v[:,:,None]*v[:,None,:]
    return Cm
def gls(Y,Er,Zs,th2):
    n=Zs.shape[1]
    V=Er[:,:,None]**2*np.eye(n)[None]+np.asarray(th2,dtype=float).reshape(-1,1,1)*Cgeom(Zs)
    X=np.stack([np.ones_like(Zs),Zs],-1); Vi=np.linalg.inv(V); Fi=np.linalg.inv(np.einsum('nji,njk,nkl->nil',X,Vi,X))
    par=np.einsum('nij,nkj,nkl,nl->ni',Fi,X,Vi,Y); r=Y-np.einsum('nij,nj->ni',X,par)
    chi2=np.einsum('ni,nij,nj->n',r,Vi,r); Cr=V-np.einsum('nij,njk,nlk->nil',X,Fi,X); sr=np.sqrt(np.einsum('nii->ni',Cr))
    return chi2, r/sr, r/Er, r, sr/Er
def lens(a,th2):
    cx,px,bx,rx,ex=gls(a["VX"],a["EX"],a["Z"],th2); cy,py,by,ry,ey=gls(a["VY"],a["EY"],a["Z"],th2)
    return dict(cx=cx,cy=cy,px=px,py=py,bx=bx,by=by,rx=rx,ry=ry,ex=ex,ey=ey)
def row(o,nb=20):
    c=o["cx"]+o["cy"]; r=c/6; kb=[gfit(c[i],6) for i in (rng.integers(0,len(c),len(c)) for _ in range(nb))]
    return dict(N=len(r),mpv=hsm(r),med=np.median(r),mean=r.mean(),f3=np.mean(r>3),keff=gfit(c,6),dkeff=np.std(kb),
                sp=stats.spearmanr(o["cx"],o["cy"])[0],pw=(rs(o["px"].ravel()),rs(o["py"].ravel())),bw=(rs(o["bx"].ravel()),rs(o["by"].ravel())),
                ebw=(np.mean(o["ex"]),np.mean(o["ey"])),resw=(1e3*rs(o["rx"].ravel()),1e3*rs(o["ry"].ravel())),
                ppx=[rs(o["px"][:,j]) for j in range(5)],ppy=[rs(o["py"][:,j]) for j in range(5)])
def show(nm,s):
    print(f"  {nm:44s} N={s['N']:5d} MPV {s['mpv']:.2f} med {s['med']:.2f} mean {s['mean']:.2f} >3 {s['f3']:.3f} keff {s['keff']:.2f}+-{s['dkeff']:.2f} sp {s['sp']:.2f} | "
          f"pull x/y {s['pw'][0]:.2f}/{s['pw'][1]:.2f} biased {s['bw'][0]:.2f}/{s['bw'][1]:.2f} (exp {s['ebw'][0]:.2f}/{s['ebw'][1]:.2f}) res {s['resw'][0]:.1f}/{s['resw'][1]:.1f}um | "
          f"plane x "+" ".join(f"{v:.2f}" for v in s["ppx"])+" y "+" ".join(f"{v:.2f}" for v in s["ppy"]),flush=True)
xX0=0.05/93.7; KSI=13.6*np.sqrt(xX0)*(1+0.038*np.log(xX0))
th2_of=lambda K,p:(1e-3*K/p)**2
L_OLD,L_NEW,L_DAT=th2_of(KSI,100.),th2_of(KSI,1.1),th2_of(1.87,1.1)
print(f"Highland K for 50um Si = {KSI:.3f} mrad GeV; theta0: old {1e3*np.sqrt(L_OLD):.4f}  new {1e3*np.sqrt(L_NEW):.3f}  data-implied {1e3*np.sqrt(L_DAT):.2f} mrad")
### ---------------- samples
tcl=list(d["trkcols"]); T5=[(s,h[np.argsort(h[:,hc["z"]])]) for s,h in tracks if len(h)==5]
mk=lambda trs:{k:np.array([h[:,hc[c]] for _,h in trs]) for k,c in (("VX","x"),("VY","y"),("Z","z"),("EX","ex"),("EY","ey"),("WX","ny"),("WY","nx"))}
U500=mk(T5); stored500=np.array([d["trks"][int(h[0,0]),tcl.index("chi2ndof")] for _,h in T5])
A500={"VX":np.array(VX),"VY":np.array(VY),"Z":Z,"EX":EX,"EY":EY,"WX":WX,"WY":WY}
U20=mk([(s,h[np.argsort(h[:,hc["z"]])]) for s,h in T20])
print(f"\nHT500 single-stave 5-hit {len(T5)}; HT20 {len(T20)} (of which found by HT500: {found.sum()})")
### ---------------- stored chi2 of the new reco vs the offline new-lens chi2
oU=lens(U500,L_NEW); c_off=(oU["cx"]+oU["cy"])/6; rel=stored500/c_off-1
print(f"stored chi2ndof (new reco) / offline (bare Si @1.1 GeV): median {np.median(rel):+.2e}, 99% |dev| {np.percentile(np.abs(rel),99):.2e}, max {np.abs(rel).max():.2e}")
oU0=lens(U500,L_OLD); c_old=(oU0["cx"]+oU0["cy"])/6
print(f"new-lens / old-lens chi2 per track: median {np.median(c_off/c_old):.3f}, 5-95% {np.percentile(c_off/c_old,5):.3f}-{np.percentile(c_off/c_old,95):.3f}")
### ---------------- Table 1 (HT500) and the lenses
R={}
print("\nTable 1, HT500 single-stave 5-hit:")
for nm,a,th in (("unaligned, old (100 GeV)",U500,L_OLD),("unaligned, new (bare Si 1.1 GeV)",U500,L_NEW),("aligned, old",A500,L_OLD),("aligned, new",A500,L_NEW),
                ("aligned, data-implied theta2",A500,L_DAT)):
    R[("500",nm)]=row(lens(a,th)); show(nm,R[("500",nm)])
cs=stored500*6; o_st=dict(cx=cs/2,cy=cs/2,px=oU["px"],py=oU["py"],bx=oU["bx"],by=oU["by"],rx=oU["rx"],ry=oU["ry"],ex=oU["ex"],ey=oU["ey"])
s=row(o_st); print(f"  {'stored chi2ndof (new reco)':44s} MPV {s['mpv']:.2f} med {s['med']:.2f} mean {s['mean']:.2f} >3 {s['f3']:.3f} keff {s['keff']:.2f}+-{s['dkeff']:.2f}")
print("\nHT20 single-stave 5-hit:")
for nm,a,th in (("unaligned, new",U20,L_NEW),("aligned, old",D20,L_OLD),("aligned, new",D20,L_NEW),("aligned, data-implied theta2",D20,L_DAT)):
    R[("20",nm)]=row(lens(a,th)); show(nm,R[("20",nm)])
print("\nHT20 tracks also found by HT500 / not found (unaligned, new):")
for nm,m in (("found",found),("not found",~found)):
    show(nm,row(lens({k:v[m] for k,v in U20.items()},L_NEW)))
### ---------------- cancellation: corrected pull width split by the other projection's chi2 quartile (HT500 aligned, new)
o=lens(A500,L_NEW)
for ax,(pp,oc) in enumerate(((o["px"],o["cy"]),(o["py"],o["cx"]))):
    qs=np.percentile(oc,[25,50,75]); g=np.digitize(oc,qs)
    print(f"HT500 aligned new: corrected {'xy'[ax]}-pull width by quartile of chi2_{'yx'[ax]}: "+" ".join(f"Q{j+1} {rs(pp[g==j].ravel()):.2f}" for j in range(4))+f" | all {rs(pp.ravel()):.2f}")
### ---------------- model-independent bound and per-width clean widths (HT20 aligned, old lens = assigned errors only)
o=lens(D20,L_OLD); Qb=np.array([0.10,0.25,0.50,0.75])
def qrat(c,k): return np.quantile(c/k,Qb)/(stats.chi2.ppf(Qb,k)/k)
for ax,(cc_,oc) in enumerate(((o["cx"],o["cy"]),(o["cy"],o["cx"]))):
    lo=oc<=np.percentile(oc,25); q=qrat(cc_[lo],3)
    bq=np.array([qrat(cc_[lo][i],3) for i in (rng.integers(0,lo.sum(),lo.sum()) for _ in range(200))])
    j=np.argmin(q); print(f"bound {'xy'[ax]}: ratios "+" ".join(f"{a:.2f}" for a in q)+f" -> min {q[j]:.2f}+-{bq[:,j].std():.2f} at q{int(100*Qb[j])} -> c<={np.sqrt(q[j]):.2f}")
for ax,(pp,W_,oc) in enumerate(((o["px"],D20["WX"],o["cy"]),(o["py"],D20["WY"],o["cx"]))):
    lo=(oc<=np.percentile(oc,25))[:,None]
    print(f"clean-subsample corrected {'xy'[ax]}-pull width (assigned errors, no MS): w=1 {rs(pp[(W_==1)&lo]):.2f} (n={((W_==1)&lo).sum()}), w>=2 {rs(pp[(W_>=2)&lo]):.2f} (n={((W_>=2)&lo).sum()});"
          f" all tracks: w=1 {rs(pp[W_==1]):.2f}, w>=2 {rs(pp[W_>=2]):.2f}; fraction w=1 {np.mean(W_==1):.2f}")
### the same clean-subsample view on HT500 (sculpted), assigned errors only, with k_eff of the 3-dof chi2
o5=lens(A500,L_OLD)
for ax,(cc_,oc) in enumerate(((o5["cx"],o5["cy"]),(o5["cy"],o5["cx"]))):
    lo=oc<=np.percentile(oc,25); print(f"HT500 aligned clean {'xy'[ax]}: ratios "+" ".join(f"{a:.2f}" for a in qrat(cc_[lo],3))+f" k_eff(3 dof) {gfit(cc_[lo],3):.2f}")
### track slopes (for the dz discussion)
sl=lambda V_:np.abs(((D20["Z"]-D20["Z"].mean(1,keepdims=True))*(V_-V_.mean(1,keepdims=True))).sum(1)/((D20["Z"]-D20["Z"].mean(1,keepdims=True))**2).sum(1))
for nm,V_ in (("x",D20["VX"]),("y",D20["VY"])): print(f"|slope {nm}| HT20: median {np.median(sl(V_)):.3f} 90% {np.percentile(sl(V_),90):.3f} 99% {np.percentile(sl(V_),99):.3f}")
### ---------------- toy (best parameters of the HT20 fit, not refitted) seen through the lenses
F=pickle.load(open(RES+"ht20_fit.pkl","rb")); pmin,K,cx1,cx2,cy1,cy2=F["best"]; cc={0:(cx1,cx2),1:(cy1,cy2)}
def toyarr(K,pmin,c,base,nrep=3,seed=11):
    rg=np.random.default_rng(seed); n=len(base["Z"]); T={k:np.tile(v,(nrep,1)) for k,v in base.items()}
    p=sample_p(n*nrep,pmin,rg); th0=1e-3*K/p
    for ax,(E_,W_,V_) in enumerate((("EX","WX","VX"),("EY","WY","VY"))):
        sig=T[E_]*np.where(T[W_]==1,c[ax][0],c[ax][1]); kick=rg.normal(size=T["Z"].shape)*th0[:,None]; v=rg.normal(size=T["Z"].shape)*sig
        for j in range(5):
            for i in range(j): v[:,j]+=kick[:,i]*(T["Z"][:,j]-T["Z"][:,i])
        T[V_]=v
    return T
print(f"\ntoy parameters (HT20 fit, unchanged): pmin {pmin} K {K:.2f} c {cx1:.2f} {cx2:.2f} {cy1:.2f} {cy2:.2f}")
TT=toyarr(K,pmin,cc,D20); oT0=lens(TT,L_OLD); ct=(oT0["cx"]+oT0["cy"])/6
keep=np.random.default_rng(7).random(len(ct))<acc(ct); TK={k:v[keep] for k,v in TT.items()}; TN=toyarr(0,pmin,cc,D20)
print(f"closure acceptance toy {keep.mean():.3f} data {found.mean():.3f}")
for nm,a,th in (("toy HT20, new",TT,L_NEW),("toy x acc (HT500), new",TK,L_NEW),("toy no MS, new",TN,L_NEW),("toy HT20, data-implied",TT,L_DAT)):
    R[("toy",nm)]=row(lens(a,th),nb=5); show(nm,R[("toy",nm)])
Qc=np.array([0.10,0.25,0.50,0.75,0.90]); qr6=lambda o_:np.quantile((o_["cx"]+o_["cy"])/6,Qc)/(stats.chi2.ppf(Qc,6)/6)
print("closure quantile ratios (new fit), q10..q90: predicted "+" ".join(f"{v:.2f}" for v in qr6(lens(TK,L_NEW)))+" | measured "+" ".join(f"{v:.2f}" for v in qr6(lens(A500,L_NEW))))
### ---------------- acceptance vs the new-lens chi2 (unaligned, what the seeder saw)
oA=lens(U20,L_NEW); cA=(oA["cx"]+oA["cy"])/6
EA=np.array([0,0.25,0.5,1,2,3,5,10,30,1e9]); print("acceptance vs new-lens chi2/ndof (unaligned): "+" ".join(f"[{a:g},{b:g}) {found[(cA>=a)&(cA<b)].mean():.2f}+-{np.sqrt(found[(cA>=a)&(cA<b)].mean()*(1-found[(cA>=a)&(cA<b)].mean())/max(((cA>=a)&(cA<b)).sum(),1)):.2f} (n={((cA>=a)&(cA<b)).sum()})" for a,b in zip(EA[:-1],EA[1:])))
### ---------------- figures
plt.rcParams.update({"font.size":11,"axes.labelsize":12,"legend.fontsize":8.5})
c6=lambda o:(o["cx"]+o["cy"])/6
o500u=lens(U500,L_NEW); o20=lens(D20,L_NEW); o500=lens(A500,L_NEW); oT=lens(TT,L_NEW); oK=lens(TK,L_NEW); oN=lens(TN,L_NEW)
### fig 1: biased vs corrected pulls (HT500 unaligned, new)
fig,ax=plt.subplots(1,2,figsize=(11,4.0)); bins=np.linspace(-5,5,81); g=np.linspace(-5,5,300)
for k,(a,lab) in enumerate(zip(ax,"xy")):
    b=o500u["b"+lab].ravel(); u=o500u["p"+lab].ravel()
    a.hist(b,bins,histtype="step",color="tab:red",lw=1.5,label=f"biased $r/\\sigma$: width {rs(b):.2f}")
    a.hist(u,bins,histtype="step",color="k",lw=1.5,label=f"corrected $r/\\sqrt{{{{\\rm Cov}}(r)}}$: width {rs(u):.2f}")
    a.plot(g,len(u)*(bins[1]-bins[0])*stats.norm.pdf(g),"b:",label="unit Gaussian")
    a.set_xlabel(f"pull in {lab}"); a.set_title(f"expected width of $r/\\sigma$ (fit model): {np.mean(o500u['e'+lab]):.2f}"); a.legend(fontsize=8.5)
fig.tight_layout(); fig.savefig(OUT+"/fig_pulls_biased_unbiased.pdf"); plt.close(fig)
### fig 2: acceptance + residuals
fig,ax=plt.subplots(1,2,figsize=(11,4.2)); EB=np.r_[0,np.logspace(-1.3,2.5,25)]; EB[-1]=1e9
xc=np.sqrt(np.maximum(EB[:-1],0.03)*np.minimum(EB[1:],400)); n=np.array([((cA>=a)&(cA<b)).sum() for a,b in zip(EB[:-1],EB[1:])])
ef=np.array([found[(cA>=a)&(cA<b)].mean() if m_>0 else 0 for a,b,m_ in zip(EB[:-1],EB[1:],n)]); ok=n>=20
ax[0].errorbar(xc[ok],ef[ok],yerr=np.sqrt(ef[ok]*(1-ef[ok])/n[ok]),fmt="o-",color="k",ms=4,label="single-stave 5-hit tracks")
ax[0].set_xscale("log"); ax[0].set_xlabel(r"$\chi^2/N_{\rm dof}$ of the HT $20^4$/mp3 track (unaligned)"); ax[0].set_ylabel("fraction also found by HT $500^4$/mp9"); ax[0].set_ylim(0,1); ax[0].grid(alpha=0.3); ax[0].legend()
rb=np.linspace(-60,60,121)
for o_,lab,col in ((o20,"HT $20^4$/mp3","tab:blue"),(o500,"HT $500^4$/mp9","k")):
    r=1e3*np.concatenate([o_["rx"].ravel(),o_["ry"].ravel()])
    ax[1].hist(r,rb,histtype="step",lw=1.5,color=col,density=True,label=f"{lab}: robust $\\sigma$ = {rs(r):.1f} $\\mu$m, rms(|r|<60) = {np.std(r[np.abs(r)<60]):.1f} $\\mu$m")
ax[1].set_yscale("log"); ax[1].set_xlabel(r"biased residual $x$ and $y$, all planes [$\mu$m]"); ax[1].set_ylabel("normalised"); ax[1].legend(fontsize=8)
fig.tight_layout(); fig.savefig(OUT+"/fig_ht_acceptance_residuals.pdf"); plt.close(fig)
### fig 3: chi2/ndof HT20 and HT500 (aligned, new)
fig,ax=plt.subplots(1,2,figsize=(11,4.3))
for a,(hi,nb,logy) in zip(ax,((4,40,False),(30,60,True))):
    bins=np.linspace(0,hi,nb+1); w=bins[1]-bins[0]; xc_=0.5*(bins[1:]+bins[:-1])
    for o_,toy,col,lab in ((o20,oT,"tab:blue","HT $20^4$/mp3"),(o500,oK,"k","HT $500^4$/mp9")):
        c=c6(o_); N=len(c); h,_=np.histogram(c,bins); a.errorbar(xc_,h,yerr=np.sqrt(h),fmt="o",ms=3.2,color=col,label=f"data {lab} ({N} trk)")
        ht,_=np.histogram(c6(toy),bins); a.step(xc_,ht*N/len(c6(toy)),where="mid",color=col,lw=1.2,alpha=0.8,label=f"toy {lab}"+(" (x HT500 acceptance)" if "500" in lab else ""))
        gg=np.linspace(1e-3,hi,400); a.plot(gg,N*w*6*stats.chi2.pdf(6*gg,6),":",color=col,lw=1.4)
    hn,_=np.histogram(c6(oN),bins); a.step(xc_,hn*len(c6(o500))/len(c6(oN)),where="mid",color="tab:orange",lw=1.4,label="toy, resolution only (no MS), HT500 norm.")
    a.plot([],[],":",color="0.3",label=r"$\chi^2_6/6$ (expected)")
    a.set_xlabel(r"$\chi^2/N_{\rm dof}$ ($N_{\rm dof}=6$)"); a.set_ylabel(f"tracks / {w:.2g}")
    if(logy): a.set_yscale("log"); a.set_ylim(0.5,None)
ax[0].legend(loc="upper right"); fig.tight_layout(); fig.savefig(OUT+"/fig_chi2_ht20_ht500.pdf"); plt.close(fig)
### fig 4: quantile ratios
Qf=np.array([0.05,0.10,0.25,0.5,0.75,0.9,0.95,0.99]); qr=lambda c,k:np.quantile(c/k,Qf)/(stats.chi2.ppf(Qf,k)/k)
fig,ax=plt.subplots(1,2,figsize=(11,4.3),sharey=True)
for a,(o_,toy,tit) in zip(ax,((o20,oT,"HT $20^4$/mp3 (unsculpted)"),(o500,oK,"HT $500^4$/mp9"))):
    for oo,ls,mk_ in ((o_,"-","o"),(toy,"--",None)):
        cx,cy=oo["cx"],oo["cy"]; lx=cy<=np.percentile(cy,25); ly=cx<=np.percentile(cx,25)
        a.plot(Qf,qr(cx+cy,6),ls,marker=mk_,color="k",label=r"$\chi^2$ (6 dof)" if mk_ else None)
        a.plot(Qf,qr(cx[lx],3),ls,marker="^" if mk_ else None,color="tab:blue",label=r"$\chi^2_x$ | $\chi^2_y$ lowest 25%" if mk_ else None)
        a.plot(Qf,qr(cy[ly],3),ls,marker="v" if mk_ else None,color="tab:green",label=r"$\chi^2_y$ | $\chi^2_x$ lowest 25%" if mk_ else None)
    a.plot([],[],"--",color="0.3",label="toy (dashed)"); a.axhline(1,color="0.6",lw=0.8); a.set_yscale("log"); a.set_title(tit); a.set_xlabel("quantile")
    a.set_yticks([0.5,0.7,1,2,5,10,30,100]); a.set_yticklabels(["0.5","0.7","1","2","5","10","30","100"])
ax[0].set_ylabel("observed / expected quantile"); ax[0].legend(loc="upper left"); fig.tight_layout(); fig.savefig(OUT+"/fig_qratio_ht20_ht500.pdf"); plt.close(fig)
### fig 5: per-plane corrected pull widths
fig,ax=plt.subplots(1,2,figsize=(11,4.1),sharey=True); pos=np.arange(1,6)
for k,(a,lab) in enumerate(zip(ax,"xy")):
    for o_,ls,col,nm in ((o20,"-o","tab:blue","HT20 data"),(oT,"--","tab:blue","HT20 toy"),(o500,"-s","k","HT500 data"),(oK,"--","k","HT500 toy (x acceptance)"),(oN,":","tab:orange","toy, no MS")):
        a.plot(pos,[rs(o_["p"+lab][:,j]) for j in range(5)],ls,color=col,label=nm)
    a.axhline(1,color="0.6",lw=0.8); a.set_xticks(pos); a.set_xlabel("plane position along the track (z order)"); a.set_title(f"corrected pull width, {lab}")
ax[0].set_ylabel("robust width (1.4826 MAD)"); ax[0].set_ylim(0.5,3.1); ax[0].legend(fontsize=8.5,ncol=2,loc="upper center"); fig.tight_layout(); fig.savefig(OUT+"/fig_pull_position.pdf"); plt.close(fig)
### fig 6: what a fixed theta2 can and cannot do (HT20 aligned)
fig,ax=plt.subplots(1,2,figsize=(11,4.2))
bins=np.logspace(-2.5,2.5,61); xc_=np.sqrt(bins[1:]*bins[:-1])
for th,col,lab in ((L_OLD,"0.5",r"$\theta_0\approx0$ (old: 100 GeV)"),(L_NEW,"k",r"$\theta_0=0.20$ mrad (new: 50 $\mu$m Si, 1.1 GeV)"),(L_DAT,"tab:red",r"$\theta_0=1.70$ mrad (scattering level the data need)")):
    o_=lens(D20,th); c=c6(o_); h,_=np.histogram(c,bins); ax[0].step(xc_,h/len(c),where="mid",color=col,lw=1.5,label=lab+f": MPV {hsm(c):.2f}, >3: {100*np.mean(c>3):.0f}%")
    ax[1].plot(pos,[rs(o_["px"][:,j]) for j in range(5)],"-o",color=col,ms=4); ax[1].plot(pos,[rs(o_["py"][:,j]) for j in range(5)],"--s",color=col,ms=4)
gg=np.random.default_rng(1).chisquare(6,400000)/6; h,_=np.histogram(gg,bins); ax[0].step(xc_,h/len(gg),where="mid",color="b",ls=":",lw=1.5,label=r"$\chi^2_6/6$ (expected)")
ax[0].set_xscale("log"); ax[0].set_xlabel(r"$\chi^2/N_{\rm dof}$, HT $20^4$/mp3, aligned"); ax[0].set_ylabel("fraction of tracks"); ax[0].set_ylim(0,0.21); ax[0].legend(fontsize=7.5,loc="upper left")
ax[1].plot([],[],"-o",color="0.3",label="x"); ax[1].plot([],[],"--s",color="0.3",label="y"); ax[1].axhline(1,color="0.6",lw=0.8)
ax[1].set_xticks(pos); ax[1].set_xlabel("plane position along the track (z order)"); ax[1].set_ylabel("corrected pull width"); ax[1].set_yscale("log")
ax[1].set_yticks([0.4,0.5,0.7,1,1.5,2,3]); ax[1].set_yticklabels(["0.4","0.5","0.7","1","1.5","2","3"]); ax[1].minorticks_off(); ax[1].legend()
fig.tight_layout(); fig.savefig(OUT+"/fig_fixed_theta2.pdf"); plt.close(fig)
pickle.dump(R,open(RES+"ana11_rows.pkl","wb")); print("figures ->",OUT)
