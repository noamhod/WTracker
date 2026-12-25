### chi2/ndof shape and MPV vs the chi2_k/k expectation; stored (reco) vs correct definition; before/after the 6-dof alignment
import sys, numpy as np
from scipy import stats, optimize
RES="/private/tmp/claude-501/s/118996329043/scratchpad/res/"
exec(open(RES+"ana4.py").read().split("PNs=")[0])   ### d,H,hc,st,en,tracks,lsq,fit_stave_c,apply,rs
T=d["trks"]; tc={n:i for i,n in enumerate(d["trkcols"])}
rng=np.random.default_rng(1)
def c2xy(h):
    z=h[:,hc["z"]]; o=[]
    for vc,ec in (("x","ex"),("y","ey")):
        v=h[:,hc[vc]]; w=1/h[:,hc[ec]]**2; a,b=lsq(z,v,w); o.append(((v-a-b*z)**2*w).sum())
    return o
def hsm(x):   ### half-sample mode (Bickel): no bandwidth
    x=np.sort(x)
    while len(x)>3:
        m=(len(x)+1)//2; w=x[m-1:]-x[:len(x)-m+1]; i=int(np.argmin(w)); x=x[i:i+m]
    if(len(x)==3): return x[:2].mean() if (x[1]-x[0])<(x[2]-x[1]) else x[1:].mean()
    return x.mean()
def kdemode(x):
    x=x[x<np.percentile(x,99)]; g=np.linspace(0,np.percentile(x,90),600); return g[np.argmax(stats.gaussian_kde(x)(g))]
def gfit(c2,k,qcut=0.75):
    ### truncated MLE of Gamma(a,theta) on chi2 below the observed qcut quantile: k_eff=2a, error-scale^2 s=theta/2
    C=np.percentile(c2,100*qcut); x=c2[c2<C]
    def nll(p): a,th=np.exp(p); return -(stats.gamma.logpdf(x,a,scale=th).sum()-len(x)*stats.gamma.logcdf(C,a,scale=th))
    a,th=np.exp(optimize.minimize(nll,[np.log(k/2),np.log(2.)],method="Nelder-Mead").x)
    def nll1(p): th=np.exp(p[0]); return -(stats.gamma.logpdf(x,k/2,scale=th).sum()-len(x)*stats.gamma.logcdf(C,k/2,scale=th))
    th1=np.exp(optimize.minimize(nll1,[np.log(2.)],method="Nelder-Mead").x[0])
    return 2*a, th/2, th1/2
Q=[0.10,0.25,0.50,0.75,0.90,0.99]
def report(name,c2,k):
    c2=np.asarray(c2); N=len(c2); r=c2/k
    toys=stats.chi2.rvs(k,size=(200,N),random_state=rng)/k
    th=np.array([hsm(t) for t in toys]); tk=np.array([kdemode(t) for t in toys[:60]])
    ke,s,s1=gfit(c2,k)
    bs=np.array([gfit(c2[rng.integers(0,N,N)],k) for _ in range(40)])
    qo=np.quantile(r,Q); qe=stats.chi2.ppf(Q,k)/k
    print(f"{name:34s} N={N:5d} k={k}  MPV exp {(k-2)/k if k>2 else 0:.3f} [HSM toy {th.mean():.3f}+-{th.std():.3f}, KDE toy {tk.mean():.3f}+-{tk.std():.3f}]  obs HSM {hsm(r):.3f} KDE {kdemode(r):.3f}"
          f" | median {np.median(r):.3f} (exp {qe[2]:.3f})  mean {r.mean():.2f}  frac>3 {np.mean(r>3):.3f} (exp {stats.chi2.sf(3*k,k):.4f})")
    print(f"{'':34s} quantile ratio obs/exp at "+" ".join(f"{int(100*q)}%:{a/b:.2f}" for q,a,b in zip(Q,qo,qe))+
          f" | core fit (below obs q75): k fixed -> s={s1:.3f}+-{bs[:,2].std():.3f};  free -> k_eff={ke:.2f}+-{bs[:,0].std():.2f}, s={s:.3f}+-{bs[:,1].std():.3f}")
    return r
### per track: stored, correct (x,y), hits, staves
rows=[]
for s,e in zip(st,en):
    h=H[s:e]; cx,cy=c2xy(h); rows.append((e-s,len(set(h[:,hc["stave"]])),T[int(h[0,0]),tc["chi2ndof"]],cx,cy))
A=np.array(rows); n=A[:,0].astype(int); ns=A[:,1].astype(int); k=2*n-4
print("hits per track:",dict(zip(*np.unique(n,return_counts=True))),"  cross-stave:",(ns>1).sum())
print("\n##### correct chi2 = sum (rx/ex)^2+(ry/ey)^2, ndof 2n-4 (the reco fit itself)")
for nn in sorted(set(n)):
    m=(n==nn)
    if(m.sum()>=50): report(f"all tracks, {nn} hits",A[m,3]+A[m,4],2*nn-4)
m5=(n==5)&(ns==1); report("single-stave 5 hits",A[m5,3]+A[m5,4],6)
mc=(ns>1)
for nn in sorted(set(n[mc])):
    m=mc&(n==nn)
    if(m.sum()>=50): report(f"cross-stave, {nn} hits",A[m,3]+A[m,4],2*nn-4)
print("\n##### stored chi2 (reco: x/y errors swapped, /(1+m^2)), single-stave 5 hits")
report("stored, single-stave 5 hits",A[m5,2]*6,6)
print("\n##### per projection, single-stave 5 hits, ndof 3 each")
report("chi2_x single-stave 5 hits",A[m5,3],3); report("chi2_y single-stave 5 hits",A[m5,4],3)
print("\n##### after the cross-validated gauge-fixed 6-dof alignment (dz, tilts, ...), single-stave 5-hit tracks")
aft=[]
for stave,chips in ((0,[0,1,2,3,4]),(1,[5,6,7,8,9])):
    trs=[t for t in tracks if t[0]==stave and len(t[1])==5]; ev=trs[0::2]; od=trs[1::2]
    pev,_=fit_stave_c(ev,chips); pod,_=fit_stave_c(od,chips)
    for _,h in apply(od,chips,pev)+apply(ev,chips,pod): aft.append(c2xy(h)+[stave])
B=np.array(aft)
report("after align, 5 hits",B[:,0]+B[:,1],6)
for sv in (0,1): report(f"after align, stave {sv}",B[B[:,2]==sv,0]+B[B[:,2]==sv,1],6)
report("after align, chi2_x",B[:,0],3); report("after align, chi2_y",B[:,1],3)
np.savez(RES+"ht500_chi2.npz",A=A,B=B)
