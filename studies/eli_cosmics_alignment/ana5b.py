### conditional shape: chi2_x when chi2_y is low (and vice versa) after the alignment; fixed-bandwidth KDE mode with toys
import numpy as np
from scipy import stats, optimize
D=np.load("/private/tmp/claude-501/s/118996329043/scratchpad/res/ht500_chi2.npz"); B=D["B"]; rng=np.random.default_rng(2)
def hsm(x):
    x=np.sort(x)
    while len(x)>3:
        m=(len(x)+1)//2; w=x[m-1:]-x[:len(x)-m+1]; i=int(np.argmin(w)); x=x[i:i+m]
    if(len(x)==3): return x[:2].mean() if (x[1]-x[0])<(x[2]-x[1]) else x[1:].mean()
    return x.mean()
def kde_fixed(x,bw,hi): g=np.linspace(0,hi,800); return g[np.argmax(stats.gaussian_kde(x,bw_method=bw/np.std(x))(g))]
def gfit(c2,k,qcut=0.75):
    C=np.percentile(c2,100*qcut); x=c2[c2<C]
    def nll(p): a,th=np.exp(p); return -(stats.gamma.logpdf(x,a,scale=th).sum()-len(x)*stats.gamma.logcdf(C,a,scale=th))
    a,th=np.exp(optimize.minimize(nll,[np.log(k/2),np.log(2.)],method="Nelder-Mead").x); return 2*a,th/2
Q=[0.10,0.25,0.50,0.75,0.90,0.99]
def rep(name,c2,k,bw):
    N=len(c2); r=c2/k; qo=np.quantile(r,Q); qe=stats.chi2.ppf(Q,k)/k
    toys=stats.chi2.rvs(k,size=(100,N),random_state=rng)/k
    tk=np.array([kde_fixed(t[t<4],bw,3) for t in toys[:50]]); th=np.array([hsm(t) for t in toys])
    ke,s=gfit(c2,k); bs=np.array([gfit(c2[rng.integers(0,N,N)],k) for _ in range(30)])
    print(f"{name:38s} N={N:5d}  MPV: HSM {hsm(r):.3f} (toy {th.mean():.3f}+-{th.std():.3f})  KDE(bw={bw}) {kde_fixed(r[r<4],bw,3):.3f} (toy {tk.mean():.3f}+-{tk.std():.3f}) exp {(k-2)/k if k>2 else 0:.3f}"
          f" | q-ratios "+" ".join(f"{a/b:.2f}" for a,b in zip(qo,qe))+f" | k_eff {ke:.2f}+-{bs[:,0].std():.2f} s {s:.3f}+-{bs[:,1].std():.3f}  frac>3 {np.mean(r>3):.3f}")
print("quantile ratios at 10/25/50/75/90/99%")
rep("after align, chi2/ndof, k=6",B[:,0]+B[:,1],6,0.10)
for lo,hi,l in ((0,25,"lowest 25%"),(0,50,"lowest 50%"),(50,100,"highest 50%"),(75,100,"highest 25%")):
    for ax in (0,1):
        o=B[:,1-ax]; m=(o>=np.percentile(o,lo))&(o<=np.percentile(o,hi))
        rep(f"chi2_{'xy'[ax]} | chi2_{'yx'[ax]} in {l}",B[m,ax],3,0.10)
print("Spearman(chi2_x,chi2_y) after align:",round(stats.spearmanr(B[:,0],B[:,1])[0],3))
