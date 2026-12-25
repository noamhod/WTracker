### expected chi2/dof of the NEW fit (5 um, p=2400, all layers) on the real track geometries
import sys,numpy as np; sys.argv=["x","none"]; sys.path.insert(0,"/private/tmp/claude-501/s/118996329043/scratchpad/it6")
from com import *
from opt import mode
from phys import p as pp,mu,dp,bmu
CC=np.load("/private/tmp/claude-501/s/118996329043/scratchpad/impl/C_on.npy",allow_pickle=True); C2=[CC[i].reshape(2,n[i],n[i]) for i in range(NT)]
t2=th2*(1100/2400)**2; rng=np.random.default_rng(7); nd=2*n-4; wm=mu*dp*(pp>.15); wm/=wm.sum(); cd=np.cumsum(wm); print("median p of the spectrum %.2f GeV"%pp[np.searchsorted(cd,.5)])
M=[]; 
for i,k in enumerate(T):
    z=k[:,5]; X=np.c_[np.ones(len(z)),z-z[0]]; q=[]
    for a in (0,1): Vi=np.linalg.inv(.005**2*np.eye(len(z))+t2*C2[i][a]); q.append(Vi-Vi@X@np.linalg.solve(X.T@Vi@X,X.T@Vi))
    M.append(q)
def toy(spec,e,f=1.):
    c=np.zeros(NT); b=pp*bmu
    s=np.full(NT,1.) if not spec else 2.4/b[np.searchsorted(cd,rng.random(NT)).clip(0,len(pp)-1)]
    for i in range(NT):
        for a in (0,1): V=e[a]**2*np.eye(n[i])+t2*(f*s[i])**2*C2[i][a]+1e-13*np.eye(n[i]); v=np.linalg.cholesky(V)@rng.normal(size=n[i]); c[i]+=v@M[i][a]@v
    return c/nd
def pr(nm,c):
    H_=lambda x:(lambda h:(h[1][h[0].argmax()]+h[1][h[0].argmax()+1])/2)(np.histogram(x,np.arange(0,3.01,.1)))
    print(f"{nm:66s} MPV {mode(c):.2f} (histogram peak {H_(c):.2f}) | 5 hits one stave {mode(c[(n==5)&(TY[IX]<2)]):.2f}  cross {mode(c[TY[IX]==2]):.2f} | <3 {100*np.mean(c<3):.0f}%  >10 {100*np.mean(c>10):.0f}%",flush=True)
IX=np.arange(NT)
print("hits per track:",{int(a):int((n==a).sum()) for a in np.unique(n)}); w_=np.array([np.mean(nd==a) for a in np.unique(nd)]); print("textbook mode (dof-2)/dof:",{int(a):round((a-2)/a,2) for a in np.unique(nd)})
XY=np.concatenate([k[:,[3,4]] for k in T]); dat=np.array([sum(XY[off[i]:off[i+1],a]@M[i][a]@XY[off[i]:off[i+1],a] for a in (0,1)) for i in range(NT)])/nd
pr("DATA",dat); pr("ideal: every track has p=2.4 GeV, hit error exactly 5 um",toy(False,(.005,.005)))
pr("real muon momenta, hit error 5 um",toy(True,(.005,.005))); pr("real muon momenta, hit errors 4.4/5.0 um",toy(True,(.0044,.005)))
pr("same, with 1.5x larger scattering angles",toy(True,(.0044,.005),1.5))
