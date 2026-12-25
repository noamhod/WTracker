### (1) board/rest ratio R from tracks with hits on both; (2) toy: real track geometry, sea-level muons (+e), position error 4.2/4.8 um, scattering K and R; chi2 with the CURRENT definition vs data
import mix; from mix import *
from phys import p,mu,el,dp,bmu,setC
bdn=np.array([np.mean(k[:,hc["py"]]>=432) for k in T]); mixd=(bdn>0)&(bdn<1); print("tracks: no board hit",(bdn==0).sum()," mixed",mixd.sum()," all board",(bdn==1).sum())
r=[]
for R in (() if __name__!="__main__" else (1,2,3,4,6,10,18.4)): setC(R); L=logL([.0042,.0048],"const"); r.append((R,-2*em(L[mixd],nit=600)[1],-2*em(L[bdn<1],nit=600)[1]))
if __name__=="__main__": print("mixed only:  "," ".join(f"R={a}:{b-min(q[1] for q in r):.1f}" for a,b,_ in r)); print("excluding all-board tracks:"," ".join(f"R={a}:{b-min(q[2] for q in r):.1f}" for a,_,b in r),flush=True)
rng=np.random.default_rng(5); Cnow=C
def toy(K,R,fe,s,nrep=2):
    out=[]; w=np.r_[mu*dp,fe*el*dp]; w/=w.sum(); pp=np.r_[p*bmu,p]
    for _ in range(nrep):
        th=1e-3*K/pp[rng.choice(len(pp),NT,p=w)]
        for i,k in enumerate(T):
            z=k[:,hc["z"]]; bd=np.where(k[:,hc["py"]]>=432,R,1.); Ct=th[i]**2*Cg(z,bd); Lc=np.linalg.cholesky(Ct+np.eye(len(z))*1e-12); X=np.c_[np.ones(len(z)),z-z[0]]; c=0
            for a,e in ((0,k[:,hc["ex"]]),(1,k[:,hc["ey"]])):
                v=Lc@rng.normal(size=len(z))+s[a]*rng.normal(size=len(z)); Vi=np.linalg.inv(np.diag(e**2)+th2*Cnow[i]); q=lsq(X,Vi,v); d_=v-X@q; c+=d_@Vi@d_
            out.append(c/(2*n[i]-4))
    return np.array(out)
def sh(c): return f"med {np.median(c):.2f} <1 {100*np.mean(c<1):.1f}% <3 {100*np.mean(c<3):.1f}% 3-10 {100*np.mean((c>=3)&(c<10)):.1f}% 10-100 {100*np.mean((c>=10)&(c<100)):.1f}% >100 {100*np.mean(c>=100):.1f}%"
cv=np.load(H+"/cv2.npy"); print("DATA, bend removed             ",sh(cv)); print("DATA, as is                    ",sh(CHI))
for nm,K,R,fe in () if __name__!="__main__" else (("config material, muons",.262,18.4,0),("config material, muons+e",.262,18.4,1),("K=0.70 R=3, muons",.70,3,0),("K=1.0 R=3, muons",1.0,3,0),("K=1.49 R=3, muons",1.49,3,0)): print(f"toy {nm:27s}",sh(toy(K,R,fe,(.0042,.0048))),flush=True)
