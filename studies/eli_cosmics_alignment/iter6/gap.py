### fraction of the scattering that happens between the planes (put at mid gap), hit errors and strip ratio refitted for every hypothesis. single-stave 5-hit tracks
import mix; from mix import *
from air import Cthin
from phys import p as pp,mu,dp,bmu
g0=[g for g in mix.G if g["m"]==5][0]
def sub(mask): 
    s=mask[g0["r"]]; g={q:(v[s] if q!="m" else v) for q,v in g0.items()}; g["bd"]=np.stack([T[i][:,hc["py"]]>=432 for i in g["r"]]); return g
def best(g,fr,R=3.,de=10.,nsub=1):
    Z=g["z"]
    def mk(R):
        zs=[z[:-1]+de for z in Z]; return np.stack([(1-fr)*Cthin(z,z,np.where(b,R,1.))+fr*Cthin(z,q,np.ones(4)) for z,b,q in zip(Z,g["bd"],zs)])
    mix.G=[g]; b=(9e9,)
    for R_ in ((2.,3.,5.) if fr<.45 else (3.,6.,10.)):
        g["C"]=mk(R_)
        for s in (.85,1.,1.15):
            v=-2*em(logL([.0042*s,.0048*s],"const")[g["r"]],nit=300)[1]; b=min(b,(v,R_,s))
    return b
def scan(g,tag):
    r=[(fr,)+best(g,fr) for fr in (0,.2,.4,.6,.8)]; m=r[0][1]; print(f"{tag:38s} N {len(g['r']):5d} "+"  ".join(f"f={a:.1f}:{b-m:+.0f} (R{c:.0f},s{d_:.2f})" for a,b,c,d_ in r),flush=True)
if __name__=="__main__":
    yc=np.array([k[:,4].mean() for k in T]); xc=np.array([k[:,3].mean() for k in T])
    for sv in (0,1): scan(sub(TY==sv),f"data stave {sv}")
    ### simulation: everything at the planes, then 60% between
    rng=np.random.default_rng(4); w=mu*dp; w=w/w.sum()
    for ftrue in (0.,.6):
        g=sub(TY==0); x,y=g["x"].copy(),g["y"].copy()
        for j in range(len(g["r"])):
            z=g["z"][j]; th=1.49e-3/(pp*bmu)[rng.choice(len(pp),p=w)]; Lc=np.linalg.cholesky(th**2*((1-ftrue)*Cthin(z,z,np.where(g["bd"][j],3.,1.))+ftrue*Cthin(z,z[:-1]+10,np.ones(4)))+1e-12*np.eye(5))
            x[j]=Lc@rng.normal(size=5)+.0042*rng.normal(size=5); y[j]=Lc@rng.normal(size=5)+.0048*rng.normal(size=5)
        g["x"],g["y"]=x,y; scan(g,f"simulation, true f={ftrue}")
    for sv,ed in ((0,(12,22,32,43)),(1,(-15,-5,5,15))):
        for a,b in zip(ed[:-1],ed[1:]): scan(sub((TY==sv)&(yc>=a)&(yc<b)),f"data stave {sv}, y {a}..{b} mm")
