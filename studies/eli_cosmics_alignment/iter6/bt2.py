from bendtest import *
def pr(nm,c): print(f"{nm:44s} cross5 med {np.median(c[(TY==2)&(n==5)]):.3f} cross6+ {np.median(c[(TY==2)&(n>5)]):.3f} single {np.median(c[TY<2]):.3f} | <3: cross {100*np.mean(c[TY==2]<3):.1f}% single {100*np.mean(c[TY<2]<3):.1f}%",flush=True)
for nm,x in (("flat chips (6/chip)",[]),("+ pitch, 0.1% prior",["pitch"]),("+ all three rivals",["pitch","inplane","angle"]),("+ shared bow (2 numbers)",["shared"]),("+ rivals + shared bow",["pitch","inplane","angle","shared"])):
    out,c,D,sel=cv(XY0,["flat"]+x); pr(nm,c)
    if "shared" in x: p,e=fit(XY0,D,c<5); print("      sag: short side %.0f+-%.0f um, long side %.0f+-%.0f um"%(1e3*p[-2],1e3*e[-2],1e3*p[-1],1e3*e[-1]))
### flat-chip simulation: straight tracks of the real sample, sea-level muons, K=1.49, strip ratio 3, 4.2/4.8 um -> same fits
from phys import p as pp,mu,dp,bmu
rng=np.random.default_rng(11); w=mu*dp; w=w/w.sum(); S0=slopes(XY0)
for it in range(2):
    XY=np.zeros_like(XY0)
    for i,k in enumerate(T):
        s=slice(off[i],off[i+1]); z=k[:,5]; th=1.49e-3/(pp*bmu)[rng.choice(len(pp),p=w)]; Lc=np.linalg.cholesky(th**2*Cg(z,np.where(k[:,hc["py"]]>=432,3.,1.))+1e-12*np.eye(len(z)))
        for a in (0,1): b0=XY0[s][:,a].mean()-S0[s][0,a]*z.mean(); XY[s,a]=b0+S0[s][0,a]*z+Lc@rng.normal(size=len(z))+(.0042,.0048)[a]*rng.normal(size=len(z))
    print(f"--- flat-chip simulation {it}"); out,c,D,sel=cv(XY,["flat"]); pr("flat fit",c); out,c,D,sel=cv(XY,["flat","shared"]); pr("shared bow",c); p,e=fit(XY,D,c<5); print("      sag: short %.1f+-%.1f um, long %.1f+-%.1f um"%(1e3*p[-2],1e3*e[-2],1e3*p[-1],1e3*e[-1]))
    out,c,D,sel=cv(XY,["flat","bow"]); p,e=fit(XY,D,c<5); print("      per chip long-side sag",np.round(1e3*p[60:].reshape(10,2)[:,1],0),"+-",np.round(1e3*e[60:].reshape(10,2)[:,1],0))
