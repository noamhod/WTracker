### HT500/mp9 seeding acceptance for HT20/mp3 tracks vs the track chi2/ndof (correct definition) and angles
import sys, pickle, numpy as np
M=pickle.load(open(sys.argv[1],"rb")); A=M["A"]
d=np.load(sys.argv[2]); hc={n:i for i,n in enumerate(d["hitcols"])}
def c2(t):
    z=t["h"][:,hc["z"]]; c=0
    for vc,ec in (("x","ex"),("y","ey")):
        v=t["h"][:,hc[vc]]; w=1/t["h"][:,hc[ec]]**2; S=w.sum();Sz=(w*z).sum();Szz=(w*z*z).sum();D=S*Szz-Sz**2
        b=(S*(w*z*v).sum()-Sz*(w*v).sum())/D; a=((w*v).sum()-b*Sz)/S; c+=((v-a-b*z)**2*w).sum()
    return c/(2*len(z)-4)
for sel,lab in ((lambda t:t["n"]==5 and t["stv"]==1,"single-stave 5 hits"),(lambda t:t["stv"]>1,"cross-stave")):
    ts=[t for t in A if sel(t)]; c=np.array([c2(t) for t in ts]); f=np.array([t["cat"]=="same" for t in ts])
    print(f"\n{lab}: N={len(ts)}, found by HT500/mp9: {f.mean():.3f}")
    edges=[0,0.25,0.5,0.75,1,1.5,2,3,5,10,30,100,1e9]
    for lo,hi in zip(edges[:-1],edges[1:]):
        m=(c>=lo)&(c<hi)
        if(m.sum()): print(f"  chi2/ndof {lo:6.2f}-{hi:<6.4g}: N={m.sum():5d}  eff={f[m].mean():.3f} +- {np.sqrt(f[m].mean()*(1-f[m].mean())/m.sum()):.3f}")
    for nm in ("mx","my"):
        v=np.abs([t[nm] for t in ts]); q=np.quantile(v,[0,0.25,0.5,0.75,1.0])
        print(f"  |{nm}| quartiles: "+"  ".join(f"[{a:.3f},{b:.3f}] eff {f[(v>=a)&(v<=b)].mean():.3f}" for a,b in zip(q[:-1],q[1:])))
