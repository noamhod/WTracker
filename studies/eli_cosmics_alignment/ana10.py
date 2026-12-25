### fit the MS toy on the (unsculpted) HT20/mp3 sample with the HT500-derived 6-dof alignment applied; then closure: the toy x the measured
### HT500/mp9 acceptance vs chi2/ndof must reproduce the HT500 sample.  args: ht500.npz ht20.npz match.pkl pmins
import sys, pickle, numpy as np
from scipy import stats, optimize
RES="/private/tmp/claude-501/s/118996329043/scratchpad/res/"
f500,f20,fmatch=sys.argv[1],sys.argv[2],sys.argv[3]; pmins=[float(x) for x in sys.argv[4].split(",")]
sys.argv=[sys.argv[0],f500]
exec(open(RES+"ana6.py").read().split("def show(")[0])   ### HT500: tracks, fit_stave_c, apply, fitstats, summary, sample_p, rs ...
ALN={}
for stave,chips in ((0,[0,1,2,3,4]),(1,[5,6,7,8,9])):
    ALN[stave]=(chips,fit_stave_c([t for t in tracks if t[0]==stave and len(t[1])==5],chips)[0])
def arrays(trs):   ### aligned positions and geometry, sorted in z
    out={k:[] for k in ("VX","VY","Z","EX","EY","WX","WY","raw")}
    for stave,h in trs:
        chips,p=ALN[stave]; ha=apply([(0,h)],chips,p)[0][1]; o=np.argsort(h[:,hc["z"]])
        out["VX"].append(ha[o,hc["x"]]); out["VY"].append(ha[o,hc["y"]]); out["Z"].append(h[o,hc["z"]]); out["EX"].append(h[o,hc["ex"]]); out["EY"].append(h[o,hc["ey"]])
        out["WX"].append(h[o,hc["ny"]]); out["WY"].append(h[o,hc["nx"]])
    return {k:np.array(v) for k,v in out.items() if k!="raw"}
def stats_of(a):
    o=fitstats(a["VX"],a["VY"],a["EX"],a["EY"],a["Z"]); s=summary(o)
    for ax,(W,oc) in enumerate(((a["WX"],o[1][0]),(a["WY"],o[0][0]))):
        lo=(oc<=np.percentile(oc,25))[:,None]; pp=o[ax][1]
        s[f"w{ax}"]=np.array([rs(pp[W==1]),rs(pp[W>=2]),rs(pp[(W==1)&lo]),rs(pp[(W>=2)&lo])])
    return s
### HT20 sample, single-stave 5-hit, plus its HT500 status from the matching
M=pickle.load(open(fmatch,"rb")); A=[t for t in M["A"] if t["n"]==5 and t["stv"]==1]
d20=A; T20=[(int(t["h"][0,hc["stave"]]),t["h"]) for t in A]; found=np.array([t["cat"]=="same" for t in A])
D20=arrays(T20); S20=stats_of(D20)
### acceptance of HT500/mp9 vs the unaligned chi2/ndof of the HT20 track (what the seeder saw)
def c2raw(h):
    z=h[:,hc["z"]]; c=0
    for vc,ec in (("x","ex"),("y","ey")):
        v=h[:,hc[vc]]; w=1/h[:,hc[ec]]**2; a,b=lsq(z,v,w); c+=((v-a-b*z)**2*w).sum()
    return c/6
craw=np.array([c2raw(h) for _,h in T20]); E=np.r_[0,np.logspace(-1.3,2.5,25)]; E[-1]=1e9
eff=np.array([found[(craw>=a)&(craw<b)].mean() if ((craw>=a)&(craw<b)).sum() else 0 for a,b in zip(E[:-1],E[1:])])
def acc(c): return eff[np.clip(np.searchsorted(E,c,side="right")-1,0,len(eff)-1)]
D500=arrays([(int(h[0,hc["stave"]]),h) for t,h in zip(A,[t["h"] for t in A]) if t["cat"]=="same"]); S500=stats_of(D500)
KEYS=["q6","f3","sp","qx|lowy","qy|lowx","pwx","pwy","pwx|lowy","pwy|lowx","w0","w1"]
def vec(s): return np.concatenate([np.atleast_1d(s[k])[:5] if k=="q6" else np.atleast_1d(s[k])[:4] if k.startswith("q") else np.atleast_1d(s[k]) for k in KEYS])
rng=np.random.default_rng(5); bs=[]
for _ in range(50):
    i=rng.integers(0,len(D20["Z"]),len(D20["Z"])); bs.append(vec(stats_of({k:v[i] for k,v in D20.items()})))
dv=vec(S20); de=np.std(bs,axis=0)
def toyarr(K,pmin,c,base,nrep=3,seed=11):
    rng=np.random.default_rng(seed); n=len(base["Z"]); T={k:np.tile(v,(nrep,1)) for k,v in base.items()}
    p=sample_p(n*nrep,pmin,rng); th0=1e-3*K/p
    for ax,(E_,W_,V_) in enumerate((("EX","WX","VX"),("EY","WY","VY"))):
        sig=T[E_]*np.where(T[W_]==1,c[ax][0],c[ax][1]); kick=rng.normal(size=T["Z"].shape)*th0[:,None]; v=rng.normal(size=T["Z"].shape)*sig
        for j in range(5):
            for i in range(j): v[:,j]+=kick[:,i]*(T["Z"][:,j]-T["Z"][:,i])
        T[V_]=v
    return T
def obj(p,pmin):
    if(min(p)<=0): return 1e9
    K,cx1,cx2,cy1,cy2=p; s=stats_of(toyarr(K,pmin,{0:(cx1,cx2),1:(cy1,cy2)},D20)); return (((vec(s)-dv)/(de*1.12))**2).sum()
names=[f"{k}[{j}]" for k in KEYS for j in range(len(np.atleast_1d(S20[k])[:5] if k=="q6" else np.atleast_1d(S20[k])[:4] if k.startswith("q") else np.atleast_1d(S20[k])))]
res={}
for pmin in pmins:
    r=optimize.minimize(obj,[0.8,0.6,0.8,0.6,0.8],args=(pmin,),method="Nelder-Mead",options={"xatol":1e-3,"fatol":0.05,"maxiter":800}); res[pmin]=r
    print(f"HT20 fit pmin={pmin:.2f}: chi2={r.fun:.1f}/{len(dv)-5}  K={r.x[0]:.3f}  c_x(w1,w2+)=({r.x[1]:.3f},{r.x[2]:.3f})  c_y=({r.x[3]:.3f},{r.x[4]:.3f})",flush=True)
pb=min(res,key=lambda k:res[k].fun); K,cx1,cx2,cy1,cy2=res[pb].x; cc={0:(cx1,cx2),1:(cy1,cy2)}
T=toyarr(K,pb,cc,D20); Ts=stats_of(T)
print(f"\nbest pmin={pb}: stat  HT20 data +- err  toy")
for n_,a,e,t in zip(names,dv,de,vec(Ts)): print(f"  {n_:12s} {a:8.3f} +- {e:.3f}  {t:8.3f}  {(t-a)/e:+5.1f}")
### closure: toy x HT500 acceptance (applied on the toy's chi2/ndof) vs the HT500 subsample of the same events
o=fitstats(T["VX"],T["VY"],T["EX"],T["EY"],T["Z"]); ct=(o[0][0]+o[1][0])/6
keep=rng.random(len(ct))<acc(ct); Tk={k:v[keep] for k,v in T.items()}
print(f"\nclosure: toy acceptance {keep.mean():.3f} (data {found.mean():.3f})")
for nm,s in (("HT500 data (aligned)",S500),("toy x HT500 acceptance",stats_of(Tk)),("toy, c only, no MS",stats_of(toyarr(0,pb,cc,D20)))):
    print(f"  {nm:24s} q6 "+" ".join(f"{x:.2f}" for x in s["q6"])+f" >3 {s['f3']:.3f} sp {s['sp']:.2f} | pull x "+" ".join(f"{x:.2f}" for x in s["pwx"])+" y "+" ".join(f"{x:.2f}" for x in s["pwy"]))
np.savez(RES+"ht20_fit.npz",best=np.r_[pb,res[pb].x],E=E,eff=eff)
pickle.dump(dict(D20=D20,D500=D500,craw=craw,found=found,E=E,eff=eff,best=np.r_[pb,res[pb].x]),open(RES+"ht20_fit.pkl","wb"))
