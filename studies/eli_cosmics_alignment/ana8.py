### HT20/mp3 vs HT500/mp9: match tracks by (run, trigger, cluster set); compare chi2 shape, MS signatures, angles, positions of the categories
import sys, numpy as np
from scipy import stats
f20,f500,runs=sys.argv[1],sys.argv[2],[int(r) for r in sys.argv[3].split(",")]
def load(f):
    d=np.load(f); H=d["hits"]; T=d["trks"]; hc={n:i for i,n in enumerate(d["hitcols"])}; tc={n:i for i,n in enumerate(d["trkcols"])}
    it=H[:,0].astype(int); o=np.argsort(it,kind="stable"); H=H[o]; it=it[o]
    st=np.r_[0,np.nonzero(np.diff(it))[0]+1]; en=np.r_[st[1:],len(it)]; out=[]
    for s,e in zip(st,en):
        t=T[it[s]]
        if(int(t[tc["run"]]) not in runs): continue
        h=H[s:e]; h=h[np.argsort(h[:,hc["z"]])]
        out.append(dict(run=int(t[tc["run"]]),trig=int(t[tc["trig"]]),cls=frozenset((int(a),int(b)) for a,b in zip(h[:,hc["chip"]],h[:,hc["cid"]])),
                        h=h,n=len(h),stv=len(set(h[:,hc["stave"]])),mx=t[tc["mx"]],my=t[tc["my"]],stored=t[tc["chi2ndof"]]))
    return out,hc
A,hc=load(f20); B,_=load(f500)
ev500={}; ev20={}
for t in B: ev500.setdefault((t["run"],t["trig"]),[]).append(t)
for t in A: ev20.setdefault((t["run"],t["trig"]),[]).append(t)
for t in A:
    cand=ev500.get((t["run"],t["trig"]),[]); sh=max([len(t["cls"]&c["cls"]) for c in cand],default=0)
    t["cat"]="same" if any(c["cls"]==t["cls"] for c in cand) else ("overlap" if sh>=3 else "only20")
for t in B:
    cand=ev20.get((t["run"],t["trig"]),[]); sh=max([len(t["cls"]&c["cls"]) for c in cand],default=0)
    t["cat"]="same" if any(c["cls"]==t["cls"] for c in cand) else ("overlap" if sh>=3 else "only500")
from collections import Counter
print(f"runs {runs}: HT20/mp3 {len(A)} tracks {dict(Counter(t['cat'] for t in A))};  HT500/mp9 {len(B)} tracks {dict(Counter(t['cat'] for t in B))}")
print(f"  events with >=1 track: HT20 {len(ev20)}  HT500 {len(ev500)}; HT20 events with a HT500 track: {sum(1 for k in ev20 if k in ev500)}")
print(f"  tracks per event HT20: {dict(Counter(len(v) for v in ev20.values()))}  HT500: {dict(Counter(len(v) for v in ev500.values()))}")
def wls(z,v,w):
    S=w.sum();Sz=(w*z).sum();Szz=(w*z*z).sum();D=S*Szz-Sz**2; b=(S*(w*z*v).sum()-Sz*(w*v).sum())/D; a=((w*v).sum()-b*Sz)/S
    return a,b,(Szz-2*z*Sz+z*z*S)*w/D
def trkstats(t):
    z=t["h"][:,hc["z"]]; o={}
    for ax,vc,ec in ((0,"x","ex"),(1,"y","ey")):
        v=t["h"][:,hc[vc]]; e=t["h"][:,hc[ec]]; w=1/e**2; a,b,h=wls(z,v,w); r=v-a-b*z
        o[ax]=((r*r*w).sum(), r/(e*np.sqrt(1-h)), r)
    return o
def rs(x): return 1.4826*np.median(np.abs(x-np.median(x)))
def hsm(x):
    x=np.sort(x)
    while len(x)>3:
        m=(len(x)+1)//2; w=x[m-1:]-x[:len(x)-m+1]; i=int(np.argmin(w)); x=x[i:i+m]
    return x.mean()
Q=[0.10,0.25,0.50,0.75,0.90,0.99]; qe=stats.chi2.ppf(Q,6)/6
def summarize(tag,ts):
    ts=[t for t in ts if t["n"]==5 and t["stv"]==1]
    if(len(ts)<30): print(f"  {tag:28s} N={len(ts)} (too few)"); return
    S=[trkstats(t) for t in ts]; cx=np.array([s[0][0] for s in S]); cy=np.array([s[1][0] for s in S]); c=(cx+cy)/6
    px=np.array([s[0][1] for s in S]); py=np.array([s[1][1] for s in S]); rx=np.array([s[0][2] for s in S]); ry=np.array([s[1][2] for s in S])
    mx=np.abs([t["mx"] for t in ts]); my=np.abs([t["my"] for t in ts])
    print(f"  {tag:28s} N={len(ts):5d}  chi2/6: HSM {hsm(c):.2f} med {np.median(c):.2f} >3 {np.mean(c>3):.3f}  q-ratio "+" ".join(f"{a/b:.2f}" for a,b in zip(np.quantile(c,Q),qe))+
          f"  sp {stats.spearmanr(cx,cy)[0]:.2f} | unbiased pull pos1-5 x "+" ".join(f"{rs(px[:,j]):.2f}" for j in range(5))+" y "+" ".join(f"{rs(py[:,j]):.2f}" for j in range(5))+
          f" | biased res sig x {1e3*rs(rx.ravel()):.1f} y {1e3*rs(ry.ravel()):.1f} um | |mx| med {np.median(mx):.3f} |my| med {np.median(my):.3f}")
print("\nsingle-stave 5-hit tracks (no alignment correction)")
summarize("HT500/mp9 all",B); summarize("HT20/mp3 all",A)
for c in ("same","overlap","only20"): summarize(f"HT20 {c}",[t for t in A if t["cat"]==c])
for c in ("overlap","only500"): summarize(f"HT500 {c}",[t for t in B if t["cat"]==c])
import pickle; pickle.dump({"A":A,"B":B},open(sys.argv[4],"wb"))
