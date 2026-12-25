### a fully data-driven BDT at HT1500: Run943 (foil in) as signal against the beam-background runs 936-939
### (foil out, same beam) as background. same 6 raw track inputs, model and class balancing as darkkill.py.
### Run943 holds some background too, but a classifier trained on a mixture vs pure background is monotone in
### the same signal/background ratio, so the ranking is the one we want (only the score scale moves).
### folds by trigger (per run); 943 and 936-939 are scored out-of-fold, everything else (Run940, Run934, the
### MC) by the mean of the 5 fold models - Run940 and Run934 are fully independent tests.
### working points as before: by the MC v4 core efficiency per 5-plane particle (with chi2/dof < 3).
### usage: python dkstudy/bdt_data.py
import sys,pickle,numpy as np
sys.path.append('dkstudy/mc'); sys.path.append('dkstudy'); sys.path.append('.')
import bdt, table, darkkill as DK, cutflow as CF
H = 1500; BKG = [936,937,938,939]; OUT = [934]; DK.TAG = "MC943v4"
NF = DK.NFOLD; fold = DK.fold
def load(var,run,B):
    F = table.feats(var,run); T,G = CF.base_tracks(F); d = CF.sample(T,G,B)
    d["X"] = DK.raw6(T); d["ng"] = len(F["events"]); return d
d9 = load(f"HT{H}c",943,CF.B943); d0 = load(f"HT{H}",940,CF.B940)
db = {r:load(f"BKG{H}",r,CF.B943) for r in BKG+OUT}
P,run = DK.mc_truth(DK.TAG); dm = DK.mc(H,P,run); dm["X"] = DK.raw6(dm["T"])
### pooled background: per-run folds by trigger
Xb = np.vstack([db[r]["X"] for r in BKG]); Gb = np.concatenate([db[r]["G"] for r in BKG])
Rb = np.concatenate([np.full(len(db[r]["X"]),r) for r in BKG])
s9 = np.zeros(len(d9["X"])); sb = np.zeros(len(Xb)); models = []
for k in range(NF):
    a,b = fold(d9["G"])!=k, fold(Gb)!=k
    X = np.vstack([d9["X"][a],Xb[b]]); y = np.r_[np.zeros(a.sum()),np.ones(b.sum())]
    mdl = bdt.model().fit(X,y,sample_weight=np.where(y==1,a.sum()/b.sum(),1.0)); models.append(mdl)
    s9[~a] = mdl.predict_proba(d9["X"][~a])[:,1]; sb[~b] = mdl.predict_proba(Xb[~b])[:,1]
def score(X): return np.mean([m.predict_proba(X)[:,1] for m in models],axis=0)
d9["s"] = s9
for r in BKG: db[r]["s"] = sb[Rb==r]
for r in OUT: db[r]["s"] = score(db[r]["X"])
d0["s"] = score(d0["X"]); dm["s"] = score(dm["X"])
core = dm["lab"]==0
print(f"HT{H}: Run943 {len(s9)} base tracks / {d9['ng']} good trig;  Runs {BKG[0]}-{BKG[-1]} {len(sb)} / {sum(db[r]['ng'] for r in BKG)}")
print(f"AUC (out-of-fold) Run943 vs {BKG[0]}-{BKG[-1]}: {bdt.auc(s9,sb):.3f};  independent: MC core vs Run940 {bdt.auc(dm['s'][core],d0['s']):.3f},"
      f"  Run943 vs Run940 {bdt.auc(s9,d0['s']):.3f},  Run943 vs Run934 {bdt.auc(s9,db[934]['s']):.3f}")
### the old (MC core vs Run940) BDT on the same samples, from apply_bkg.pkl, for the side-by-side
A = pickle.load(open("dkstudy/apply_bkg.pkl","rb"))
old = {"Run943":A["Run943 (signal)"],"Run940":A["Run940 (dark, OOF)"]}|{f"Run{r}":A[f"Run{r} (beam bkg)"] for r in BKG+OUT}
TGT = (0.20,0.15,0.10,0.05)
CUT = {e:DK.cut_for(dm,dm["s"],dm["c2"]<3,e)[0] for e in TGT}
print("cuts (MC core eff with chi2/dof<3): "+"  ".join(f"{100*e:.0f}% -> score<={c:.4f}" for e,c in CUT.items())
      +"   [old BDT: "+"  ".join(f"{c:.4f}" for c in A["cuts"].values())+"]")
S = {"Run943":d9,"Run940":d0}|{f"Run{r}":db[r] for r in BKG+OUT}
pool = lambda D,ks: dict(s=np.concatenate([D[k]["s"] for k in ks]),c2=np.concatenate([D[k]["c2"] for k in ks]),
                         bf=np.concatenate([np.asarray(D[k]["bf"],bool) for k in ks]),ng=sum(D[k]["ng"] for k in ks))
K = [f"Run{r}" for r in BKG]; S["936-939 pooled"] = pool(S,K); old["936-939 pooled"] = pool(old,K)
print("\ntracks per good trigger (counts), BDT + chi2/dof<3 [+ butterfly]:  NEW = 943 vs 936-939,  OLD = MC core vs 940")
print("%-16s %6s | %-9s | "%("sample","goodtr","baseline")+" | ".join("%-27s"%f"{100*e:.0f}%: NEW        OLD" for e in TGT))
for nm,d in S.items():
    o = old[nm]; row = []
    for e in TGT:
        m = (d["s"]<=CUT[e])&(d["c2"]<3); mo = (o["s"]<=A["cuts"][e])&(o["c2"]<3)
        row.append("%7.4f (%4d) %7.4f (%4d)"%(m.sum()/d["ng"],m.sum(),mo.sum()/o["ng"],mo.sum()))
    print("%-16s %6d | %9.4f | "%(nm,d["ng"],len(d["s"])/d["ng"])+" | ".join(row))
print("\n... + butterfly")
for nm,d in S.items():
    o = old[nm]; row = []
    for e in TGT:
        m = (d["s"]<=CUT[e])&(d["c2"]<3)&d["bf"]; mo = (o["s"]<=A["cuts"][e])&(o["c2"]<3)&np.asarray(o["bf"],bool)
        row.append("%7.4f (%4d) %7.4f (%4d)"%(m.sum()/d["ng"],m.sum(),mo.sum()/o["ng"],mo.sum()))
    print("%-16s %6d | %9s | "%(nm,d["ng"],"")+" | ".join(row))
### data-only view: Run943 minus the 936-939 rate (both per good trigger) = foil-induced tracks kept
print("\nfoil-induced tracks per trigger (Run943 - pooled 936-939), NEW vs OLD, and S/B per trigger:")
for e in TGT:
    out = []
    for D,c in ((S,CUT[e]),(old,A["cuts"][e])):
        n9 = ((D["Run943"]["s"]<=c)&(D["Run943"]["c2"]<3)).sum()/D["Run943"]["ng"]
        nb = ((D["936-939 pooled"]["s"]<=c)&(D["936-939 pooled"]["c2"]<3)).sum()/D["936-939 pooled"]["ng"]
        out.append("%6.2f (S/B %5.0f)"%(n9-nb,(n9-nb)/max(nb,1e-9)))
    print(f"   {100*e:3.0f}% core eff:  NEW {out[0]}   OLD {out[1]}")
### per-particle core efficiency curve for the new BDT (to plot rate vs efficiency)
best = {}
for k,l,s,ok in zip(dm["key"],dm["lab"],dm["s"],dm["c2"]<3):
    if(l==0 and ok): best[k] = min(best.get(k,9.),s)
EFF = dict(v=np.sort(np.array(list(best.values()))),ncore=len(dm["core5"]))
keep = lambda d: {k:d[k] for k in ("s","c2","bf","ng","X") if k in d}
pickle.dump(dict(new={k:keep(d) for k,d in S.items()},old={k:{q:o[q] for q in ("s","c2","bf","ng")} for k,o in old.items()},
                 mc=dict(s=dm["s"],X=dm["X"],lab=dm["lab"],c2=dm["c2"]),cuts=CUT,cuts_old=A["cuts"],eff=EFF,eff_old=A["effcurve"]),
            open("dkstudy/bdt_data.pkl","wb"))
### MC closure: MC (core + broad + unmatched) per event + the background rate vs Run943, at each MC working point
nmc = len(pickle.load(open(f"dkstudy/feat/{DK.TAG}HT{H}_40.pkl","rb"))["events"])
print("\nclosure, NEW BDT: MC v4 kept per event (core / broad) + pooled 936-939 rate  vs  Run943 kept per trigger")
for e in TGT:
    k = (dm["s"]<=CUT[e])&(dm["c2"]<3); b = S["936-939 pooled"]; nb = ((b["s"]<=CUT[e])&(b["c2"]<3)).sum()/b["ng"]
    n9 = ((d9["s"]<=CUT[e])&(d9["c2"]<3)).sum()/d9["ng"]
    print(f"   {100*e:3.0f}%: MC {k.sum()/nmc:6.2f} ({k[core].sum()/nmc:.2f} / {k[dm['lab']>=1].sum()/nmc:.2f}) + {nb:.4f} = {k.sum()/nmc+nb:6.2f}   Run943 {n9:6.2f}  (data/MC {n9/(k.sum()/nmc+nb):.2f})")
### data-only figure of merit (no MC): Run943 kept at a FIXED background rate. background = Run940 + 936-939
### pooled; both BDTs score them without having trained on them (out-of-fold or unseen), so both are unbiased.
def pooled_bkg(D): return pool(D,["Run940"]+K)
print("\ndata only: Run943 tracks per trigger at a fixed background rate (Run940 + 936-939 pooled, chi2/dof<3)")
print("   %-12s | %-24s | %-24s | %s"%("bkg /trig","NEW: Run943 /trig (cut)","OLD: Run943 /trig (cut)","NEW/OLD"))
FOM = {}
for nm,D in (("new",S),("old",old)):
    b = pooled_bkg(D); sb_ = np.sort(b["s"][b["c2"]<3]); s9_ = np.sort(D["Run943"]["s"][D["Run943"]["c2"]<3])
    r = np.arange(1,len(sb_)+1)/b["ng"]; n9 = np.searchsorted(s9_,sb_,side="right")/D["Run943"]["ng"]
    FOM[nm] = (r,n9,sb_)
for rt in (0.10,0.05,0.02,0.01,0.005,0.002):
    out = []
    for nm in ("new","old"):
        r,n9,sb_ = FOM[nm]; i = np.searchsorted(r,rt,side="right")-1; out.append((n9[i],sb_[i]))
    print("   %-12.3f | %8.2f  (s<=%.4f)      | %8.2f  (s<=%.4f)      | %.2f"%(rt,out[0][0],out[0][1],out[1][0],out[1][1],out[0][0]/out[1][0]))
R_ = pickle.load(open("dkstudy/bdt_data.pkl","rb")); R_["fom"] = FOM; pickle.dump(R_,open("dkstudy/bdt_data.pkl","wb"))
