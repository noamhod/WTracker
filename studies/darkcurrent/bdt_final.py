### the dark-current BDT at one HT, background ALWAYS from data (Runs 934-939, foil out, beam on), base selection
### (chi2/dof open, no butterfly). four training setups:
###   data raw6, data raw6+chi2   : signal = Run943 (foil in)            <- the chosen scheme
###   MCsig raw6, MCsig raw6+chi2 : signal = signal-MC core particles (5/5 truth match), for comparison
### the MC is otherwise used only to EVALUATE: signal efficiency on the signal MC (core particles), background
### rejection on statistically independent data (Run940, beam off), cross-checked on the background MC
### (MCBoff ~ Run940, MCBon ~ Runs 936-939); Run934 and Runs 936-939 are also reported separately (out-of-fold).
### ALL efficiencies are w.r.t. the BASELINE POOL (base selection): for the MC core, the core particles crossing all
### 5 planes that the base selection finds; for any other sample, its base tracks.
### working points: the BDT cut alone keeping 95/90/75/50/20/15/10/5% of the baseline core pool; chi2/dof < 3 and
### the butterfly are applied AFTERWARDS, efficiencies (still w.r.t. the baseline) and rates quoted after each.
### folds: k = trigger (MC: event) number mod 5, per run. model k trains on the other 4 folds; training samples are
### scored out-of-fold (OOF), every other sample by the model of its own fold: one model per track, one score scale.
### usage: python dkstudy/bdt_final.py [HT]     (default 1500; writes dkstudy/bdt_final_HT<HT>.pkl)
import sys,json,pickle,numpy as np
sys.path.append('dkstudy/mc'); sys.path.append('dkstudy'); sys.path.append('.')
import bdt, table, cutflow as CF, darkkill as DK, evaluate, mceff
H = int(sys.argv[1]) if(len(sys.argv)>1) else 1500
NF = DK.NFOLD; fold = DK.fold; B = CF.B943
BKG = [934,936,937,938,939]; TGT = (0.95,0.90,0.75,0.50,0.20,0.15,0.10,0.05); C2 = CF.C2TAIL
FX = {"raw6":lambda d: d["X6"], "raw6+chi2":lambda d: np.column_stack([d["X6"],d["c2"]])}
SETUPS = [("data raw6","data","raw6"),("data raw6+chi2","data","raw6+chi2"),("MCsig raw6","mc","raw6"),("MCsig raw6+chi2","mc","raw6+chi2")]
def fin(d):
    d["X6"] = DK.raw6(d["T"]) if(len(d["T"])) else np.zeros((0,6)); d["c2"] = np.array([t["c2"] for t in d["T"]])
    d["bf"] = np.array([evaluate.in_btrfly(t,B) for t in d["T"]],bool); return d
def data(var,runs):
    T,G,R,ng,ngr = [],[],[],0,{}
    for r in runs:
        F = table.feats(var,r); t,g = CF.base_tracks(F); T += t; G.append(np.asarray(g)); R.append(np.full(len(t),r))
        ng += len(F["events"]); ngr[r] = len(F["events"])
    return fin(dict(T=T,G=np.concatenate(G),R=np.concatenate(R),ng=ng,ngr=ngr))
### MC: truth per particle (population, planes fired); signal labels: 0 core, >=1 broad, -1 not a 5/5 match
def mc(tag,feat,run,signal):
    F = pickle.load(open(f"dkstudy/feat/{feat}_{run}.pkl","rb")); sel = mceff.stage(F,CF.BASE,None)
    d = dict(T=[t for _,t in sel],G=np.array([i for i,_ in sel]),ng=len(F["events"]))
    if(signal):
        P = DK.pop_truth(f"data/e320_dkstudy/{tag}_misaligned_wbkg/runs/tree_Run{run}.root"); key,lab = [],[]
        for i,t in sel:
            dg,p = mceff.match(t); q = P.get((i,p))
            key.append((i,p) if(dg==5) else None); lab.append(q[0] if(dg==5 and q is not None) else -1)
        evs = {E["trg"] for E in F["events"]}
        d["key"],d["lab"] = key,np.array(lab)
        d["core5"] = {k for k,q in P.items() if q[0]==0 and len(q[1])==5 and k[0] in evs}
        d["broad5"] = {k for k,q in P.items() if q[0]>=1 and len(q[1])==5 and k[0] in evs}
    return fin(d)
def eff(D,m,pop=0):
    f = {k for k,x,l in zip(D["key"],m,D["lab"]) if x and (l==0 if pop==0 else l>=1)}
    return len(f)/len(D["core5"] if pop==0 else D["broad5"])
sfx = "" if(H==1500) else f"HT{H}"
S9 = data(f"HT{H}c",[943]); SB = data(f"BKG{H}",BKG); S0 = data(f"HT{H}",[940])
MS = mc("MC943v5",f"MC943v5{sfx}",60,True); MBoff = mc("MCBoff",f"MCBoff{sfx}",51,False); MBon = mc("MCBon",f"MCBon{sfx}",52,False)
SAMPLES = {"Run943":S9,"Runs934-939":SB,"Run940":S0,"MC sig":MS,"MC bkg off":MBoff,"MC bkg on":MBon}
### out-of-fold views of the training background, per beam condition
SUB = {"Run934":SB["R"]==934,"Runs936-939":SB["R"]!=934}
VIEW = dict(SAMPLES)
for nmv,msk in SUB.items():
    VIEW[nmv] = dict(X6=SB["X6"][msk],c2=SB["c2"][msk],bf=SB["bf"][msk],G=SB["G"][msk],
                     ng=sum(v for r,v in SB["ngr"].items() if (r==934)==(nmv=="Run934")))
core = MS["lab"]==0; one = np.ones(len(core),bool)
print(f"HT{H}: base tracks / good trigger (data) or / event (MC):  "+"  ".join(f"{k} {len(d['T'])/d['ng']:.3f}" for k,d in SAMPLES.items()))
print(f"MC sig: core baseline eff {100*eff(MS,one):.1f}%  broad {100*eff(MS,one,1):.1f}%,  base tracks: core {np.mean(core):.3f} broad {np.mean(MS['lab']>=1):.3f} other {np.mean(MS['lab']<0):.3f}")
### train on signal rows `use` of (Xs,Gs) vs (Xb,Gb); returns the fold models and the per-fold scores of both
def fit(Xs,Gs,use,Xb,Gb):
    ss = np.zeros(len(Xs)); sb = np.zeros(len(Xb)); models = []
    for k in range(NF):
        a,b = (fold(Gs)!=k)&use, fold(Gb)!=k
        X = np.vstack([Xs[a],Xb[b]]); y = np.r_[np.zeros(a.sum()),np.ones(b.sum())]
        m = bdt.model().fit(X,y,sample_weight=np.where(y==1,a.sum()/b.sum(),1.0)); models.append(m)
        t = fold(Gs)==k; ss[t] = m.predict_proba(Xs[t])[:,1]; sb[~b] = m.predict_proba(Xb[~b])[:,1]
    return models,ss,sb
def score(models,X,G):
    s = np.zeros(len(X))
    for j in range(NF):
        m = fold(G)==j
        if(m.any()): s[m] = models[j].predict_proba(X[m])[:,1]
    return s
def curve(sv,ext):
    best = {}
    for k,l,x,ok in zip(MS["key"],MS["lab"],sv,ext):
        if(l==0 and ok): best[k] = min(best.get(k,9.),x)
    return np.sort(np.array(list(best.values())))
RES = {}; MODELS = {}
for nm,sig,inp in SETUPS:
    fx = FX[inp]
    if(sig=="data"): models,ss,sb = fit(fx(S9),S9["G"],np.ones(len(S9["T"]),bool),fx(SB),SB["G"]); sc = {"Run943":ss}
    else:            models,ss,sb = fit(fx(MS),MS["G"],core,fx(SB),SB["G"]); sc = {"MC sig":ss}
    sc["Runs934-939"] = sb
    for k,d in SAMPLES.items():
        if(k not in sc): sc[k] = score(models,fx(d),d["G"])
    for nmv,msk in SUB.items(): sc[nmv] = sb[msk]
    MODELS[nm] = models
    print(f"\n================ {nm}  (signal = {'Run943' if sig=='data' else 'MC core'}, background = Runs 934-939)")
    print(f"AUC  Run943 vs 934-939 {bdt.auc(sc['Run943'],sb):.3f} | Run943 vs Run940 {bdt.auc(sc['Run943'],sc['Run940']):.3f} | MC core vs MC bkg on {bdt.auc(sc['MC sig'][core],sc['MC bkg on']):.3f}"
          f" | MC core vs Run940 {bdt.auc(sc['MC sig'][core],sc['Run940']):.3f}")
    c2ok = MS["c2"]<C2
    curves = {"BDT":curve(sc["MC sig"],one),"+chi2":curve(sc["MC sig"],c2ok),"+bfly":curve(sc["MC sig"],c2ok&MS["bf"])}
    npool = len(curves["BDT"]); base_eff = npool/len(MS["core5"]); base_broad = eff(MS,one,1)
    cut_at = lambda v,e: v[max(int(np.floor(e*npool))-1,0)]
    cuts = {e:cut_at(curves["BDT"],e) for e in TGT}
    rows = {}
    for e,c in cuts.items():
        st = {}
        for stage in ("BDT","+chi2","+bfly"):
            r = {}
            for k,d in VIEW.items():
                m = sc[k]<=c
                if(stage!="BDT"): m = m&(d["c2"]<C2)
                if(stage=="+bfly"): m = m&d["bf"]
                r[k] = (int(m.sum()),m.sum()/d["ng"],m.sum()/max(len(m),1))
                if(k=="MC sig"):
                    r["eff_core"] = eff(MS,m)/base_eff; r["eff_core_abs"] = eff(MS,m); r["eff_broad"] = eff(MS,m,1)/base_broad
            st[stage] = r
        rows[e] = st
    print(f"baseline pool: {npool} core particles = {100*base_eff:.1f}% of the {len(MS['core5'])} crossing all 5 planes; broad baseline {100*base_broad:.1f}%")
    print("working points (BDT alone, core efficiency w.r.t. the baseline pool): "+"  ".join(f"{100*e:.0f}% -> s<={c:.4f}" for e,c in cuts.items()))
    ST = ("BDT","+chi2","+bfly")
    for blk in (TGT[:4],TGT[4:]):
        print("%-34s"%"" + "".join("| %-30s"%f"WP {100*e:.0f}%: BDT  +chi2<3  +bfly" for e in blk))
        P = lambda lab,f,fmt: print("%-34s"%lab+"".join("| "+" ".join(fmt%f(e,s) for s in ST)+"      " for e in blk))
        P("MC core eff wrt baseline [%]",lambda e,s:100*rows[e][s]["eff_core"],"%8.2f")
        P("MC core eff overall [%]",lambda e,s:100*rows[e][s]["eff_core_abs"],"%8.2f")
        P("MC broad eff wrt baseline [%]",lambda e,s:100*rows[e][s]["eff_broad"],"%8.2f")
        for k in VIEW:
            if(k=="MC sig"): continue
            lab = k+(" (OOF)" if((k=="Run943" and sig=="data") or k in ("Runs934-939","Run934","Runs936-939")) else "")
            P(lab+" kept wrt baseline [%]",lambda e,s:100*rows[e][s][k][2],"%8.3f")
            P(lab+" /trig",lambda e,s:rows[e][s][k][1],"%8.4f")
            if(k!="Run943"): P("   (count)",lambda e,s:rows[e][s][k][0],"%8d")
        P("closure Run943/(MCsig+MCbkgon)",lambda e,s:rows[e][s]["Run943"][1]/(rows[e][s]["MC sig"][1]+rows[e][s]["MC bkg on"][1]),"%8.3f")
        print()
    RES[nm] = dict(scores=sc,cuts=cuts,rows=rows,base_eff=base_eff,npool=npool,ncore=len(MS["core5"]),curves=curves)
### chi2/dof: data vs MC, and how much the MC efficiency of the chi2 setups depends on the MC's chi2 scale
print("\n================ chi2/dof as an input")
med = lambda x: float(np.median(x))
r_sig = med(S9["c2"])/med(MS["c2"][core]); r_bkg = med(SB["c2"])/med(MBon["c2"])
print(f"median chi2/dof: Run943 {med(S9['c2']):.3f}  MC core {med(MS['c2'][core]):.3f} (ratio {r_sig:.3f});  934-939 {med(SB['c2']):.3f}  MC bkg on {med(MBon['c2']):.3f} (ratio {r_bkg:.3f})")
print(f"chi2/dof > {C2:g}: Run943 {100*np.mean(S9['c2']>C2):.2f}%  934-939 {100*np.mean(SB['c2']>C2):.2f}%  Run940 {100*np.mean(S0['c2']>C2):.2f}%  MC core {100*np.mean(MS['c2'][core]>C2):.2f}%  MC non-5/5 {100*np.mean(MS['c2'][MS['lab']<0]>C2):.2f}%")
X = np.column_stack([MS["X6"],MS["c2"]*r_sig])
for nm in ("data raw6+chi2","MCsig raw6+chi2"):
    R = RES[nm]; s_resc = score(MODELS[nm],X,MS["G"])
    print(f"{nm}: MC core efficiency (w.r.t. baseline) at its WPs, MC chi2 as is -> scaled to the data median: "+
          "  ".join(f"{100*e:.0f}%->{100*eff(MS,s_resc<=c)/R['base_eff']:.2f}%" for e,c in R["cuts"].items()))
for nm,_,_ in SETUPS:
    sc = RES[nm]["scores"]["MC sig"]; c = RES[nm]["cuts"][0.50]
    print(f"   {nm}: non-5/5 MC tracks kept at WP 50%: {(sc[MS['lab']<0]<=c).mean()*100:.2f}% (core {(sc[core]<=c).mean()*100:.2f}%)")
### data-only figure of merit (no MC): Run943 kept at a FIXED rate of the INDEPENDENT Run940, after chi2/dof<3
print("\ndata only: Run943 /trig at a fixed Run940 rate (chi2/dof<3)    "+"   ".join(f"{nm:>16s}" for nm,_,_ in SETUPS))
FOM = {}
for rt in (0.10,0.05,0.02,0.01,0.005,0.002):
    out = []
    for nm,_,_ in SETUPS:
        sc = RES[nm]["scores"]; s0 = np.sort(sc["Run940"][S0["c2"]<C2]); i = max(int(round(rt*S0["ng"]))-1,0)
        out.append(((sc["Run943"]<=s0[i])&(S9["c2"]<C2)).sum()/S9["ng"])
    FOM[rt] = out
    print(f"   Run940 {rt:.3f}/trig ({int(round(rt*S0['ng'])):4d} tracks):                "+"   ".join(f"{x:16.2f}" for x in out))
keep = lambda d: {k:d[k] for k in ("X6","c2","bf","ng","G","lab") if k in d}
pickle.dump(dict(H=H,res=RES,fom=FOM,samples={k:keep(d) for k,d in VIEW.items()}),open(f"dkstudy/bdt_final_HT{H}.pkl","wb"))
