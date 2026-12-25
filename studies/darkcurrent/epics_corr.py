### Run940: does any per-trigger quantity predict the dark-current tracks? per good trigger: base tracks
### (chi2 open), tracks surviving the tight dark-kill cut (core-vs-940 BDT at 20% core efficiency, HT1250,
### out-of-fold), and the cluster occupancy; against every varying PV and the pulse classes.
import sys,pickle,numpy as np
sys.path.append('dkstudy/mc'); sys.path.append('dkstudy'); sys.path.append('.')
import epics, table, evaluate, cutflow as CF
from scipy.stats import spearmanr
F = table.feats("HT1250",940); trgs = [E["trg"] for E in F["events"]]
nb = np.array([len(evaluate.select_event(E,CF.BASE,None)) for E in F["events"]])
nc = np.array([np.mean([E["ncls"][d] for d in E["ncls"]]) for E in F["events"]])
par = np.array([E["par"] for E in F["events"]]); shut = np.array([E["shut"] for E in F["events"]])
### tight: the darkkill OOF scores at the 20%-core-efficiency cut, mapped back to triggers
R = pickle.load(open("dkstudy/darkkill_MC943v3.pkl","rb"))[1250]
T0,G0 = CF.base_tracks(F); s0 = R["s0"]; c20 = R["c20"]; assert len(s0)==len(G0)
cut = [r for r in R["rows"] if(not r[0] and abs(r[1]-0.20)<1e-9)]
import darkkill as DK
best = {}
for k,l,s,e in zip(R["key"],R["lab"],R["sm"],R["c2m"]<3):
    if(l==0 and e): best[k] = min(best.get(k,9.),s)
v = np.sort(np.array(list(best.values()))); t20 = v[int(0.20*R["ncore"])-1]
tight = (s0<=t20)&(c20<3)
nt = np.zeros(len(trgs)); idx = {g:i for i,g in enumerate(trgs)}
for g,x in zip(G0,tight):
    if(x): nt[idx[g]] += 1
print(f"Run940 good triggers {len(trgs)}: base tracks/trig mean {nb.mean():.3f} var {nb.var():.3f} (Poisson -> var=mean);  tight {nt.mean():.4f} var {nt.var():.4f};  ncls {nc.mean():.1f}")
print("   fraction of base tracks in the busiest 10%% of triggers: %.2f (Poisson expectation ~%.2f)"%(np.sort(nb)[::-1][:len(nb)//10].sum()/nb.sum(),
      np.sort(np.random.default_rng(0).poisson(nb.mean(),len(nb)))[::-1][:len(nb)//10].sum()/(nb.mean()*len(nb))))
print("\nby pulse class:")
for nm,a in (("parity",par),("shutter (realpid%20)",shut)):
    vals = np.unique(a)
    if(len(vals)<=4): print("   %-22s "%nm+"  ".join(f"{v}: {nb[a==v].mean():.3f}/trig base, {nt[a==v].mean():.4f} tight (n={int((a==v).sum())})" for v in vals))
    else: print("   %-22s base/trig by value: "%nm+" ".join(f"{nb[a==v].mean():.2f}" for v in vals)+f"   (n per value ~{len(a)//len(vals)})")
trg,pv = epics.read_pvs(940); row = {g:i for i,g in enumerate(trg)}; ii = np.array([row[g] for g in trgs])
print("\nSpearman correlation with the per-trigger counts (|rho| > 0.05 is ~3 sigma here):")
print("   %-28s %8s %8s %8s"%("PV","base","tight","ncls"))
res = []
for k in epics.varying(pv):
    x = pv[k][ii]; ok = np.isfinite(x)
    if(ok.sum()<100): continue
    r = [spearmanr(x[ok],y[ok])[0] for y in (nb,nt,nc)]; res.append((k,*r))
for k,a,b,c in sorted(res,key=lambda q:-abs(q[1])): print("   %-28s %+8.3f %+8.3f %+8.3f"%(k,a,b,c))
np.savez("dkstudy/epics_corr_940.npz",trg=np.array(trgs),nb=nb,nt=nt,nc=nc,par=par,shut=shut)
