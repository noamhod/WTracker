### the SIGNAL model refit at HT1500: Run943 = core (fixed) + foil-induced broad (two sources at z = -1 mm, as
### fit4pop.py) + the measured background. the background is NOT fitted: its shape is the foil-out data
### (Runs 936-939 pooled, beam on like Run943) and its share is fixed by the measured rates,
### delta = rate(936-939) / rate(943) per good trigger. so the broad component no longer absorbs the dark current.
### fitting sample: MC943v2fit reconstructed at HT1500. 13 observables as before.
### usage: DKCHI2=wide python dkstudy/mc/fit5pop.py
import sys,json,pickle,numpy as np
sys.path.append('dkstudy/mc'); sys.path.append('dkstudy'); sys.path.append('.')
import fit2pop as F2, fit3pop as F3, fit4pop as F4, mceff, table, cutflow as CF
from scipy.optimize import minimize
def bkg_rate(var,runs):
    n = 0; ng = 0
    for r in runs:
        F = table.feats(var,r); T,_ = CF.base_tracks(F); n += len(T); ng += len(F["events"])
    return n/ng
def chi2(p,X,pop,tv,ln,HD,HB,delta,per=False):
    w = F4.weights(p,pop,tv,ln); HM = F2.hists(X,w); tot = 0; parts = []
    for (hd,_),(hm,hm2),(hb,_) in zip(HD,HM,HB):
        nd,nm,nb = hd.sum(),hm.sum(),hb.sum()
        D = hd/nd; M = (1-delta)*hm/max(nm,1e-12)+delta*hb/nb
        s2 = hd/nd**2+(1-delta)**2*hm2/max(nm,1e-12)**2+delta**2*hb/nb**2+1e-12
        c = ((D-M)**2/s2).sum(); tot += c; parts.append(c)
    neff = w.sum()**2/(w**2).sum(); pen = 1e4*max(0.,1.-neff/F3.NEFF)**2
    return (tot,parts) if per else tot+pen
if __name__=="__main__":
    P = F2.truth(F2.TREE)
    M = pickle.load(open("dkstudy/feat/MC943v2fitHT1500_20.pkl","rb")); sel = mceff.stage(M,CF.BASE,None)
    T = [t for _,t in sel]; X = F3.X13(T)
    pop = np.full(len(T),-1); tv = np.full((len(T),4),np.nan)
    for j,(i,t) in enumerate(sel):
        dg,pid = mceff.match(t)
        if(dg>=3 and (i,pid) in P): q = P[(i,pid)]; pop[j] = q[0]; tv[j] = q[1:5]
    ok = ~np.isnan(tv).any(1); X,pop,tv = X[ok],pop[ok],tv[ok]; ln = F4.lines(tv)
    T9,_ = CF.base_tracks(table.feats("HT1500c",943)); X943 = F3.X13(T9); HD = F2.hists(X943,np.ones(len(X943)))
    BR = [936,937,938,939]; TB = []
    for r in BR: TB += CF.base_tracks(table.feats("BKG1500",r))[0]
    XB = F3.X13(TB); HB = F2.hists(XB,np.ones(len(XB)))
    r9,rb = bkg_rate("HT1500c",[943]),bkg_rate("BKG1500",BR); delta = rb/r9
    print(f"fitting sample {len(X)} tracks; Run943 {len(X943)}; background template (936-939) {len(XB)}; "
          f"rates {r9:.3f} / {rb:.4f} per good trigger -> background share delta = {delta:.4f}")
    old = json.load(open("dkstudy/mc/fit4pop.json"))
    B = [(0.02,0.95),(0.0,1.0)]+[(-10,10),(0.5,8),(70,110),(2,20),(-8,2),(0.3,4),(25,45),(0.5,8)]*2
    s0 = np.clip(np.r_[old["f"],old["a"],old["broad1"],old["broad2"]],[b[0] for b in B],[b[1] for b in B])
    starts = [s0, np.r_[0.55,0.3, 0.0,2.0,75,5,0.5,2.0,30,3, 1.5,3.5,95,15,-4.0,1.5,37,4]]
    best = None
    for s in starts:
        r = minimize(chi2,s,args=(X,pop,tv,ln,HD,HB,delta),method="Powell",bounds=B,options=dict(maxiter=60000,xtol=1e-3,ftol=1e-4))
        print("   start -> chi2 %.1f"%r.fun,flush=True)
        if(best is None or r.fun<best.fun): best = r
    p = best.x; tot,parts = chi2(p,X,pop,tv,ln,HD,HB,delta,per=True); w = F4.weights(p,pop,tv,ln)
    ### the same model WITHOUT the background term, for comparison (= the v4 fit at HT1500)
    t0,_ = chi2(p,X,pop,tv,ln,HD,HB,0.0,per=True)
    print(f"\nbest chi2 {tot:.1f} over {sum(len(q)-1 for q in F2.BINS)} bins (same parameters without the background term: {t0:.1f}):  "
          +"  ".join(f"{n} {c:.0f}" for n,c in zip(F2.NAMES,parts)))
    bs = w[pop==1].sum()/w.sum()
    print(f"broad generated fraction f = {p[0]:.3f} (broad-1 share {p[1]:.2f}); broad share of the SIGNAL base tracks {bs:.3f}, "
          f"of all Run943 base tracks {(1-delta)*bs:.3f}; background {delta:.3f}")
    for nm,q in (("broad-1",p[2:10]),("broad-2",p[10:18])):
        print(f"   {nm}: x(z=-1) N({q[0]:.2f},{q[1]:.2f})  y(z=-1) N({q[2]:.2f},{q[3]:.2f})  thx N({q[4]:.2f},{q[5]:.2f}) mrad  thy N({q[6]:.2f},{q[7]:.2f}) mrad")
    print(f"   effective sample {w.sum()**2/(w**2).sum():.0f} of {len(w)}")
    json.dump({"f":p[0],"a":p[1],"broad1":list(p[2:10]),"broad2":list(p[10:18]),"chi2":tot,"zs":F4.ZS,"delta":delta,
               "broad_share_signal":float(bs)},open("dkstudy/mc/fit5pop.json","w"),indent=2)
    np.savez("dkstudy/mc/fit5pop.npz",X=X,pop=pop,w=w,X943=X943,XB=XB,delta=delta)
