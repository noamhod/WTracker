### the same fit as fit2pop.py, but the broad component is a MIXTURE of two gaussian sources (both reweighted
### from the one generous broad population of the fitting sample), and the core widths may narrow.
### params: f (broad share, generated), a (share of broad-1 in the broad), core widths (sx,sy,sv,su),
###         broad-1 and broad-2 (mx,sx,my,sy,mv,sv,mu,su) each.
### usage: DKCHI2=wide python dkstudy/mc/fit3pop.py
import sys,os,json,pickle,numpy as np
sys.path.append('dkstudy/mc'); sys.path.append('dkstudy'); sys.path.append('.')
import fit2pop as F2, bdt_nobf as N, mceff
from scipy.optimize import minimize
PC = F2.GEN["populations"][0]
C0 = [PC["origin_x_mm"],PC["origin_y_mm"],PC["aim_y_mm"],PC["aim_x_mm"]]     ### generated core [mean,sigma]: x y v u
G0,F0,gw = F2.G0,F2.F0,F2.gw
### the observables: the 7 engineered features AND the 6 raw track parameters - with the engineered ones only,
### yD was free and a broad source parked a bump at yD ~ +3 mm that Run943 does not have
RAWN = ["xD","yD","thx","thy","x0","y0"]
RAWB = [np.arange(-15,40.01,1.0),np.arange(-50,15.01,1.0),np.arange(-10,3.01,0.65),np.arange(22,46.01,1.0),
        np.arange(-10,12.01,0.25),np.arange(72,106.01,0.5)]
F2.BINS = F2.BINS+RAWB; F2.NAMES = F2.NAMES+RAWN
def X13(T): return np.column_stack([F2.V7(T),N.raw(T)[0]])
def ratio(tv,P0,p):
    r = np.ones(len(tv))
    for k in range(4): r *= gw(tv[:,k],P0[k][0],P0[k][1],p[2*k],p[2*k+1])
    return r
def unpack(p):
    f,a = p[0],p[1]
    core = [C0[0][0],p[2],C0[1][0],p[3],C0[2][0],p[4],C0[3][0],p[5]]
    return f,a,core,p[6:14],p[14:22]
def weights(p,pop,tv):
    f,a,core,b1,b2 = unpack(p); w = np.ones(len(pop)); c = pop==0; b = pop==1
    w[c] = (1-f)/(1-F0)*ratio(tv[c],C0,core)
    w[b] = f/F0*(a*ratio(tv[b],G0,b1)+(1-a)*ratio(tv[b],G0,b2))
    return w
### the core widths are FIXED at their tuned values (the source widths are degenerate - the window's MS
### dominates the back-extrapolation - and narrowing them only makes the weights spiky); the broad widths
### may not drop below 35% of the generated ones, and the effective sample must stay >= NEFF
NEFF = 15000
### DKSINGLE=1 forces one broad source (a = 1); DKOUT names the output (default fit3pop)
SINGLE = os.environ.get("DKSINGLE","0")=="1"; OUT = os.environ.get("DKOUT","fit3pop")
def bounds():
    B = [(0.02,0.95),((0.999,1.0) if SINGLE else (0.0,1.0))]+[(C0[k][1]*0.999,C0[k][1]) for k in range(4)]
    for _ in range(2):
        for k in range(4): B += [(G0[k][0]-2*G0[k][1],G0[k][0]+2*G0[k][1]),(0.35*G0[k][1],0.98*G0[k][1])]
    return B
def chi2(p,X,pop,tv,HD,per=False):
    w = weights(p,pop,tv); HM = F2.hists(X,w); tot = 0; parts = []
    neff = w.sum()**2/(w**2).sum(); pen = 1e4*max(0.,1.-neff/NEFF)**2
    for (hd,_),(hm,hm2) in zip(HD,HM):
        nd,nm = hd.sum(),hm.sum(); D,M = hd/nd,hm/max(nm,1e-12)
        c = ((D-M)**2/(hd/nd**2+hm2/max(nm,1e-12)**2+1e-12)).sum(); tot += c; parts.append(c)
    return (tot,parts) if per else tot+pen
if __name__=="__main__":
    P = F2.truth(F2.TREE)
    M = pickle.load(open("dkstudy/feat/MC943v2fit_20.pkl","rb")); sel = mceff.stage(M,N.base,None)
    T = [t for _,t in sel]; X = X13(T)
    pop = np.full(len(T),-1); tv = np.full((len(T),4),np.nan)
    for j,(i,t) in enumerate(sel):
        dg,pid = mceff.match(t)
        if(dg>=3 and (i,pid) in P): q = P[(i,pid)]; pop[j] = q[0]; tv[j] = q[1:5]
    ok = ~np.isnan(tv).any(1); X,pop,tv = X[ok],pop[ok],tv[ok]
    X943 = np.column_stack([N.F[943][0],N.F[943][1],N.R[943][0]]); HD = F2.hists(X943,np.ones(len(X943)))
    b1 = json.load(open("dkstudy/mc/fit2pop.json")); v3 = json.load(open("dkstudy/mc/fit3pop_v3.json"))
    b1v = b1["origin_x_mm"]+b1["origin_y_mm"]+b1["aim_y_mm"]+b1["aim_x_mm"]
    cw = [C0[k][1] for k in range(4)]
    ### the broad component is BEAM-LIKE in y (dispersive plane: yD near the core, a core-like y-aim) and broad in x
    bx1 = [8.7,8.8, -19.3,4.5, -2.1,3.0, -3.0,14.0]; bx2 = [13.3,3.2, -19.3,6.0, 1.4,2.5, -3.0,18.0]
    starts = [np.r_[0.55,1.0 if SINGLE else 0.85,cw,bx1,bx2],
              np.r_[0.45,1.0 if SINGLE else 0.70,cw,[9.0,8.0,-19.3,4.0,-2.0,3.5,-5.0,12.0],[12.0,4.0,-19.0,8.0,0.5,2.5,0.0,20.0]]]
    B = bounds(); best = None
    for s in starts:
        s = np.clip(s,[b[0] for b in B],[b[1] for b in B])
        r = minimize(chi2,s,args=(X,pop,tv,HD),method="Powell",bounds=B,options=dict(maxiter=60000,xtol=1e-3,ftol=1e-4))
        print("   start -> chi2 %.1f"%r.fun,flush=True)
        if(best is None or r.fun<best.fun): best = r
    p = best.x; tot,parts = chi2(p,X,pop,tv,HD,per=True); f,a,core,q1,q2 = unpack(p); w = weights(p,pop,tv)
    print(f"\nbest chi2 {tot:.1f} over {sum(len(b)-1 for b in F2.BINS)} bins (2-pop fit: {b1['chi2']:.1f}):  "+"  ".join(f"{n} {c:.0f}" for n,c in zip(F2.NAMES,parts)))
    print(f"broad generated fraction f = {f:.3f} (broad-1 share {a:.2f});  broad share of RECONSTRUCTED base tracks {w[pop==1].sum()/w.sum():.3f}")
    NMS = ("origin x","origin y","aim v (-lab x)","aim u (lab y)")
    for nm,q in (("core",core),("broad-1",q1),("broad-2",q2)):
        print(f"   {nm:8s} "+"   ".join(f"{n} N({q[2*k]:6.2f},{q[2*k+1]:5.2f})" for k,n in enumerate(NMS)))
    print(f"   effective sample {w.sum()**2/(w**2).sum():.0f} of {len(w)}")
    json.dump({"f":f,"a":a,"core":list(core),"broad1":list(q1),"broad2":list(q2),"chi2":tot,
               "broad_share_reco":float(w[pop==1].sum()/w.sum())},open(f"dkstudy/mc/{OUT}.json","w"),indent=2)
    np.savez(f"dkstudy/mc/{OUT}.npz",X=X,pop=pop,w=w,X943=X943)
