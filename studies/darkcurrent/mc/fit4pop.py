### the broad component parametrised where its tracks are SIMPLE - at the tracker: gaussian x, y at a source
### plane just upstream of the window (z = -1 mm) and gaussian angles, all independent. the dipole-exit
### parametrisation (origin + aim at ALPIDE_0) had to fight the chip acceptance in y and made a yD bump/tails.
### the fitting sample is reweighted: its truth (origin x,y at the dipole exit, impact v,u on ALPIDE_0) maps
### LINEARLY onto (x,y at z=-1, thx, thy), so the generated density in the new variables is the generated
### gaussians times a constant Jacobian. core fixed (reweight.py); two broad sources; 13 observables.
### usage: DKCHI2=wide python dkstudy/mc/fit4pop.py
import sys,os,json,pickle,numpy as np
sys.path.append('dkstudy/mc'); sys.path.append('dkstudy'); sys.path.append('.')
import fit2pop as F2, fit3pop as F3, bdt_nobf as N, mceff
from scipy.optimize import minimize
ZO,ZL0,ZS = -3032.155,124.8,-1.0                  ### dipole exit, ALPIDE_0, the broad source plane [mm]
CX,CY = 0.07,89.68                                ### lab x = CX - v, lab y = CY + u on ALPIDE_0 (thetaz=+90)
G0,F0,C0 = F2.G0,F2.F0,F3.C0
def lines(tv):
    ### truth (vx,vy,v,u) -> (x,y at ZS, thx,thy [mrad])
    xa,ya = CX-tv[:,2],CY+tv[:,3]; L = ZL0-ZO
    tx,ty = (xa-tv[:,0])/L,(ya-tv[:,1])/L
    return np.column_stack([tv[:,0]+tx*(ZS-ZO),tv[:,1]+ty*(ZS-ZO),tx*1e3,ty*1e3])
def npdf(x,m,s): return np.exp(-0.5*((x-m)/s)**2)/s
def weights(p,pop,tv,ln):
    f,a = p[0],p[1]; w = np.ones(len(pop)); c = pop==0; b = pop==1
    w[c] = (1-f)/(1-F0)
    ### generated density of the broad truth in its own variables (the Jacobian to the new ones is constant)
    g = np.ones(b.sum())
    for k in range(4): g *= npdf(tv[b,k],G0[k][0],G0[k][1])
    t1 = np.ones(b.sum()); t2 = np.ones(b.sum())
    for k in range(4): t1 *= npdf(ln[b,k],p[2+2*k],p[3+2*k]); t2 *= npdf(ln[b,k],p[10+2*k],p[11+2*k])
    r = (a*t1+(1-a)*t2)/g
    w[b] = f/F0*r/np.mean(r)                       ### normalised so the broad keeps its generated share
    return w
def chi2(p,X,pop,tv,ln,HD,per=False):
    w = weights(p,pop,tv,ln); HM = F2.hists(X,w); tot = 0; parts = []
    for (hd,_),(hm,hm2) in zip(HD,HM):
        nd,nm = hd.sum(),hm.sum(); D,M = hd/nd,hm/max(nm,1e-12)
        c = ((D-M)**2/(hd/nd**2+hm2/max(nm,1e-12)**2+1e-12)).sum(); tot += c; parts.append(c)
    neff = w.sum()**2/(w**2).sum(); pen = 1e4*max(0.,1.-neff/F3.NEFF)**2
    return (tot,parts) if per else tot+pen
if __name__=="__main__":
    P = F2.truth(F2.TREE)
    M = pickle.load(open("dkstudy/feat/MC943v2fit_20.pkl","rb")); sel = mceff.stage(M,N.base,None)
    T = [t for _,t in sel]; X = F3.X13(T)
    pop = np.full(len(T),-1); tv = np.full((len(T),4),np.nan)
    for j,(i,t) in enumerate(sel):
        dg,pid = mceff.match(t)
        if(dg>=3 and (i,pid) in P): q = P[(i,pid)]; pop[j] = q[0]; tv[j] = q[1:5]
    ok = ~np.isnan(tv).any(1); X,pop,tv = X[ok],pop[ok],tv[ok]; ln = lines(tv)
    b = pop==1
    print("generated broad in the new variables (x, y at z=-1, thx, thy): mean",ln[b].mean(0).round(2)," std",ln[b].std(0).round(2))
    X943 = np.column_stack([N.F[943][0],N.F[943][1],N.R[943][0]]); HD = F2.hists(X943,np.ones(len(X943)))
    ### broad-1: broad in x (the dark-current-like band), beam-like angles; broad-2: wider angles
    B = [(0.02,0.95),(0.0,1.0)]+[(-10,10),(0.5,8),(70,110),(2,20),(-8,2),(0.3,4),(25,45),(0.5,8)]*2
    starts = [np.r_[0.55,0.8, 1.5,3.5,88,9,-3.6,1.6,34,3.5, 1.5,4.5,88,9,-3.6,2.5,34,6],
              np.r_[0.45,0.6, 1.8,3.8,86,10,-3.6,1.7,33.5,3.3, 0.5,2.5,90,8,-3.2,1.2,35,5]]
    best = None
    for s in starts:
        r = minimize(chi2,s,args=(X,pop,tv,ln,HD),method="Powell",bounds=B,options=dict(maxiter=60000,xtol=1e-3,ftol=1e-4))
        print("   start -> chi2 %.1f"%r.fun,flush=True)
        if(best is None or r.fun<best.fun): best = r
    p = best.x; tot,parts = chi2(p,X,pop,tv,ln,HD,per=True); w = weights(p,pop,tv,ln)
    print(f"\nbest chi2 {tot:.1f} over {sum(len(q)-1 for q in F2.BINS)} bins (previous best, dipole-exit parametrisation: 9495):  "
          +"  ".join(f"{n} {c:.0f}" for n,c in zip(F2.NAMES,parts)))
    print(f"broad generated fraction f = {p[0]:.3f} (broad-1 share {p[1]:.2f});  broad share of RECONSTRUCTED base tracks {w[pop==1].sum()/w.sum():.3f}")
    for nm,q in (("broad-1",p[2:10]),("broad-2",p[10:18])):
        print(f"   {nm}: x(z=-1) N({q[0]:.2f},{q[1]:.2f})  y(z=-1) N({q[2]:.2f},{q[3]:.2f})  thx N({q[4]:.2f},{q[5]:.2f}) mrad  thy N({q[6]:.2f},{q[7]:.2f}) mrad")
    print(f"   effective sample {w.sum()**2/(w**2).sum():.0f} of {len(w)}")
    json.dump({"f":p[0],"a":p[1],"broad1":list(p[2:10]),"broad2":list(p[10:18]),"chi2":tot,"zs":ZS,
               "broad_share_reco":float(w[pop==1].sum()/w.sum())},open("dkstudy/mc/fit4pop.json","w"),indent=2)
    np.savez("dkstudy/mc/fit4pop.npz",X=X,pop=pop,w=w,X943=X943)
