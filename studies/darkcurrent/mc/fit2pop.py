### fit the Run943 mixture: core (fixed, from reweight.py) + a broad beam-induced population, by reweighting
### the generous broad population of the fitting sample on its truth (origin x,y and ALPIDE_0 impact u,v)
### and its generated fraction f, to Run943's 7 kinematic BDT inputs (HT1250, base selection, chi2 open).
### usage: DKCHI2=wide python dkstudy/mc/fit2pop.py
import sys,json,pickle,numpy as np
sys.path.append('dkstudy/mc'); sys.path.append('dkstudy'); sys.path.append('.')
import bdt_nobf as N, mceff
from scipy.optimize import minimize
GEN = json.load(open("dkstudy/mc/gen_MC943v2_fit.json")); PB = GEN["populations"][1]
G0 = [PB["origin_x_mm"],PB["origin_y_mm"],PB["aim_y_mm"],PB["aim_x_mm"]]   ### generated broad [mean,sigma]: x y v u
F0 = PB["weight"]/sum(p["weight"] for p in GEN["populations"])
TREE = "data/e320_dkstudy/MC943v2fit_misaligned_wbkg/runs/tree_Run20.root"
NAMES = ["d2","u_x","u_y","z_thx","z_thy","z_x0","z_y0"]
BINS = [np.r_[np.arange(0,10,0.5),np.arange(10,61,2.5)]]+[np.arange(-8,8.01,0.25)]*2+[np.arange(-6,6.01,0.25)]*4

### truth per (event,pid): population, origin x,y, ALPIDE_0 local v (= -lab x) and u (= lab y - ~90)
def truth(tree):
    import ROOT
    f = ROOT.TFile.Open(tree); t = f.Get("MyTree"); P = {}
    for i in range(t.GetEntries()):
        t.GetEntry(i)
        for d,p,pp,vx,vy,u,v in zip(t.t_det,t.t_pid,t.t_pop,t.t_vx,t.t_vy,t.t_xtrue,t.t_ytrue):
            if(p<0): continue
            q = P.setdefault((i,int(p)),[int(pp),vx,vy,np.nan,np.nan,set()]); q[5].add(int(d))
            if(d==0): q[3] = v; q[4] = u
    return P
def V7(T):
    K,P,_,_ = N.feats_from(*N.raw(T)); return np.column_stack([K,P])
def hists(X,w):
    out = []
    for j,b in enumerate(BINS):
        x = np.clip(X[:,j],b[0]+1e-9,b[-1]-1e-9)
        h,_ = np.histogram(x,b,weights=w); h2,_ = np.histogram(x,b,weights=w*w); out.append((h,h2))
    return out
def gw(x,m0,s0,m1,s1): return (s0/s1)*np.exp(-0.5*((x-m1)/s1)**2+0.5*((x-m0)/s0)**2)
### p = f, (mx,sx), (my,sy), (mv,sv), (mu,su) of the broad population
def weights(p,pop,tv):
    f = p[0]; w = np.ones(len(pop))
    c = pop==0; b = pop==1
    w[c] = (1-f)/(1-F0)
    r = np.full(b.sum(),f/F0)
    for k in range(4):
        r *= gw(tv[b,k],G0[k][0],G0[k][1],p[1+2*k],p[2+2*k])
    w[b] = r
    return w
def chi2(p,X,pop,tv,HD,per=False):
    for k in range(4):
        if(not (0.05<p[2+2*k]<0.97*G0[k][1])): return 1e9
    if(not (0.01<p[0]<0.95)): return 1e9
    w = weights(p,pop,tv); HM = hists(X,w); tot = 0; parts = []
    for (hd,_),(hm,hm2) in zip(HD,HM):
        nd,nm = hd.sum(),hm.sum(); D,M = hd/nd,hm/nm
        s2 = hd/nd**2+hm2/nm**2+1e-12; c = ((D-M)**2/s2).sum(); tot += c; parts.append(c)
    return (tot,parts) if per else tot

if __name__=="__main__":
    P = truth(TREE)
    M = pickle.load(open("dkstudy/feat/MC943v2fit_20.pkl","rb")); sel = mceff.stage(M,N.base,None)
    T = [t for _,t in sel]; X = V7(T)
    pop = np.full(len(T),-1); tv = np.full((len(T),4),np.nan)
    for j,(i,t) in enumerate(sel):
        dg,pid = mceff.match(t)
        if(dg>=3 and (i,pid) in P):
            q = P[(i,pid)]; pop[j] = q[0]; tv[j] = q[1:5]
    ok = ~((pop==1)&np.isnan(tv).any(1)); X,pop,tv = X[ok],pop[ok],tv[ok]
    print(f"MC base tracks {len(X)}: core {np.mean(pop==0):.3f}  broad {np.mean(pop==1):.3f}  unmatched {np.mean(pop==-1):.3f}")
    X943 = np.column_stack([N.F[943][0],N.F[943][1]]); HD = hists(X943,np.ones(len(X943)))
    p0 = np.array([0.35, 13.4,4.5, -18.8,6.5, -1.7,3.9, -4.0,14.0])
    print("start chi2 %.0f"%chi2(p0,X,pop,tv,HD))
    best = None
    for start in (p0, np.array([0.5,13.4,6,-18.8,8,-1.7,5.5,-4,20]), np.array([0.25,12.5,3,-19.2,4,-0.9,2.5,-3,12])):
        r = minimize(chi2,start,args=(X,pop,tv,HD),method="Nelder-Mead",options=dict(maxiter=4000,maxfev=6000,xatol=1e-3,fatol=1e-2))
        print("   from %s -> chi2 %.1f"%(np.round(start,2),r.fun))
        if(best is None or r.fun<best.fun): best = r
    p = best.x; tot,parts = chi2(p,X,pop,tv,HD,per=True)
    nb = sum(len(b)-1 for b in BINS)
    print(f"\nbest chi2 {tot:.1f} over {nb} bins:  "+"  ".join(f"{n} {c:.0f}" for n,c in zip(NAMES,parts)))
    w = weights(p,pop,tv)
    print(f"broad: generated fraction f = {p[0]:.3f};  share of RECONSTRUCTED base tracks {w[pop==1].sum()/w.sum():.3f}")
    for k,nm in enumerate(("origin x","origin y","aim v (-lab x)","aim u (lab y)")):
        print(f"   {nm:16s} N({p[1+2*k]:7.2f}, {p[2+2*k]:5.2f})   [generated N({G0[k][0]}, {G0[k][1]})]")
    print(f"   effective sample: {w.sum()**2/(w**2).sum():.0f} of {len(w)} tracks")
    json.dump({"f":p[0],"origin_x_mm":[p[1],p[2]],"origin_y_mm":[p[3],p[4]],"aim_y_mm":[p[5],p[6]],"aim_x_mm":[p[7],p[8]],
               "chi2":tot,"nbins":nb,"broad_share_reco":float(w[pop==1].sum()/w.sum())},open("dkstudy/mc/fit2pop.json","w"),indent=2)
    np.savez("dkstudy/mc/fit2pop.npz",X=X,pop=pop,w=w,X943=X943)
