### the dark-current source for the background MC, fitted to Run940 (HT1500, base selection, chi2 open) by
### reweighting the generous fitting sample (gen_MCBfit.json) on its truth: origin x,y at z = -1 mm and the
### generated angles. target per component: thx, thy gaussian; x = N(mx,sx) + kx (thx - mtx), same in y
### (a 2D gaussian per transverse plane - Run940 has corr(y,thy) = 0.44 at z = -1). one or two components.
### observables: the same 13 as the signal fit (7 engineered + 6 raw). shape only; the rate is tuned later.
### usage: DKCHI2=wide python dkstudy/mc/fitdark.py
import sys,json,pickle,numpy as np
sys.path.append('dkstudy/mc'); sys.path.append('dkstudy'); sys.path.append('.')
import fit2pop as F2, fit3pop as F3, mceff, table, cutflow as CF
from scipy.optimize import minimize
GEN = json.load(open("dkstudy/mc/gen_MCBfit.json")); PG = GEN["populations"][0]
GM = [PG["origin_x_mm"],PG["origin_y_mm"],[PG["theta_x_rad"][0]*1e3,PG["theta_x_rad"][1]*1e3],[PG["theta_y_rad"][0]*1e3,PG["theta_y_rad"][1]*1e3]]
TREE = "data/e320_dkstudy/MCBfit_misaligned_wbkg/runs/tree_Run50.root"
NEFF = 15000
PN = ["mx","sx","my","sy","mtx","stx","mty","sty","kx","ky"]
def truth(tree):
    import ROOT
    f = ROOT.TFile.Open(tree); t = f.Get("MyTree"); P = {}
    for i in range(t.GetEntries()):
        t.GetEntry(i)
        for p,vx,vy,tx,ty in zip(t.t_pid,t.t_vx,t.t_vy,t.t_thx,t.t_thy):
            if(p>=0 and (i,int(p)) not in P): P[(i,int(p))] = (vx,vy,tx*1e3,ty*1e3)
    return P
def npdf(x,m,s): return np.exp(-0.5*((x-m)/s)**2)/s
def comp(q,tv):
    mx,sx,my,sy,mtx,stx,mty,sty,kx,ky = q
    return (npdf(tv[:,2],mtx,stx)*npdf(tv[:,3],mty,sty)*npdf(tv[:,0]-kx*(tv[:,2]-mtx),mx,sx)*npdf(tv[:,1]-ky*(tv[:,3]-mty),my,sy))
def weights(p,tv,g,ncomp):
    if(ncomp==1): r = comp(p[:10],tv)
    else: r = p[0]*comp(p[1:11],tv)+(1-p[0])*comp(p[11:21],tv)
    r = r/g; return r/np.mean(r)
def chi2(p,X,tv,g,HD,ncomp,per=False):
    w = weights(p,tv,g,ncomp); HM = F2.hists(X,w); tot = 0; parts = []
    for (hd,_),(hm,hm2) in zip(HD,HM):
        nd,nm = hd.sum(),hm.sum(); D,M = hd/nd,hm/max(nm,1e-12)
        c = ((D-M)**2/(hd/nd**2+hm2/max(nm,1e-12)**2+1e-12)).sum(); tot += c; parts.append(c)
    neff = w.sum()**2/(w**2).sum(); pen = 1e4*max(0.,1.-neff/NEFF)**2
    return (tot,parts,neff) if per else tot+pen
def bounds1():
    B = []
    for k in range(4): B += [(GM[k][0]-2*GM[k][1],GM[k][0]+2*GM[k][1]),(0.1*GM[k][1],0.98*GM[k][1])]
    return B+[(-6,6),(-6,6)]
def show(q):
    return "  ".join(f"{n} {v:.3f}" for n,v in zip(PN,q))
if __name__=="__main__":
    P = truth(TREE)
    M = pickle.load(open("dkstudy/feat/MCBfit_50.pkl","rb")); sel = mceff.stage(M,CF.BASE,None)
    T = [t for _,t in sel]; X = F3.X13(T); tv = np.full((len(T),4),np.nan)
    for j,(i,t) in enumerate(sel):
        dg,pid = mceff.match(t)
        if(dg>=3 and (i,pid) in P): tv[j] = P[(i,pid)]
    ok = ~np.isnan(tv).any(1)
    print(f"fitting sample: {len(T)} base tracks in {len(M['events'])} events, {ok.mean()*100:.1f}% truth-matched (>=3 planes)")
    X,tv = X[ok],tv[ok]
    g = np.ones(len(tv))
    for k in range(4): g *= npdf(tv[:,k],GM[k][0],GM[k][1])
    T0,_ = CF.base_tracks(table.feats("HT1500",940)); X940 = F3.X13(T0); HD = F2.hists(X940,np.ones(len(X940)))
    print(f"Run940: {len(X940)} base tracks")
    B1 = bounds1()
    s1 = np.r_[2.1,3.1, 82.3,6.6, -3.7,2.15, 33.6,3.8, 0.0,0.85]
    r1 = minimize(chi2,s1,args=(X,tv,g,HD,1),method="Powell",bounds=B1,options=dict(maxiter=40000,xtol=1e-3,ftol=1e-4))
    c1,p1,n1 = chi2(r1.x,X,tv,g,HD,1,per=True)
    print(f"\none component: chi2 {c1:.1f} over {sum(len(b)-1 for b in F2.BINS)} bins, Neff {n1:.0f}\n   {show(r1.x)}")
    print("   per observable: "+"  ".join(f"{n} {c:.0f}" for n,c in zip(F2.NAMES,p1)))
    ### two components: start from the single one plus a wider tail component
    q = r1.x.copy(); q2 = q.copy(); q2[[1,3,5,7]] = np.minimum(q[[1,3,5,7]]*1.8,[0.97*GM[k][1] for k in range(4)])
    s2 = np.r_[0.8,q,q2]; B2 = [(0.05,0.95)]+B1+B1
    r2 = minimize(chi2,s2,args=(X,tv,g,HD,2),method="Powell",bounds=B2,options=dict(maxiter=80000,xtol=1e-3,ftol=1e-4))
    c2,p2,n2 = chi2(r2.x,X,tv,g,HD,2,per=True)
    print(f"\ntwo components: chi2 {c2:.1f}, Neff {n2:.0f}, share of comp-1 (generated) {r2.x[0]:.3f}\n   1: {show(r2.x[1:11])}\n   2: {show(r2.x[11:21])}")
    print("   per observable: "+"  ".join(f"{n} {c:.0f}" for n,c in zip(F2.NAMES,p2)))
    two = c2<0.8*c1
    comps = ([dict(zip(PN,r2.x[1:11]),w=r2.x[0]),dict(zip(PN,r2.x[11:21]),w=1-r2.x[0])] if two else [dict(zip(PN,r1.x),w=1.0)])
    print(f"\nkept: {'two' if two else 'one'} component(s)")
    json.dump({"comps":comps,"chi2_one":c1,"chi2_two":c2,"zs":-1.0},open("dkstudy/mc/fitdark.json","w"),indent=2)
    w = weights(r2.x,tv,g,2) if two else weights(r1.x,tv,g,1)
    np.savez("dkstudy/mc/fitdark.npz",X=X,w=w,X940=X940)
