### re-tune the MC beam CORE without regenerating: reweight every particle by the ratio of the new
### to the generated gaussian of its truth origin (x,y) and of its lab-x impact point on ALPIDE_0.
### the widths are scanned until the MC matches Run943 under the SAME tight BDT cuts, where Run943's
### broad (beam-induced, dark-like) component is mostly gone. the robust widths of the full sample
### were inflated by that component, which is why the first tune came out too broad.
### run with DKCHI2=wide after bdt_on_mc.py
import sys,json,pickle,itertools,numpy as np
sys.path.append('dkstudy/mc'); sys.path.append('dkstudy'); sys.path.append('.')
import bdt_nobf as N, mceff
G = json.load(open("dkstudy/mc/gen_MC943.json"))["populations"][0]
OX,OY,AV,AU = G["origin_x_mm"],G["origin_y_mm"],G["aim_y_mm"],G["aim_x_mm"]   ### generated [mean,sigma]
TREE = "data/e320_dkstudy/MC943_misaligned_wbkg/runs/tree_Run10.root"

### truth per (event,pid): origin x,y and the local v (= -lab x) and u (= lab y - ~90) on ALPIDE_0
def truth_pars(tree):
    import ROOT
    f = ROOT.TFile.Open(tree); t = f.Get("MyTree"); P = {}
    for i in range(t.GetEntries()):
        t.GetEntry(i)
        for d,p,vx,vy,u,v in zip(t.t_det,t.t_pid,t.t_vx,t.t_vy,t.t_xtrue,t.t_ytrue):
            if(p<0): continue
            q = P.setdefault((i,int(p)),[vx,vy,None,None,set()]); q[4].add(int(d))
            if(d==0): q[2] = v; q[3] = u
    return P
### N(x; m1,s1) / N(x; m0,s0)
def gw(x,m0,s0,s1,m1=None):
    m1 = m0 if(m1 is None) else m1
    return (s0/s1)*np.exp(-0.5*((x-m1)/s1)**2+0.5*((x-m0)/s0)**2)
def weights(V,sx,sy,sv,su,mu):
    return gw(V[:,0],OX[0],OX[1],sx)*gw(V[:,1],OY[0],OY[1],sy)*gw(V[:,2],AV[0],AV[1],sv)*gw(V[:,3],AU[0],AU[1],su,mu)
def wq(v,w,q):
    o = np.argsort(v); c = np.cumsum(w[o]); c /= c[-1]; return np.interp(q,c,v[o])
def wiqr(K,w): return np.array([(wq(K[:,j],w,0.75)-wq(K[:,j],w,0.25))/1.349 for j in range(K.shape[1])])

A = np.load("dkstudy/mc/bdt_on_mc.npz"); key = A["key"]; smc = A["smc"]
P = truth_pars(TREE)
M = pickle.load(open("dkstudy/feat/MC943_10.pkl","rb")); sel = mceff.stage(M,N.base,None)
kmc = N.raw([t for _,t in sel])[0]
ok = key[:,0]>=0
### per 5/5 track the truth of its particle; per 5-plane particle its truth (the denominator)
Vt = np.array([P[(a,b)][:4] for a,b in key[ok]],float)
all5 = [k for k,q in P.items() if len(q[4])==5 and q[2] is not None]
V5 = np.array([P[k][:4] for k in all5],float)
k943 = N.R[943][0][A["unseen"]]; s943 = A["s943"]
T50,T30 = np.quantile(s943,0.5),np.quantile(s943,0.3)
D50,D30 = wiqr(k943[s943<=T50],np.ones((s943<=T50).sum())),wiqr(k943[s943<=T30],np.ones((s943<=T30).sum()))
def score(*par):
    w = weights(Vt,*par); K = kmc[ok]; s = smc[ok]
    m50,m30 = s<=T50,s<=T30
    r = np.log(wiqr(K[m50],w[m50])/D50)**2+np.log(wiqr(K[m30],w[m30])/D30)**2
    return r.sum(),w
if __name__=="__main__":
    best = None
    for par in itertools.product((1.6,2.0,2.4),(1.5,2.0,2.5,3.0),(0.35,0.45,0.55),(8,11,15,20,27),(-6,-3,0,3)):
        r,_ = score(*par)
        if(best is None or r<best[0]): best = (r,par)
    r,PAR = best; sx,sy,sv,su,mu = PAR
    print(f"generated: origin sx {OX[1]} sy {OY[1]}, x-waist sv {AV[1]}, y-aim N({AU[0]},{AU[1]})  ->  best core: sx {sx} sy {sy} sv {sv} y-aim N({mu},{su})"
          f"  (metric {r:.3f}, untuned {score(OX[1],OY[1],AV[1],AU[1],AU[0])[0]:.3f})")
    _,w = score(*PAR); w5 = weights(V5,*PAR)
    print(f"   effective sample: tracks {w.sum()**2/(w**2).sum():.0f} of {len(w)},  particles {w5.sum()**2/(w5**2).sum():.0f} of {len(w5)}")
    np.savez("dkstudy/mc/reweight.npz",par=np.array(PAR),wtrk=w,ok=ok,w5=w5,all5=np.array(all5))
    NM = ["xD","yD","thx","thy","x0","y0"]; K = kmc[ok]; s = smc[ok]
    for nm,T,D in (("BDT@50%",T50,D50),("BDT@30%",T30,D30)):
        m = s<=T; print(f"   {nm} IQR 943/MC-reweighted: "+"  ".join(f"{n} {a:.2f}/{b:.2f}" for n,a,b in zip(NM,D,wiqr(K[m],w[m]))))

    ### the efficiency chain, untuned vs core-reweighted. a particle counts once, with its weight
    import table,evaluate
    W5 = {tuple(k):x for k,x in zip(all5,w5)}; S5w = w5.sum(); S5 = len(all5)
    B943 = table.butterfly(943,N.cfg); bf = A["bfmc"]; c2 = A["c2mc"]
    def eff(F,cuts,mask=None):
        sel2 = mceff.stage(M,cuts,B943); f = set()
        for j,(i,t) in enumerate(sel2):
            if(mask is not None and not mask[j]): continue
            dg,p = mceff.match(t)
            if(dg==5 and (i,p) in W5): f.add((i,p))
        return len(f)/S5, sum(W5[k] for k in f)/S5w
    W0 = dict(c2min=-1,c2max=1e30,maxcls=99,geo=False,tunnel=False,shared=False,btrfly=False)
    print("\n%-36s %10s %12s"%("efficiency per 5-plane particle","untuned","core-tuned"))
    for nm,cuts,mask in (("ok fit, no cuts",W0,None),("+maxcls<=4, geo",dict(W0,maxcls=4,geo=True),None),("base (chi2 open)",N.base,None),
                         ("base + chi2/dof 0.2-0.7",dict(N.base,c2min=0.2,c2max=0.7),None),("base + butterfly",dict(N.base,btrfly=True),None),
                         ("base + chi2/dof 0.2-0.7 + butterfly",dict(N.base,c2min=0.2,c2max=0.7,btrfly=True),None)):
        a,b = eff(M,cuts,mask); print("%-36s %9.1f%% %11.1f%%"%(nm,100*a,100*b))
    for E in (0.9,0.8,0.7,0.6,0.5):
        t = np.quantile(s943,E)
        a,b = eff(M,N.base,smc<=t); print("%-36s %9.1f%% %11.1f%%"%(f"base + BDT @ {100*E:.0f}% of Run943",100*a,100*b))
    t = np.quantile(s943,0.8); a,b = eff(M,N.base,(smc<=t)&bf); print("%-36s %9.1f%% %11.1f%%"%("base + BDT @ 80% + butterfly",100*a,100*b))
