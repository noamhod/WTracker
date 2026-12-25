### cut flow at HT 1000 / 1250 / 1500:  baseline (no chi2, no butterfly) -> BDT -> chi2/dof tail -> butterfly
### for Run943 and Run940 (tracks per good trigger) and for the core-tuned Run943-like MC (efficiency per
### particle crossing all 5 planes, and 5/5 purity).
### the Hough grid sculpts the reconstructed beam core differently at every binning (the thetaxz cell is ~the
### width of the core), so a BDT calibrated at one HT does not transfer: everything is redone PER HT -
### the ellipse/loci/z calibration on that HT's Run943, and a V5 BDT trained on that HT's Run943 + Run940.
### Run943 = the same first 2000 triggers at every HT. folds are made BY TRIGGER, every data track is
### scored by a model that never saw its trigger; the MC is scored by the mean of the 5 fold models.
### the BDT cut keeps 80% (or 70%) of that HT's Run943 baseline.
import sys,pickle,numpy as np
sys.path.append('dkstudy/mc'); sys.path.append('dkstudy'); sys.path.append('.')
import bdt, knn, locus, table, evaluate, mceff
from tracker_lib import config
config.Config('dkstudy/conf/HT1250_940.txt'); cfg = config.Config().map
DETS = bdt.DETS
BASE = dict(c2min=-1,c2max=1e30,maxcls=4,btrfly=False)
C2TAIL = 3.0                                  ### keeps 99.8% of genuine MC tracks, ~75% of MC fakes go
NFOLD = 5; fold = lambda g: np.asarray(g)%NFOLD
B943 = table.butterfly(943,cfg); B940 = table.butterfly(940,cfg)
RW = np.load("dkstudy/mc/reweight.npz")
W5 = {tuple(k):x for k,x in zip(RW["all5"],RW["w5"]) if k[0]<600}; S5 = sum(W5.values())

def base_tracks(F):
    T,G = [],[]
    for E in F["events"]:
        for t in evaluate.select_event(E,BASE,None): T.append(t); G.append(E["trg"])
    return T,np.array(G)
### xD yD thx thy x0 y0 | per-plane (n,nx,ny) | chi2/dof
def raw(T):
    k = np.array([[t["rD"][0],t["rD"][1],t["thx"]*1e3,t["thy"]*1e3,t["r0"][0],t["r0"][1]] for t in T])
    cl = np.array([[t["cl"][d][q] for d in DETS for q in (4,5)] for t in T],float)
    return k,cl,np.array([t["c2"] for t in T])
def calibrate(k):
    c,Si = knn.robust_cov(k[:,:4])
    Py = locus.calib_profile(k,3,1,np.arange(20,48,0.5)); Px = locus.calib_profile(k,2,0,np.arange(-12,4,0.25))
    m = np.median(k,axis=0); w = 0.5*(np.percentile(k,84,axis=0)-np.percentile(k,16,axis=0))
    return c,Si,Px,Py,m,w
### V5: d2, u_x, u_y, z(thx), z(thy), z(x0), z(y0), chi2/dof, per-plane nx,ny
def V5(R,cal):
    k,cl,x2 = R; c,Si,Px,Py,m,w = cal
    d2 = np.einsum('ij,jk,ik->i',k[:,:4]-c,Si,k[:,:4]-c)
    return np.column_stack([d2,locus.resid(k,2,0,Px),locus.resid(k,3,1,Py),(k[:,2]-m[2])/w[2],(k[:,3]-m[3])/w[3],
                            (k[:,4]-m[4])/w[4],(k[:,5]-m[5])/w[5],x2,cl])
def sample(T,G,B):
    return dict(T=T,G=G,c2=np.array([t["c2"] for t in T]),bf=np.array([evaluate.in_btrfly(t,B) for t in T]))
def mc_sample(H):
    F = pickle.load(open("dkstudy/feat/"+("MC943_10.pkl" if H==1250 else f"MC943HT{H}_10.pkl"),"rb"))
    F = {"events":[E for E in F["events"] if E["trg"]<600]}
    sel = mceff.stage(F,BASE,None); T = [t for _,t in sel]
    D = sample(T,None,B943)
    D["key"] = [(i,mceff.match(t)[1]) if(mceff.match(t)[0]==5) else None for i,t in sel]
    return D
def stages(D,cut):
    one = np.ones(len(D["s"]),bool); b = D["s"]<=cut; c = b&(D["c2"]<C2TAIL)
    return [("baseline (no chi2, no butterfly)",one),("+ BDT",b),(f"+ chi2/dof < {C2TAIL:g}",c),("+ butterfly",c&D["bf"])]
def mc_eff(D,m):
    f = {k for k,x in zip(D["key"],m) if x and k is not None}
    return sum(W5.get(k,0.) for k in f)/S5, sum(1 for k,x in zip(D["key"],m) if x and k is not None)/max(m.sum(),1)

if __name__=="__main__":
    out = {}; rows = {}
    for H in (1000,1250,1500):
        F9,F0 = table.feats(f"HT{H}c",943),table.feats(f"HT{H}",940)
        d9,d0,dm = sample(*base_tracks(F9),B943),sample(*base_tracks(F0),B940),mc_sample(H)
        R9 = raw(d9["T"]); cal = calibrate(R9[0])
        X9,X0,Xm = V5(R9,cal),V5(raw(d0["T"]),cal),V5(raw(dm["T"]),cal)
        d9["s"],d0["s"] = np.zeros(len(X9)),np.zeros(len(X0)); models = []
        for k in range(NFOLD):
            m9,m0 = fold(d9["G"])!=k,fold(d0["G"])!=k
            X = np.vstack([X9[m9],X0[m0]]); y = np.r_[np.zeros(m9.sum()),np.ones(m0.sum())]
            mdl = bdt.model().fit(X,y,sample_weight=np.where(y==1,m9.sum()/m0.sum(),1.0)); models.append(mdl)
            d9["s"][~m9] = mdl.predict_proba(X9[~m9])[:,1]; d0["s"][~m0] = mdl.predict_proba(X0[~m0])[:,1]
        dm["s"] = np.mean([q.predict_proba(Xm)[:,1] for q in models],axis=0)
        print(f"HT{H}: Run943 {len(X9)} tracks / {len(F9['events'])} trig, Run940 {len(X0)} / {len(F0['events'])}, AUC {bdt.auc(d9['s'],d0['s']):.3f}",flush=True)
        rows[H] = (d9,d0,dm,len(F9["events"]),len(F0["events"]))
    for E in (0.8,0.7):
        print(f"\n=== BDT cut keeps {100*E:.0f}% of that HT's Run943 baseline;  chi2/dof tail cut < {C2TAIL:g}")
        print("%-6s %-34s | %-12s | %-12s | %-8s | %s"%("HT","stage","Run943 /trig","Run940 /trig","940/943","MC: eff per 5-plane particle | purity 5/5"))
        for H,(d9,d0,dm,n9,n0) in rows.items():
            cut = np.quantile(d9["s"],E)
            for (nm,a),(_,b),(_,c) in zip(stages(d9,cut),stages(d0,cut),stages(dm,cut)):
                r9,r0 = a.sum()/n9,b.sum()/n0; e,p = mc_eff(dm,c)
                print("%-6s %-34s | %8.2f     | %8.3f     | %5.2f%%   | %5.1f%%                       | %5.1f%%"%(H,nm,r9,r0,100*r0/r9,100*e,100*p))
                out[(E,H,nm)] = (r9,r0,e,p)
            print()
    pickle.dump(out,open("dkstudy/cutflow.pkl","wb"))
