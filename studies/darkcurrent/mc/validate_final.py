### validation of the final MCs at HT1500, unweighted: background MC vs the background data (beam off: Run940,
### beam on: Runs 936-939), signal MC + background MC (beam on) vs Run943. rates per good trigger / event, the
### occupancy (mean, and its common / plane-independent variance), cluster sizes on tracks, maxcls, chi2/dof.
### usage: python dkstudy/mc/validate_final.py [HT]   (default 1500)
import sys,pickle,numpy as np
sys.path.append('dkstudy/mc'); sys.path.append('dkstudy'); sys.path.append('.')
import table, evaluate, cutflow as CF
DETS = CF.DETS; NC = dict(CF.BASE,maxcls=99)
def load(spec):
    if(spec[0]=="data"):
        return [table.feats(spec[1],r) for r in spec[2]]
    return [pickle.load(open(f"dkstudy/feat/{spec[1]}.pkl","rb"))]
def stats(Fs):
    T,T2,n,ng = [],[],[],0
    for F in Fs:
        for E in F["events"]:
            T += evaluate.select_event(E,CF.BASE,None); T2 += evaluate.select_event(E,NC,None)
            n.append([E["ncls"][d] for d in DETS])
        ng += len(F["events"])
    n = np.array(n,float); C = np.cov(n.T); off = C[~np.eye(5,dtype=bool)].mean()
    c2 = np.array([t["c2"] for t in T]); bf = np.array([evaluate.in_btrfly(t,CF.B943) for t in T])
    s = np.array([[t["cl"][d][3] for d in DETS] for t in T2])
    return dict(base=len(T)/ng,c2=(c2<3).sum()/ng,bf=((c2<3)&bf).sum()/ng,ncl=n.mean(),cv=off,iv=np.diag(C).mean()-off,
                sz=[np.mean(s==k)*100 for k in range(1,5)]+[np.mean(s>=5)*100],mx=100*np.mean(s.max(1)<=4),med=np.median(c2),ng=ng)
H = int(sys.argv[1]) if(len(sys.argv)>1) else 1500; X = "" if(H==1500) else f"HT{H}"
ROWS = [("Run940 (beam off)",("data",f"HT{H}",[940])),("MC bkg, beam off",("mc",f"MCBoff{X}_51")),
        ("Runs 936-939 (beam on)",("data",f"BKG{H}",[936,937,938,939])),("MC bkg, beam on",("mc",f"MCBon{X}_52")),
        ("Run934 (beam on)",("data",f"BKG{H}",[934])),
        ("Run943",("data",f"HT{H}c",[943])),("MC signal v5",("mc",f"MC943v5{X}_60"))]
R = {nm:stats(load(sp)) for nm,sp in ROWS}
print("%-24s | %-8s %-8s %-8s | %-8s %-8s %-8s | %-26s | %-9s | %-7s"%("sample","base","chi2<3","+bfly","cls/pl","comm.var","indep.var","cluster n=1..5+ [%]","maxcls<=4","chi2 med"))
for nm,r in R.items():
    print("%-24s | %8.3f %8.3f %8.3f | %8.1f %8.1f %8.1f | %s | %8.1f%% | %7.3f"%(nm,r["base"],r["c2"],r["bf"],r["ncl"],r["cv"],r["iv"],
          " ".join(f"{x:4.1f}" for x in r["sz"]),r["mx"],r["med"]))
s,b = R["MC signal v5"],R["MC bkg, beam on"]
print("%-24s | %8.3f %8.3f %8.3f | %8.1f"%("MC signal + MC bkg on",s["base"]+b["base"],s["c2"]+b["c2"],s["bf"]+b["bf"],s["ncl"]+b["ncl"]))
pickle.dump(R,open(f"dkstudy/mc/validate_final_HT{H}.pkl","wb"))
