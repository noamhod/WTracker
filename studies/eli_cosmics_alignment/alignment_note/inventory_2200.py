### every pickle of the fitters of the 2.2 GeV round: tracks, chi2 range, and which set of constants the reco ran with (hits recomputed from the local coordinates)
from common_2200 import *
import time,collections
print({k:(round(v[0]["ALPIDE_0"]["dx"]*1e3,2),round(v[0]["ALPIDE_0"].get("tilty",0)*1e3,3),round(v[1]["deltaz"]*1e3,2)) for k,v in SETS.items()})
for f in [f for f in sorted(glob.glob(A+"*/*.pkl"),key=os.path.getmtime) if os.path.getmtime(f)>=float(sys.argv[1] if len(sys.argv)>1 else 0)]:
    try: D=pickle.load(open(f,"rb"))
    except Exception as e: print(os.path.basename(f),"| unreadable:",repr(e)); continue
    if isinstance(D,dict): print(time.strftime("%m-%d %H:%M",time.localtime(os.path.getmtime(f))),os.path.basename(f),"| dict keys",list(D.keys())[:12]); continue
    T=[e["track"] for e in D]; c=np.array([t.chi2ndof for t in T]); n=collections.Counter(tuple(sorted({STV(q) for q in t.detectors})) for t in T)
    best=[]
    for k in SETS:
        set_constants(k); dev=0
        for t in T[:30]:
            for q in t.detectors:
                kl=t.trkcls[q]; r=local_hit(kl,q); dev=max(dev,abs(r[0]-kl.xTnoGmm),abs(r[1]-kl.yTnoGmm),abs(r[2]-kl.zTnoGmm))
        best.append((dev,k))
    best.sort()
    print(time.strftime("%m-%d %H:%M",time.localtime(os.path.getmtime(f))),os.path.basename(f).split("2200MeV_")[1],"| N",len(T),dict(n),"| chi2 %.3g..%.4g med %.2f"%(c.min(),c.max(),np.median(c)),"| reco with step %s iter %d (dev %.2g um, next %s %.2g)"%(best[0][1][0],best[0][1][1],best[0][0]*1e3,best[1][1],best[1][0]*1e3),flush=True)
set_constants(FINAL)
