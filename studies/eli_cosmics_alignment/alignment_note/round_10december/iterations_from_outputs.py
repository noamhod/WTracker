import os; LEGACY_ROOT = os.environ["WTRACKER_LEGACY_ROOT"]  # the folder of the old code (legacy_root in local.toml)
import sys,os,glob,pickle,collections,numpy as np,time
P=LEGACY_ROOT; sys.path.insert(0,P); os.chdir(P)
from tracker_lib import config,utils,objects
config.init_config("conf/config_cosmics_data_ELI-NP_Dec_2025_synced.txt",False); cfg=config.Config().map
out={}
for d in sorted(glob.glob("alignment/eli_cosmics_Dec2025_synced/*"),key=os.path.getmtime):
    if not os.path.isdir(d): continue
    for f in sorted(glob.glob(d+"/*.pkl"),key=os.path.getmtime):
        t=time.strftime("%d %H:%M",time.localtime(os.path.getmtime(f))); n=os.path.basename(f).replace("eli_cosmics_Dec2025_synced_","")
        try: D=pickle.load(open(f,"rb"))
        except Exception as e: print(t,n,"ERR",e); continue
        if isinstance(D,dict):
            print(t,"STAVE",n,list(D)[:30]); out[f]={k:D[k] for k in D if k not in ("selection",)}; print("   sel",{k:v for k,v in D["selection"].items() if not isinstance(v,np.ndarray)}); print("   new",D["new"],"incr",D["increment"],"ntr",len(D["chi2ndof_before"]),"med",np.median(D["chi2ndof_before"]),np.median(D["chi2ndof_after"])); continue
        if not len(D): print(t,n,"empty"); continue
        T=[e["track"] for e in D]; c=np.array([x.chi2ndof for x in T]); s=collections.Counter(tuple(sorted({cfg["det2stvchp"][q][0] for q in x.detectors})) for x in T); nh=collections.Counter(len(x.detectors) for x in T)
        ers=sorted({round(utils.clserr_x(x.trkcls[x.detectors[0]])*1e3,2) for x in T[:200]})[:4]
        th=T[0].theta2
        print(t,os.path.basename(d)[:60],"|",n.replace("aligment_scan_inputs_","")[:95],"| N",len(D),"chi2 %.3g-%.3g med %.2f"%(c.min(),c.max(),np.median(c)),dict(s),"nhits",dict(nh),"th0 %.3g"%np.sqrt(th))
