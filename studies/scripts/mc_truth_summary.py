#!/usr/bin/env python
### reads the MC pickles and reports what the truth says about the reconstructed tracks:
### how many clusters carry truth, the delivered cluster resolution, and the chi2/dof of
### the tracks split by whether all their clusters came from the same true particle.
###   python scripts/mc_truth_summary.py <config> "<path to the run pickles>/*.pkl"
import sys,glob,collections,statistics
import os
sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), "..")))
import tracker_lib.config as config
config.init_config(sys.argv[1],False)
import tracker_lib.utils as utils
chi=[]; cwt=0; ctot=0; pur=[]; cat=collections.Counter(); cbc=collections.defaultdict(list); dres=[]
for P in [q for q in sorted(glob.glob(sys.argv[2])) if "alltrks" not in q]:
    with open(P,'rb') as h:
        for ev in utils.read_pickle_stream(h):
            for t in ev.tracks:
                if(not t.success): continue
                chi.append(t.chi2ndof); pids=[]
                for det,c in t.trkcls.items():
                    ctot+=1; tr=getattr(c,"truth",None)
                    if(tr is not None):
                        cwt+=1; pids.append(tr["pid"]); pur.append(getattr(c,"purity",-1))
                        if(getattr(c,"purity",0)>0.999): dres.append((c.xmm-tr["xtrue"])*1e3)
                if(len(pids)==0): k="NOTRUTH"
                else:
                    n=collections.Counter(pids).most_common(1)[0][1]
                    k="PURE" if(n==len(t.detectors)) else f"MIX-{len(t.detectors)-n}wrong"
                cat[k]+=1; cbc[k].append(t.chi2ndof)
print(f"  tracks={len(chi)}   clusters with truth {cwt}/{ctot} ({100*cwt/max(ctot,1):.1f}%)   mean purity={statistics.mean(pur):.3f}")
if(dres): print(f"  delivered cluster resolution (cluster - true) rms_x = {statistics.pstdev(dres):.2f} um   [assumed in the fit: 5.0]")
print(f"\n  {'truth category':>14} | {'tracks':>7} | {'frac':>6} | {'median chi2/dof':>16} | {'16-84%':>16}")
for k,n in cat.most_common():
    v=sorted(cbc[k])
    print(f"  {k:>14} | {n:7d} | {100*n/len(chi):5.1f}% | {statistics.median(v):16.2f} | {v[int(.16*len(v))]:6.1f} -{v[int(.84*len(v))]:7.1f}")
