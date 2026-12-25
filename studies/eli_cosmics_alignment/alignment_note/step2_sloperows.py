import os; LEGACY_ROOT = os.environ["WTRACKER_LEGACY_ROOT"]  # the folder of the old code (legacy_root in local.toml)
### refills the residual-vs-slope histograms from the exact tracks of the final plots (the .pkl saved next to each .root):
### checks they reproduce the zoom histograms bin by bin, then saves (chip, mx, my, dx, dy, track chi2/dof) to sloperows.npz for step2_rawplots.py
import sys,os,glob,pickle,numpy as np,ROOT
P=LEGACY_ROOT; sys.path.insert(0,P)
from tracker_lib import config,mle_fit
config.init_config(P+"/notes/eli_cosmics_pulls_chi2/analysis/alignment_note/config_step2_iteration4.txt",False)
A=P+"/alignment/eli_cosmics_Dec2025_synced_wmatmap/HT100_minpairs9_maxcls0_alwshrcls0_mlttrkpertnl1_cnstclserr_"
FIN={"single":A+"singlestaves/*iter4_iter4_nocuts_singlestave_alltrks","cross":A+"crossstaves/*iter4_iter4_nocuts_crossstave_alltrks"}
out={}
for pop,pat in FIN.items():
    base=glob.glob(pat+".pkl")[0][:-4]
    trks=pickle.load(open(base+".pkl","rb")); f=ROOT.TFile(base+".root")
    rows=[]
    for t in trks:
        tr=t["track"]; loo=mle_fit.loo_track(tr)
        for d in tr.detectors: rows.append((int(d.split("_")[1]),tr.params[1],tr.params[3],loo[d][0],loo[d][1],tr.chi2ndof))
    a=np.array(rows); out[pop]=a
    print(pop,"tracks",len(trks),"hits",len(a))
    for k in (0,4,5,9):
        s=a[a[:,0]==k]
        for nm,ix,iy in (("dx_vs_mx_zoom",1,3),("dy_vs_my_zoom",2,4),("dy_vs_mx_zoom",1,4)):
            hu=f.Get(f"h_{nm}_ALPIDE_{k}"); h=hu.Clone("mine"); h.Reset()
            for r in s: h.Fill(r[ix],r[iy])
            nd=sum(1 for i in range(h.GetSize()) if h.GetBinContent(i)!=hu.GetBinContent(i))
            print(f"  ALPIDE_{k} {nm}: user entries {hu.GetEntries():.0f} mine {h.GetEntries():.0f}, bins that differ {nd}")
    for k in range(10):
        s=a[a[:,0]==k]
        if len(s)==0: continue
        print(f"  ALPIDE_{k}: |dy|>40um {np.mean(np.abs(s[:,4])>0.04)*100:4.1f}%  |dy|>250um {np.mean(np.abs(s[:,4])>0.25)*100:4.2f}%  |dx|>40um {np.mean(np.abs(s[:,3])>0.04)*100:4.1f}%  |dx|>250um {np.mean(np.abs(s[:,3])>0.25)*100:4.2f}%")
np.savez(os.path.join(os.path.dirname(os.path.abspath(__file__)),"sloperows.npz"),**out)
