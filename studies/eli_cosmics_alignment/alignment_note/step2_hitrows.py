import os; LEGACY_ROOT = os.environ["WTRACKER_LEGACY_ROOT"]  # the folder of the old code (legacy_root in local.toml)
### every hit of the exact tracks of the final plot runs (the .pkl saved next to each .root of the alignment PDFs), as the fitter fills them
### (fill_track_histos of scripts/alignment_fitter_multirun.py): chip, track slopes, leave-one-out residuals, pulls, track position at the chip, track chi2/dof.
### check: with no cut these rows rebuild the fitter's histograms of the pages used in the note bin by bin. saved to hitrows.npz, so that the
### note's plots can apply a chi2/dof cut (the fitter selects on track.chi2ndof, pass_alignment_selections)
import sys,os,glob,pickle,numpy as np,ROOT
P=LEGACY_ROOT; sys.path.insert(0,P)
from tracker_lib import config,mle_fit,utils
config.init_config(P+"/notes/eli_cosmics_pulls_chi2/analysis/alignment_note/config_2200MeV_final.txt",False); cfg=config.Config().map
A=P+"/notes/eli_cosmics_pulls_chi2/analysis/alignment_note/plotruns_2200/alignment/eli_cosmics_Dec2025_synced_wmatmap_2200MeV/HT100_minpairs9_"   ### 15 Dec: the no-cut plot runs on the final reco of the 2.2 GeV round
FIN={"single":A+"singlestaves/*final_nocuts_singlestave_alltrks","cross":A+"crossstaves/*final_nocuts_crossstave_alltrks"}
C={"chip":0,"mx":1,"my":2,"dx":3,"dy":4,"px":5,"py":6,"x":7,"y":8,"chi2":9,"itrk":10,"type":11,"px5":12,"py5":13,"end":14}   ### type: 1 stave 0, 2 stave 1, 3 cross-stave (bins of hTrkTypes)
### px,py: the fitter's pulls of pages 35-38, divided by the cluster's own error dxTmm/dyTmm (3.5-8.4 um), as the fitter fills them;
### px5,py5: divided by the 5 um that the reconstruction and both alignment steps use (utils.clserr_x/y), as the note defines a pull.
### end: 1 for the first and the last hit of the track along z
out={}
for pop,pat in FIN.items():
    base=glob.glob(pat+".pkl")[0][:-4]; trks=pickle.load(open(base+".pkl","rb")); f=ROOT.TFile(base+".root"); rows=[]
    for it,t in enumerate(trks):
        tr=t["track"]; loo=mle_fit.loo_track(tr); sv={cfg["det2stvchp"][d][0] for d in tr.detectors}; ty=3 if len(sv)>1 else (1 if 0 in sv else 2)
        zs=sorted(tr.detectors,key=lambda q:tr.trkcls[q].zTnoGmm); ends={zs[0],zs[-1]}
        for d in tr.detectors:
            dx,dy,lvx,lvy=loo[d]; xT,yT,_=utils.get_track_at_det_noG(d,tr); c=tr.trkcls[d]
            rows.append((int(d.split("_")[1]),tr.params[1],tr.params[3],dx,dy,dx/np.sqrt(c.dxTmm**2+lvx),dy/np.sqrt(c.dyTmm**2+lvy),xT,yT,tr.chi2ndof,it,ty,
                         dx/np.sqrt(utils.clserr_x(c)**2+lvx),dy/np.sqrt(utils.clserr_y(c)**2+lvy),int(d in ends)))
    a=np.array(rows); out[pop]=a; print(pop,"tracks",len(trks),"hits",len(a),flush=True)
    ### the check, no cut: every histogram of the pages in the note
    bad=0; nh=0
    def cmp(name,ix,iy,sel):
        global bad,nh
        hu=f.Get(name); h=hu.Clone("mine_"+name); h.Reset(); s=a[sel]
        if iy is None:
            for r in s: h.Fill(r[ix])
        else:
            for r in s: h.Fill(r[ix],r[iy])
        nd=sum(1 for i in range(h.GetSize()) if h.GetBinContent(i)!=hu.GetBinContent(i)); nh+=1; bad+=(nd>0)
        if nd>0: print(f"  DIFFERS: {name}: {nd} bins (user entries {hu.GetEntries():.0f}, mine {h.GetEntries():.0f})")
    for k in range(10):
        m=a[:,0]==k
        for nm,ix,iy in (("dx_vs_x_zoom","x","dx"),("dx_vs_y_zoom","y","dx"),("dy_vs_x_zoom","x","dy"),("dy_vs_y_zoom","y","dy"),
                         ("dx_vs_mx_zoom","mx","dx"),("dx_vs_my_zoom","my","dx"),("dy_vs_mx_zoom","mx","dy"),("dy_vs_my_zoom","my","dy")):
            cmp(f"h_{nm}_ALPIDE_{k}",C[ix],C[iy],m)
        for nm,ix in (("residual_x_ful","dx"),("residual_y_ful","dy"),("response_x_ful","px"),("response_y_ful","py")): cmp(f"h_{nm}_ALPIDE_{k}",C[ix],None,m)
    for nm,ix in (("residual_x_ful_inc","dx"),("residual_y_ful_inc","dy"),("response_x_ful_inc","px"),("response_y_ful_inc","py")): cmp(f"h_{nm}",C[ix],None,np.ones(len(a),bool))
    first=np.r_[True,a[1:,C["itrk"]]!=a[:-1,C["itrk"]]]; hs=f.Get("hTrkTypes_sel"); n=[first.sum()]+[np.sum(first&(a[:,C["type"]]==t)) for t in (1,2,3)]
    ok=all(hs.GetBinContent(i+1)==n[i] for i in range(4)); print(f"  hTrkTypes_sel {[hs.GetBinContent(i) for i in range(1,5)]} mine {n} {'same' if ok else 'DIFFERS'}")
    print(f"  {nh} histograms compared, {bad} differ")
np.savez(os.path.join(os.path.dirname(os.path.abspath(__file__)),"hitrows.npz"),**out)
