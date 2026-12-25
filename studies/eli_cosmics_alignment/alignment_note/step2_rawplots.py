import os; LEGACY_ROOT = os.environ["WTRACKER_LEGACY_ROOT"]  # the folder of the old code (legacy_root in local.toml)
### redraws the zoomed pages 8,10,12,14 (residual vs position) and 16,18,20,22 (residual vs track slope, with the blue least-squares line)
### of the alignment PDFs of the final reconstruction (iter4_iter4, no cut) from their .root files, for the single- and the cross-stave
### tracks. same histograms and drawing as scripts/alignment_fitter_multirun.py (5x2 pads, ALPIDE_n in pad n+1); only the fonts are larger and the slope label has a white backing.
### the slope pages are refilled (step2_sloperows.py, same tracks and residuals) over one residual range for both populations:
### the fitter's single-stave window (+-0.04 mm) drops ~10% of the end-chip hits, and the blue line only sees what is in range
### 13 Dec: every page is refilled from hitrows.npz (step2_hitrows.py; with no cut it rebuilds the fitter's histograms bin by bin) with the
### tracks with chi2/dof<CUT only (the user's choice for the note: 3). position pages keep the fitter's binning, slope pages +-RZ
import sys,os,glob,ROOT,numpy as np
P=LEGACY_ROOT; sys.path.insert(0,P)
from tracker_lib import utils
OUT=os.path.abspath(os.path.join(os.path.dirname(__file__),"../.."))
A=P+"/notes/eli_cosmics_pulls_chi2/analysis/alignment_note/plotruns_2200/alignment/eli_cosmics_Dec2025_synced_wmatmap_2200MeV/HT100_minpairs9_"   ### 15 Dec: the no-cut plot runs on the final reco of the 2.2 GeV round
FIN={"single":A+"singlestaves/*final_nocuts_singlestave_alltrks.root","cross":A+"crossstaves/*final_nocuts_crossstave_alltrks.root"}
ROOT.gROOT.SetBatch(1); ROOT.gStyle.SetOptStat(0); ROOT.gStyle.SetPalette(ROOT.kDarkBodyRadiator)
ROOT.gStyle.SetPadBottomMargin(0.15); ROOT.gStyle.SetPadLeftMargin(0.15); ROOT.gStyle.SetPadRightMargin(0.05); ROOT.gStyle.SetPadTopMargin(0.09)
ROOT.gStyle.SetLabelSize(0.05,"xyz"); ROOT.gStyle.SetTitleSize(0.055,"xyz"); ROOT.gStyle.SetTitleOffset(1.25,"y"); ROOT.gStyle.SetTitleOffset(1.1,"x")
ROOT.gStyle.SetTitleSize(0.07,"t"); ROOT.gStyle.SetTitleBorderSize(0); ROOT.gStyle.SetTitleX(0.55); ROOT.gStyle.SetTitleAlign(23)
PAGES=[(8,"dx_vs_x_zoom"),(10,"dx_vs_y_zoom"),(12,"dy_vs_x_zoom"),(14,"dy_vs_y_zoom"),(16,"dx_vs_mx_zoom"),(18,"dx_vs_my_zoom"),(20,"dy_vs_mx_zoom"),(22,"dy_vs_my_zoom")]
RZ=0.25 ### common residual range of the slope pages [mm], as the dy-vs-position pages
CUT=3. ### track chi2/dof cut (track.chi2ndof, as the fitter's selection)
ROWS={k:v[v[:,9]<CUT] for k,v in np.load(os.path.join(os.path.dirname(os.path.abspath(__file__)),"hitrows.npz")).items()}
COL={"mx":1,"my":2,"dx":3,"dy":4,"x":7,"y":8}
def refill(h0,pop,nm,k):
    ### slope pages: same slope axis (40 bins) as the fitter, residual axis +-RZ in 5 um bins; position pages: the fitter's binning
    res,sl=nm.split("_")[0],nm.split("_")[2]
    if "_vs_m" in nm: h=ROOT.TH2D(f"r_{pop}_{nm}_{k}",h0.GetTitle(),h0.GetNbinsX(),h0.GetXaxis().GetXmin(),h0.GetXaxis().GetXmax(),int(round(2*RZ/0.005)),-RZ,RZ)
    else:             h=h0.Clone(f"r_{pop}_{nm}_{k}"); h.Reset()
    a=ROWS[pop]; s=a[a[:,0]==k]
    for r in s: h.Fill(r[COL[sl]],r[COL[res]])
    h.GetXaxis().SetTitle(h0.GetXaxis().GetTitle()); h.GetYaxis().SetTitle(h0.GetYaxis().GetTitle())
    if "_vs_m" in nm: h.GetXaxis().SetNdivisions(505) ### fewer slope labels, so they do not overlap
    return h
keep=[]; slopes={}
for pop,pat in FIN.items():
    f=ROOT.TFile(glob.glob(pat)[0]); keep.append(f)
    for page,nm in PAGES:
        cnv=ROOT.TCanvas(f"c_{pop}_{nm}","",2500,1000); cnv.Divide(5,2)
        for k in range(10):
            cnv.cd(k+1); ROOT.gPad.SetTicks(1,1); h=f.Get(f"h_{nm}_ALPIDE_{k}")
            h=refill(h,pop,nm,k)
            h.Draw("col"); keep.append(h)
            pr=h.ProfileX(f"pr_{pop}_{nm}_{k}"); nrb=max(1,pr.GetNbinsX()//100)
            if(nrb>1 and pr.GetNbinsX()%nrb==0): pr.Rebin(nrb)
            pr.SetLineColor(ROOT.kRed); pr.SetMarkerColor(ROOT.kRed); pr.SetMarkerStyle(20); pr.SetMarkerSize(0.5); pr.Draw("same"); keep.append(pr)
            if "_vs_m" in nm:
                b,e,xm,ym=utils.th2_lsq_slope(h)
                if b is not None:
                    xa,xb=h.GetXaxis().GetXmin(),h.GetXaxis().GetXmax()
                    ln=ROOT.TLine(xa,ym+b*(xa-xm),xb,ym+b*(xb-xm)); ln.SetLineColor(ROOT.kBlue); ln.SetLineWidth(2); ln.Draw()
                    bx=ROOT.TPave(0.17,0.80,0.80,0.89,0,"NDC"); bx.SetFillColorAlpha(ROOT.kWhite,0.85); bx.SetLineWidth(0); bx.Draw()  ### white backing, only so the label reads over dense bins
                    lt=ROOT.TLatex(); lt.SetNDC(); lt.SetTextSize(0.06); lt.SetTextColor(ROOT.kBlue); lt.DrawLatex(0.19,0.83,f"slope {1e3*b:+.1f}#pm{1e3*e:.1f} #mum"); keep+= [ln,lt,bx]
                    slopes[(pop,nm,k)]=(1e3*b,1e3*e)
            ROOT.gPad.RedrawAxis()
        cnv.Update(); e=f"{OUT}/raw_{pop}_p{page}_{nm}.eps"; cnv.SaveAs(e); os.system(f"/Library/TeX/texbin/epstopdf {e} && rm {e}"); cnv.SaveAs(f"/private/tmp/claude-501/s/118996329043/scratchpad/s2/raw_{pop}_p{page}.png")
for pop in FIN:
    for nm in ("dx_vs_mx_zoom","dx_vs_my_zoom","dy_vs_mx_zoom","dy_vs_my_zoom"):
        print(pop,nm," ".join(f"{slopes[(pop,nm,k)][0]:+6.1f}+-{slopes[(pop,nm,k)][1]:.1f}" if (pop,nm,k) in slopes else "  --  " for k in range(10)))
