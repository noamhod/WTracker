import os; LEGACY_ROOT = os.environ["WTRACKER_LEGACY_ROOT"]  # the folder of the old code (legacy_root in local.toml)
### pages 3 (track types), 33-36 (all chips: residuals and pulls) and 37-38 (residuals and pulls per chip, with gaussian fits) of the alignment
### PDFs of the final reconstruction (iter4_iter4), for the single- and the cross-stave tracks, refilled from hitrows.npz (step2_hitrows.py: the
### exact tracks of the plot runs; with no cut they rebuild the fitter's histograms bin by bin) with the tracks with chi2/dof<CUT (the note: 3).
### same binning and the same gaussian fit (fit1 of scripts/alignment_fitter_multirun.py, copied below) as the fitter. differences (13 Dec):
###  - pulls are divided by the 5 um of the reconstruction and the alignment (utils.clserr_x/y). the fitter's pages 35-38 divide by the cluster's
###    own error dxTmm/dyTmm (3.5-8.4 um), which the fit does not use, so they come out ~10% too narrow
###  - all chips (pages 33-36): one gaussian over the full range, as the fitter (the user's choice, 13 Dec: no split into kinds of hits, no core fit).
###    the hits are a mix of inner hits (sigma ~6-8 um) and first/last hits (~12-16 um), so it misses the peak: fit chi2/ndf 6-8 (residuals)
### layout: page 3 as one pad; pages 33-36 as two canvases (residuals, pulls), each with two pads (single-stave | cross-stave tracks; x and y in one pad);
### pages 37-38 as 5x2 pads (ALPIDE_n in pad n+1)
import sys,os,glob,json,ROOT,numpy as np
P=LEGACY_ROOT; S=os.path.dirname(os.path.abspath(__file__))
OUT=os.path.abspath(os.path.join(S,"../.."))
A=P+"/notes/eli_cosmics_pulls_chi2/analysis/alignment_note/plotruns_2200/alignment/eli_cosmics_Dec2025_synced_wmatmap_2200MeV/HT100_minpairs9_"   ### 15 Dec: the no-cut plot runs on the final reco of the 2.2 GeV round
FIN={"single":A+"singlestaves/*final_nocuts_singlestave_alltrks.root","cross":A+"crossstaves/*final_nocuts_crossstave_alltrks.root"}
CUT=3. ### track chi2/dof cut (track.chi2ndof, as the fitter's selection)
ALL=dict(np.load(S+"/hitrows.npz")); ROWS={k:v[v[:,9]<CUT] for k,v in ALL.items()}
C={"chip":0,"dx":3,"dy":4,"px5":12,"py5":13,"chi2":9,"itrk":10,"type":11,"end":14}
ROOT.gROOT.SetBatch(1); ROOT.gStyle.SetOptStat(0); ROOT.gErrorIgnoreLevel=ROOT.kWarning
ROOT.gStyle.SetPadBottomMargin(0.15); ROOT.gStyle.SetPadLeftMargin(0.15); ROOT.gStyle.SetPadRightMargin(0.05); ROOT.gStyle.SetPadTopMargin(0.09)
ROOT.gStyle.SetLabelSize(0.05,"xyz"); ROOT.gStyle.SetTitleSize(0.055,"xyz"); ROOT.gStyle.SetTitleOffset(1.25,"y"); ROOT.gStyle.SetTitleOffset(1.1,"x")
ROOT.gStyle.SetTitleSize(0.07,"t"); ROOT.gStyle.SetTitleBorderSize(0); ROOT.gStyle.SetTitleX(0.55); ROOT.gStyle.SetTitleAlign(23)
def fit1(h,col,xmin,xmax):
    ### as in scripts/alignment_fitter_multirun.py (gaussian, fit options EMRS; Q only silences the printout)
    g1=ROOT.TF1(f"g1_{h.GetName()}","gaus",xmin,xmax); g1.SetLineColor(col); h.Fit(g1,"EMRSQ"); return g1
def fit1nodraw(h,col,xmin,xmax):
    ### the same fit, for histograms that are not drawn (without 0, TH1::Fit draws the histogram and replaces the pad)
    g1=ROOT.TF1(f"g1_{h.GetName()}","gaus",xmin,xmax); g1.SetLineColor(col); h.Fit(g1,"EMRSQ0"); return g1
def save(cnv,name):
    e=f"{OUT}/{name}.eps"; cnv.SaveAs(e); os.system(f"/Library/TeX/texbin/epstopdf {e} && rm {e}"); cnv.SaveAs(f"/private/tmp/claude-501/s/118996329043/scratchpad/fitplots/{name}.png")
def hist(name,title,v,nb,lo,hi):
    h=ROOT.TH1D(name,title,nb,lo,hi)
    for x in v: h.Fill(x)
    return h
def style(h,col,hmax,xt,title):
    h.SetTitle(f"{title};{xt};Hits"); h.SetMinimum(0); h.SetMaximum(hmax); h.SetMarkerSize(0.8); h.SetMarkerStyle(20); h.SetMarkerColor(col); h.SetLineColor(col)
    h.GetXaxis().SetNdivisions(505); h.GetXaxis().SetTitleOffset(1.35); ROOT.gPad.SetBottomMargin(0.18) ### axis title clear of the tick labels
    h.GetYaxis().SetTitleOffset(1.6); ROOT.gPad.SetLeftMargin(0.17)
def chi2ndf(h,f,npar):
    b=[i for i in range(1,h.GetNbinsX()+1) if h.GetBinContent(i)>0]
    return sum((h.GetBinContent(i)-f.Eval(h.GetBinCenter(i)))**2/h.GetBinContent(i) for i in b)/(len(b)-npar)
RES=(100,-0.05,0.05,1e3," #mum","#Deltax_{LOO} (blue), #Deltay_{LOO} (red) [mm]","dx","dy")   ### the fitter's binning (h_residual_*_ful_*)
PUL=(50,-5.,5.,1.,"","#Deltax_{LOO}/#sigma (blue), #Deltay_{LOO}/#sigma (red)","px5","py5")   ### (h_response_*_ful_*)
keep=[]; NUM={}
for pop in FIN:
    a=ROWS[pop]; NUM[pop]={}
    ### pages 37-38: per chip, one gaussian each for x and y, as the fitter
    for page,(nb,lo,hi,sc,unit,xt,cx,cy) in ((37,RES),(38,PUL)):
        cnv=ROOT.TCanvas(f"c_{pop}_{page}","",2500,1000); cnv.Divide(5,2)
        for k in range(10):
            cnv.cd(k+1); ROOT.gPad.SetTicks(1,1); s=a[a[:,0]==k]; r={}
            hs=[hist(f"{pop}_{page}_{ax}_{k}","",s[:,C[c]],nb,lo,hi) for ax,c in (("x",cx),("y",cy))]; hmax=2.0*max(h.GetMaximum() for h in hs)
            for j,(h,col,ax) in enumerate(zip(hs,(ROOT.kBlue,ROOT.kRed),("x","y"))):
                style(h,col,hmax,xt,f"ALPIDE_{k}"); h.Draw("e1p" if j==0 else "e1p same"); f=fit1(h,col,lo,hi)
                t=ROOT.TLatex(); t.SetNDC(1); t.SetTextAlign(13); t.SetTextColor(col); t.SetTextFont(42); t.SetTextSize(0.062); ys=0.885-j*0.133
                t.DrawLatex(0.20,ys,ROOT.Form("#mu_{%s} = %.2f#pm%.2f%s"%(ax,sc*f.GetParameter(1),sc*f.GetParError(1),unit)))
                t.DrawLatex(0.20,ys-0.065,ROOT.Form("#sigma_{%s} = %.2f#pm%.2f%s"%(ax,sc*abs(f.GetParameter(2)),sc*f.GetParError(2),unit)))
                r[ax]=[sc*f.GetParameter(1),sc*f.GetParError(1),sc*abs(f.GetParameter(2)),sc*f.GetParError(2),chi2ndf(h,f,3)]; keep+=[h,f,t]
            ROOT.gPad.RedrawAxis(); NUM[pop][f"p{page}_ALPIDE_{k}"]=r
        cnv.Update(); save(cnv,f"fit_{pop}_p{page}_{'res' if page==37 else 'pull'}_perchip")
### pages 33-36: all chips, one canvas for the residuals and one for the pulls, each with a pad for the single- and one for the cross-stave tracks;
### fit1 over the full range, as the fitter
for name,(nb,lo,hi,sc,unit,xt,cx,cy) in (("fit_p33-34_residuals_inclusive",RES),("fit_p35-36_pulls_inclusive",PUL)):
    cnv=ROOT.TCanvas(f"c_{name}","",1600,750); cnv.Divide(2,1)
    for ip,(pop,title) in enumerate((("single","single-stave tracks, all chips"),("cross","cross-stave tracks, all chips"))):
        cnv.cd(ip+1); ROOT.gPad.SetTicks(1,1); a=ROWS[pop]; r={}
        hs=[hist(f"{name}_{pop}_{ax}","",a[:,C[c]],nb,lo,hi) for ax,c in (("x",cx),("y",cy))]; hmax=1.6*max(h.GetMaximum() for h in hs)
        for j,(h,col,ax) in enumerate(zip(hs,(ROOT.kBlue,ROOT.kRed),("x","y"))):
            style(h,col,hmax,xt,title); h.Draw("e1p" if j==0 else "e1p same"); f=fit1(h,col,lo,hi)
            m,s=f.GetParameter(1),abs(f.GetParameter(2)); v=a[:,C[cy if ax=="y" else cx]]
            r[ax]=[sc*m,sc*f.GetParError(1),sc*s,sc*f.GetParError(2),f.GetChisquare()/f.GetNDF(),float(np.mean((v>lo)&(v<hi)))]
            t=ROOT.TLatex(); t.SetNDC(1); t.SetTextAlign(13); t.SetTextColor(col); t.SetTextFont(42); t.SetTextSize(0.045); ys=0.885-j*0.12
            t.DrawLatex(0.20,ys,ROOT.Form("#mu_{%s} = %.2f#pm%.2f%s"%(ax,sc*m,sc*f.GetParError(1),unit)))
            t.DrawLatex(0.20,ys-0.055,ROOT.Form("#sigma_{%s} = %.2f#pm%.2f%s"%(ax,sc*s,sc*f.GetParError(2),unit))); keep+=[h,f,t]
        ROOT.gPad.RedrawAxis(); NUM[pop]["residual_inc" if "resid" in name else "pull_inc"]=r
    cnv.Update(); save(cnv,name)
### page 3: the tracks of the reconstruction before the selection and after it (chi2/dof<CUT), for the two plot runs, side by side per track type
files={pop:ROOT.TFile(glob.glob(pat)[0]) for pop,pat in FIN.items()}; ha=files["single"].Get("hTrkTypes_all"); hc=files["cross"].Get("hTrkTypes_all")
assert all(ha.GetBinContent(i)==hc.GetBinContent(i) for i in range(1,5))   ### the same reconstruction feeds both runs
def types(a):
    first=np.r_[True,a[1:,C["itrk"]]!=a[:-1,C["itrk"]]]; h=ha.Clone(f"sel_{np.random.randint(1e9)}"); h.Reset()
    for t in a[first,C["type"]]: h.Fill(0); h.Fill(int(t))
    return h
H=[(ha,ROOT.kGray+2,"all tracks of the reconstruction (before the selection)"),(types(ROWS["single"]),ROOT.kBlue,"selected: single-stave tracks, #chi^{2}/N_{dof} < %g"%CUT),
   (types(ROWS["cross"]),ROOT.kRed,"selected: cross-stave tracks, #chi^{2}/N_{dof} < %g"%CUT)]
cnv=ROOT.TCanvas("c_types","",1600,650); cnv.SetTicks(0,1); cnv.SetLeftMargin(0.08); cnv.SetRightMargin(0.02); cnv.SetBottomMargin(0.12); cnv.SetTopMargin(0.05)
W=0.26; t=ROOT.TLatex(); t.SetTextAlign(21); t.SetTextSize(0.045); t.SetTextFont(42); hh=[]
for i,(h,col,lab) in enumerate(H):
    h=h.Clone(f"types_{i}"); h.SetTitle(""); h.SetFillColor(col); h.SetLineColor(col); h.SetBarWidth(W); h.SetBarOffset(0.11+i*W); h.SetMinimum(0); h.SetMaximum(1.3*ha.GetMaximum())
    h.GetXaxis().SetLabelSize(0.06); h.GetYaxis().SetTitle("Tracks"); h.GetYaxis().SetTitleOffset(0.75); h.GetYaxis().SetLabelSize(0.045); h.GetYaxis().SetTitleSize(0.05)
    h.Draw("bar" if i==0 else "bar same"); hh.append(h); keep.append(h)
    for b in range(1,5):
        x=h.GetXaxis().GetBinLowEdge(b)+(0.11+i*W+W/2)*h.GetXaxis().GetBinWidth(b); v=h.GetBinContent(b); t.SetTextColor(col); t.DrawLatex(x,v+0.015*ha.GetMaximum(),f"{v:.0f}")
    NUM.setdefault("types",{})[lab]=[h.GetBinContent(b) for b in range(1,5)]
lg=ROOT.TLegend(0.40,0.70,0.97,0.93); lg.SetBorderSize(0); lg.SetFillStyle(0); lg.SetTextSize(0.045)
for h,(_,_,lab) in zip(hh,H): lg.AddEntry(h,lab,"f")
lg.Draw(); cnv.RedrawAxis(); cnv.Update(); save(cnv,"fit_p3_track_types")
json.dump(NUM,open(S+"/numbers_fitplots.json","w"),indent=1)
for pop in FIN:
    for k in ("residual_inc","pull_inc"): print(pop,k,{ax:[round(v,3) for v in NUM[pop][k][ax]] for ax in "xy"},"(mu, err, sigma, err, chi2/ndf, fraction in the plotted range)")
    for pg in (37,38): print(pop,pg," ".join(f"{k}: x {NUM[pop][f'p{pg}_ALPIDE_{k}']['x'][2]:.2f}/{NUM[pop][f'p{pg}_ALPIDE_{k}']['x'][4]:.1f} y {NUM[pop][f'p{pg}_ALPIDE_{k}']['y'][2]:.2f}/{NUM[pop][f'p{pg}_ALPIDE_{k}']['y'][4]:.1f}" for k in range(10)))
print("types",NUM["types"])
