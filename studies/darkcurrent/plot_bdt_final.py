### plots for bdt_final.py at one HT (background trained on Runs 934-939, MC for evaluation only):
###   final_bkg_inputs_HT<H>  : background data vs background MC (Run940 vs MC beam-off, Runs 936-939 vs MC beam-on)
###   final_sig_inputs_HT<H>  : Run943 vs signal MC (core + broad) + background MC (beam on), per trigger, stacked
###   final_sig_inputs_wp50_HT<H> : the same after the 50% working point (BDT alone)
###   final_scores_HT<H>      : BDT score, data vs MC, signal from data, inputs raw6 and raw6+chi2
###   final_rates_HT<H>       : rates vs MC core efficiency w.r.t. the baseline pool, BDT / + chi2<3 / + butterfly
###   final_setups_HT<H>      : the four training setups (signal from data or MC; with or without chi2/dof)
### usage: python dkstudy/plot_bdt_final.py [HT] [SETUP]   (default 1500, "data raw6")
import sys,pickle,numpy as np
import ROOT
H = int(sys.argv[1]) if(len(sys.argv)>1) else 1500
SET = sys.argv[2] if(len(sys.argv)>2) else "data raw6"
R = pickle.load(open(f"dkstudy/bdt_final_HT{H}.pkl","rb")); S = R["samples"]; RS = R["res"]
ROOT.gROOT.SetBatch(True); ROOT.gStyle.SetOptStat(0); ROOT.gStyle.SetTitleFontSize(0.06)
ROOT.gStyle.SetLabelSize(0.045,"XY"); ROOT.gStyle.SetTitleSize(0.05,"XY")
### room for the axis titles (subscripts in the x titles were clipped)
ROOT.gStyle.SetPadBottomMargin(0.16); ROOT.gStyle.SetPadLeftMargin(0.15); ROOT.gStyle.SetTitleOffset(1.15,"X"); ROOT.gStyle.SetTitleOffset(1.45,"Y")
keep = []; TAG = f"HT{H}"
NM = ["x_{D} [mm]","y_{D} [mm]","#theta_{xz} [mrad]","#theta_{yz} [mrad]","x_{0} [mm]","y_{0} [mm]","#chi^{2}/dof"]
BB = [np.arange(-15,40.01,1.0),np.arange(-50,15.01,1.0),np.arange(-10,3.01,0.65),np.arange(22,46.01,1.0),
      np.arange(-10,12.01,0.25),np.arange(72,106.01,0.5),np.arange(0,4.01,0.1)]
def col(d,j): return d["X6"][:,j] if(j<6) else d["c2"]
def hist(nm,x,b,w=None,norm=None):
    h = ROOT.TH1D(nm,"",len(b)-1,np.asarray(b,float)); h.Sumw2()
    for v,ww in zip(np.clip(x,b[0]+1e-9,b[-1]-1e-9),(w if(w is not None) else np.ones(len(x)))): h.Fill(v,ww)
    if(norm=="area" and h.Integral()>0): h.Scale(1./h.Integral())
    keep.append(h); return h
def style(h,c,ls=1,mk=None):
    h.SetLineColor(c); h.SetLineWidth(2); h.SetLineStyle(ls)
    if(mk): h.SetMarkerStyle(mk); h.SetMarkerColor(c); h.SetMarkerSize(0.7)
    return h
### legends are opaque (white) so lines drawn under them do not run through the entries
def legend(x1,y1,x2,y2,ts=0.042):
    L = ROOT.TLegend(x1,y1,x2,y2); L.SetBorderSize(0); L.SetFillStyle(1001); L.SetFillColor(ROOT.kWhite); L.SetTextSize(ts); keep.append(L); return L
### 1: background inputs
cv = ROOT.TCanvas("cb","cb",2000,1000); cv.Divide(4,2)
for j in range(7):
    cv.cd(j+1); ROOT.gPad.SetLogy(1); ROOT.gPad.SetTicks(1,1)
    hs = [(style(hist(f"b0{j}",col(S["Run940"],j),BB[j],norm="area"),ROOT.kRed+1,1,20),"Run940 (beam off)","pe"),
          (style(hist(f"b1{j}",col(S["MC bkg off"],j),BB[j],norm="area"),ROOT.kRed+1),"MC bkg, beam off","hist"),
          (style(hist(f"b2{j}",col(S["Runs936-939"],j),BB[j],norm="area"),ROOT.kBlack,1,24),"Runs 936-939 (foil out)","pe"),
          (style(hist(f"b3{j}",col(S["MC bkg on"],j),BB[j],norm="area"),ROOT.kGray+2,2),"MC bkg, beam on","hist")]
    mx = max(h.GetMaximum() for h,_,_ in hs)
    for i,(h,_,o) in enumerate(hs):
        h.SetMaximum(80*mx); h.SetMinimum(2e-4); h.GetXaxis().SetTitle(NM[j]); h.GetYaxis().SetTitle("fraction of base tracks")
        h.Draw(o if(i==0) else o+" same")
    if(j==0):
        L = legend(0.18,0.70,0.80,0.89)
        for h,t,o in hs: L.AddEntry(h,t,"p" if(o=="pe") else "l")
        L.Draw()
cv.cd(8); ROOT.gPad.SetTicks(1,1)
t = ROOT.TLatex(); t.SetNDC(); t.SetTextSize(0.05); keep.append(t); y = 0.85
t.DrawLatex(0.08,y,f"HT{H}, base selection"); y -= 0.09
for k in ("Run940","MC bkg off","Runs936-939","MC bkg on","Run934"):
    d = S[k]; t.DrawLatex(0.08,y,f"{k}: {len(d['c2'])/d['ng']:.3f} base tracks / trigger"); y -= 0.08
cv.SaveAs(f"dkstudy/final_bkg_inputs_{TAG}.png"); cv.SaveAs(f"dkstudy/final_bkg_inputs_{TAG}.pdf")
### 2: signal inputs, per trigger, stacked MC
def sig_inputs(name,sel9,selm,selb,title):
    cv = ROOT.TCanvas(name,name,2000,1000); cv.Divide(4,2)
    d9,dm,db = S["Run943"],S["MC sig"],S["MC bkg on"]
    for j in range(7):
        cv.cd(j+1); ROOT.gPad.SetLogy(1); ROOT.gPad.SetTicks(1,1)
        h9 = style(hist(f"{name}9{j}",col(d9,j)[sel9],BB[j]),ROOT.kBlack,1,20); h9.Scale(1./d9["ng"])
        hc = hist(f"{name}c{j}",col(dm,j)[selm&(dm["lab"]==0)],BB[j]); hc.Scale(1./dm["ng"])
        hr = hist(f"{name}r{j}",col(dm,j)[selm&(dm["lab"]!=0)],BB[j]); hr.Scale(1./dm["ng"])
        hb = hist(f"{name}b{j}",col(db,j)[selb],BB[j]); hb.Scale(1./db["ng"])
        st = ROOT.THStack(f"{name}s{j}",f";{NM[j]};tracks / trigger / bin"); keep.append(st)
        for h,c in ((hb,ROOT.kGray),(hr,ROOT.kOrange-3),(hc,ROOT.kAzure-4)):
            h.SetFillColor(c); h.SetLineColor(c); st.Add(h)
        st.SetMaximum(80*max(h9.GetMaximum(),st.GetMaximum())); st.SetMinimum(max(1e-4,0.5*h9.GetMinimum(1e-9)))
        st.Draw("hist"); h9.Draw("pe same")
        if(j==0):
            L = legend(0.18,0.66,0.80,0.89); L.AddEntry(h9,"Run943","p"); L.AddEntry(hc,"MC signal: core","f")
            L.AddEntry(hr,"MC signal: broad (+ non-5/5)","f"); L.AddEntry(hb,"MC background (beam on)","f"); L.Draw()
    cv.cd(8); t = ROOT.TLatex(); t.SetNDC(); t.SetTextSize(0.05); keep.append(t)
    n9 = sel9.sum()/d9["ng"]; nm_ = selm.sum()/dm["ng"]; nb = selb.sum()/db["ng"]
    t.DrawLatex(0.08,0.85,title); t.DrawLatex(0.08,0.75,f"Run943: {n9:.2f} tracks / trigger")
    t.DrawLatex(0.08,0.67,f"MC signal {nm_:.2f} + MC bkg {nb:.3f} = {nm_+nb:.2f}"); t.DrawLatex(0.08,0.59,f"data / MC = {n9/(nm_+nb):.3f}")
    cv.SaveAs(f"dkstudy/{name}.png"); cv.SaveAs(f"dkstudy/{name}.pdf")
one = lambda k: np.ones(len(S[k]["c2"]),bool)
sig_inputs(f"final_sig_inputs_{TAG}",one("Run943"),one("MC sig"),one("MC bkg on"),f"HT{H}, base selection")
sc = RS[SET]["scores"]; c50 = RS[SET]["cuts"][0.50]
sig_inputs(f"final_sig_inputs_wp50_{TAG}",sc["Run943"]<=c50,sc["MC sig"]<=c50,sc["MC bkg on"]<=c50,f"HT{H}, after the 50% WP ({SET})")
### 3: scores, signal from data
lg = lambda x: np.log10(np.clip(x,1e-4,1.))
cv = ROOT.TCanvas("cs","cs",1600,1100); cv.Divide(2,2); bs = np.linspace(-4,0,41)
for i,nm in enumerate(("data raw6","data raw6+chi2")):
    sc = RS[nm]["scores"]
    cv.cd(2*i+1); ROOT.gPad.SetLogy(1); ROOT.gPad.SetTicks(1,1)
    hs = [(style(hist(f"sb0{i}",lg(sc["Run940"]),bs,norm="area"),ROOT.kRed+1,1,20),"Run940 (independent)","pe"),
          (style(hist(f"sb1{i}",lg(sc["MC bkg off"]),bs,norm="area"),ROOT.kRed+1),"MC bkg, beam off","hist"),
          (style(hist(f"sb2{i}",lg(sc["Runs936-939"]),bs,norm="area"),ROOT.kBlack,1,24),"Runs 936-939 (OOF)","pe"),
          (style(hist(f"sb3{i}",lg(sc["MC bkg on"]),bs,norm="area"),ROOT.kGray+2,2),"MC bkg, beam on","hist"),
          (style(hist(f"sb4{i}",lg(sc["Run934"]),bs,norm="area"),ROOT.kMagenta+1,1,25),"Run934 (OOF)","pe")]
    for k,(h,_,o) in enumerate(hs):
        h.SetMinimum(1e-5); h.SetMaximum(1e3); h.GetXaxis().SetTitle(f"log_{{10}}(BDT score), {nm}"); h.GetYaxis().SetTitle("fraction of tracks")
        h.Draw(o if(k==0) else o+" same")
    for c in RS[nm]["cuts"].values():
        l = ROOT.TLine(np.log10(c),1e-5,np.log10(c),3); l.SetLineStyle(7); l.SetLineColor(ROOT.kGreen+2); l.Draw(); keep.append(l)
    L = legend(0.17,0.66,0.62,0.92,0.036)
    for h,tt,o in hs: L.AddEntry(h,tt,"p" if(o=="pe") else "l")
    L.Draw()
    cv.cd(2*i+2); ROOT.gPad.SetLogy(1); ROOT.gPad.SetTicks(1,1)
    d9,dm,db = S["Run943"],S["MC sig"],S["MC bkg on"]
    h9 = style(hist(f"ss9{i}",lg(sc["Run943"]),bs),ROOT.kBlack,1,20); h9.Scale(1./d9["ng"])
    hc = hist(f"ssc{i}",lg(sc["MC sig"][dm["lab"]==0]),bs); hc.Scale(1./dm["ng"])
    hr = hist(f"ssr{i}",lg(sc["MC sig"][dm["lab"]!=0]),bs); hr.Scale(1./dm["ng"])
    hb = hist(f"ssb{i}",lg(sc["MC bkg on"]),bs); hb.Scale(1./db["ng"])
    st = ROOT.THStack(f"sst{i}",f";log_{{10}}(BDT score), {nm};tracks / trigger / bin"); keep.append(st)
    for h,c in ((hb,ROOT.kGray),(hr,ROOT.kOrange-3),(hc,ROOT.kAzure-4)): h.SetFillColor(c); h.SetLineColor(c); st.Add(h)
    st.SetMinimum(1e-3); st.SetMaximum(3e3); st.Draw("hist"); h9.Draw("pe same")
    for c in RS[nm]["cuts"].values():
        l = ROOT.TLine(np.log10(c),1e-3,np.log10(c),20); l.SetLineStyle(7); l.SetLineColor(ROOT.kGreen+2); l.Draw(); keep.append(l)
    L = legend(0.17,0.70,0.62,0.92,0.036); L.AddEntry(h9,"Run943 (OOF)","p"); L.AddEntry(hc,"MC signal: core","f")
    L.AddEntry(hr,"MC signal: broad (+ non-5/5)","f"); L.AddEntry(hb,"MC background (beam on)","f"); L.Draw()
cv.SaveAs(f"dkstudy/final_scores_{TAG}.png"); cv.SaveAs(f"dkstudy/final_scores_{TAG}.pdf")
### 4: rates vs MC core efficiency w.r.t. the baseline pool, per stage
def rate_curve(RR,k,stage,npt=400):
    d = S[k]; m = np.ones(len(d["c2"]),bool)
    if(stage!="BDT"): m &= d["c2"]<3.0
    if(stage=="+bfly"): m &= d["bf"]
    v = RR["curves"][stage]; idx = np.unique(np.linspace(0,len(v)-1,npt).astype(int)); effv = (idx+1)/RR["npool"]; th = v[idx]
    s = np.sort(RR["scores"][k][m]); n = np.searchsorted(s,th,side="right"); ok = n>=1
    return effv[ok],n[ok]/d["ng"]
cv = ROOT.TCanvas("cr","cr",2100,650); cv.Divide(3,1); RR = RS[SET]
CS = [("Run943",ROOT.kAzure+2,1),("Runs936-939",ROOT.kBlack,1),("Run940",ROOT.kRed+1,1),("Run934",ROOT.kMagenta+1,1),
      ("MC bkg off",ROOT.kRed+1,2),("MC bkg on",ROOT.kGray+2,2)]
for i,stage in enumerate(("BDT","+chi2","+bfly")):
    cv.cd(i+1); ROOT.gPad.SetLogy(1); ROOT.gPad.SetGrid(); ROOT.gPad.SetTicks(1,1); ROOT.gPad.SetRightMargin(0.03)
    ttl = {"BDT":"BDT alone","+chi2":"BDT + #chi^{2}/dof < 3","+bfly":"BDT + #chi^{2}/dof < 3 + butterfly"}[stage]
    fr = ROOT.gPad.DrawFrame(0,1e-4,1.02,500,f"HT{H}: {ttl}  ({SET});MC core efficiency w.r.t. the baseline pool;tracks / good trigger"); keep.append(fr)
    L = legend(0.55,0.18,0.96,0.40,0.033)
    for k,c,ls in CS:
        x,y = rate_curve(RR,k,stage)
        g = ROOT.TGraph(len(x),x.astype(float),y.astype(float)); g.SetLineColor(c); g.SetLineWidth(3); g.SetLineStyle(ls); g.Draw("L same")
        L.AddEntry(g,f"{k} ({S[k]['ng']})","l"); keep.append(g)
    b = ROOT.TLine(0,1e-3,1.02,1e-3); b.SetLineStyle(3); b.Draw(); keep.append(b); L.Draw()
cv.SaveAs(f"dkstudy/final_rates_{TAG}.png"); cv.SaveAs(f"dkstudy/final_rates_{TAG}.pdf")
### 5: the four training setups: Run940 vs MC core efficiency, and Run943 vs Run940 (data only), chi2/dof < 3
cv = ROOT.TCanvas("cu","cu",1500,650); cv.Divide(2,1)
SC = [("data raw6",ROOT.kAzure+2,1),("data raw6+chi2",ROOT.kAzure+2,2),("MCsig raw6",ROOT.kOrange+7,1),("MCsig raw6+chi2",ROOT.kOrange+7,2)]
cv.cd(1); ROOT.gPad.SetLogy(1); ROOT.gPad.SetGrid(); ROOT.gPad.SetTicks(1,1); ROOT.gPad.SetRightMargin(0.03)
fr = ROOT.gPad.DrawFrame(0,1e-4,1.02,5,f"HT{H}: BDT + #chi^{{2}}/dof < 3;MC core efficiency w.r.t. the baseline pool;Run940 tracks / good trigger"); keep.append(fr)
L = legend(0.45,0.18,0.96,0.40,0.036)
for nm,c,ls in SC:
    x,y = rate_curve(RS[nm],"Run940","+chi2")
    g = ROOT.TGraph(len(x),x.astype(float),y.astype(float)); g.SetLineColor(c); g.SetLineWidth(3); g.SetLineStyle(ls); g.Draw("L same"); keep.append(g)
    L.AddEntry(g,f"signal: {'Run943' if nm.startswith('data') else 'MC core'}, {nm.split()[1]}","l")
L.Draw()
cv.cd(2); ROOT.gPad.SetLogx(1); ROOT.gPad.SetGrid(); ROOT.gPad.SetTicks(1,1); ROOT.gPad.SetRightMargin(0.03); ROOT.gPad.SetLeftMargin(0.15)
ymax = 1.05*len(S["Run943"]["c2"])/S["Run943"]["ng"]
fr = ROOT.gPad.DrawFrame(3e-4,0,1,ymax,f"HT{H}: data only, #chi^{{2}}/dof < 3;Run940 tracks / good trigger;Run943 tracks / good trigger"); keep.append(fr)
fr.GetYaxis().SetTitleOffset(1.3); fr.GetYaxis().SetTitle("Run943 tracks / good trigger"); ROOT.gPad.Modified()
L = legend(0.17,0.70,0.70,0.92,0.036)
for nm,c,ls in SC:
    sc = RS[nm]["scores"]; m0 = S["Run940"]["c2"]<3.0; m9 = S["Run943"]["c2"]<3.0
    s0 = np.sort(sc["Run940"][m0]); s9 = np.sort(sc["Run943"][m9])
    r0 = np.arange(1,len(s0)+1)/S["Run940"]["ng"]; n9 = np.searchsorted(s9,s0,side="right")/S["Run943"]["ng"]
    g = ROOT.TGraph(len(r0),r0.astype(float),n9.astype(float)); g.SetLineColor(c); g.SetLineWidth(3); g.SetLineStyle(ls); g.Draw("L same"); keep.append(g)
    L.AddEntry(g,f"signal: {'Run943' if nm.startswith('data') else 'MC core'}, {nm.split()[1]}","l")
b = ROOT.TLine(1e-3,0,1e-3,ymax); b.SetLineStyle(3); b.Draw(); keep.append(b); L.Draw()
cv.SaveAs(f"dkstudy/final_setups_{TAG}.png"); cv.SaveAs(f"dkstudy/final_setups_{TAG}.pdf")
