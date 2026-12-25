#!/usr/bin/python
### derive the in-situ cluster resolution per layer, per axis and per cluster extent,
### and print it ready to paste into the CLSRES table in tracker_lib/objects.py.
###
### run it on an ALIGNED sample, with no chi2 cut and no chi2-based track selection
### (cut_allow_shared_clusters=1, cut_allow_multiple_trks_per_tunnel=1), otherwise the
### residual core is sculpted by the very cuts we are calibrating against.
### the tight seeding (2500^4, 10 layer-pairs) is safe here: it cuts at the ~50um cell
### scale while the residuals are a few um, so it does not touch the core.
import os,sys,math,pickle,argparse
import numpy as np
import ROOT
sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), '..')))
from tracker_lib import config

parser = argparse.ArgumentParser(description='cluster_resolution.py...')
parser.add_argument('-conf', metavar='config file', required=True, help='full path to config file')
parser.add_argument('-pkl',  metavar='alltrks pickle', required=False, help='override the alltrks pickle path')
parser.add_argument('-out',  metavar='output pdf', required=False, help='output pdf name')
argus = parser.parse_args()
cfg = config.Config(argus.conf).map
from tracker_lib import utils

ROOT.gROOT.SetBatch(1)
ROOT.gErrorIgnoreLevel = ROOT.kWarning
ROOT.gStyle.SetOptStat(0)
ROOT.gStyle.SetOptFit(0)

### the pickle
pklname = argus.pkl
if(pklname is None):
    pklname = cfg["inputfile"].replace("runs/","runs/run_0000").replace(".root","/")
    run = ''.join([c for c in os.path.basename(cfg["inputfile"]) if c.isdigit()])
    pklname = os.path.join(os.path.dirname(cfg["inputfile"]),f"run_0000{run}",f"tree_Run{run}_alltrks.pkl")
outname = argus.out if(argus.out is not None) else "cluster_resolution.pdf"
print(f"reading {pklname}")

dets = cfg["detectors"]

### a residual measured against a track that was fitted THROUGH the same cluster is too
### small. for a straight line the shrinkage is sqrt(1-h) with h the leverage of that
### layer, which for equally weighted points depends only on the z positions.
def leverage_factors():
    z = [cfg["rdetectors"][det][2] for det in dets]
    zb = sum(z)/len(z)
    S  = sum((zi-zb)**2 for zi in z)
    f = {}
    for det,zi in zip(dets,z):
        h = 1.0/len(z) + ((zi-zb)**2)/S if(S>0) else 1.0/len(z)
        f[det] = math.sqrt(max(1.0-h,1e-9))
    return f
LEV = leverage_factors()

### the leverage correction above assumes the fit is a plain straight line with equal
### weights. the honest alternative is to leave the layer OUT of the fit: then the residual
### is unbiased and sigma_unb^2 = sigma_hit^2 + sigma_pred^2, with sigma_pred coming from
### the fit of the other layers. the unbiased pull r/sqrt(sig_hit^2+sig_pred^2) must be 1
### if sigma_hit is right, and unlike the biased pull that is NOT true by construction.
def wlinfit(zs,vs,es):
    ### weighted straight line v = a + b*z, returns a,b and the covariance pieces
    w = [1.0/(e*e) for e in es]
    S   = sum(w)
    Sz  = sum(wi*zi for wi,zi in zip(w,zs))
    Szz = sum(wi*zi*zi for wi,zi in zip(w,zs))
    Sv  = sum(wi*vi for wi,vi in zip(w,vs))
    Szv = sum(wi*zi*vi for wi,zi,vi in zip(w,zs,vs))
    D = S*Szz - Sz*Sz
    if(abs(D)<1e-30): return None
    a = (Szz*Sv - Sz*Szv)/D
    b = (S*Szv - Sz*Sv)/D
    return a,b,Szz/D,S/D,-Sz/D   ### var(a)=Szz/D, var(b)=S/D, cov=-Sz/D

def predict_excluding(track,det,axis):
    ### fit the OTHER layers and extrapolate to this one
    zs=[];vs=[];es=[]
    for d in track.detectors:
        if(d==det): continue
        c = track.trkcls[d]
        zs.append(c.zTnoGmm)
        vs.append(c.xTnoGmm if(axis=="x") else c.yTnoGmm)
        es.append(c.dxTnoGmm if(axis=="x") else c.dyTnoGmm)
    if(len(zs)<3): return None
    r = wlinfit(zs,vs,es)
    if(r is None): return None
    a,b,va,vb,cab = r
    z0 = track.trkcls[det].zTnoGmm
    pred = a + b*z0
    varpred = va + z0*z0*vb + 2*z0*cab
    return pred, math.sqrt(max(varpred,0.0))

### histograms: [det][axis][extent]
EXTS = [1,2]
H = {}
for det in dets:
    for ax in ("x","y"):
        for e in EXTS:
            for kind,nb,lo,hi in (("res",200,-0.025,0.025),("pull",100,-12.5,12.5),("ures",200,-0.05,0.05),("upull",100,-12.5,12.5)):
                n = f"h_{kind}_{ax}_{det}_e{e}"
                H[n] = ROOT.TH1D(n,f"{det}  {ax}  extent {e}"+(";#Delta"+ax+" [mm];clusters" if kind=="res" else f";#Delta{ax}/#sigma;clusters"),nb,lo,hi)
                H[n].SetDirectory(0)

nt = 0
with open(pklname,'rb') as handle:
    for entry in utils.read_pickle_stream(handle):
        track = entry["track"]
        nt += 1
        for det in track.detectors:
            c = track.trkcls[det]
            xT,yT,zT = utils.get_track_at_det_noG(det,track)
            dx = xT-c.xTnoGmm
            dy = yT-c.yTnoGmm
            ### swapped on purpose: the tracking x error comes from the chip y extent
            ex = c.ny if(c.ny<2) else 2
            ey = c.nx if(c.nx<2) else 2
            H[f"h_res_x_{det}_e{ex}"].Fill(dx)
            H[f"h_res_y_{det}_e{ey}"].Fill(dy)
            if(c.dxTnoGmm>0): H[f"h_pull_x_{det}_e{ex}"].Fill(dx/c.dxTnoGmm)
            if(c.dyTnoGmm>0): H[f"h_pull_y_{det}_e{ey}"].Fill(dy/c.dyTnoGmm)
            ### exclude-one
            for axis,ext,sig,meas in (("x",ex,c.dxTnoGmm,c.xTnoGmm),("y",ey,c.dyTnoGmm,c.yTnoGmm)):
                pr = predict_excluding(track,det,axis)
                if(pr is None): continue
                pred,sp = pr
                r = meas-pred
                H[f"h_ures_{axis}_{det}_e{ext}"].Fill(r)
                den = math.sqrt(sig*sig+sp*sp)
                if(den>0): H[f"h_upull_{axis}_{det}_e{ext}"].Fill(r/den)
print(f"read {nt} tracks")

### the background sits in broad tails, so fit the CORE and iterate the range
def corefit(h,lo,hi,niter=4):
    if(h.GetEntries()<100): return None,None,None
    ### never let the window shrink to the bin width, otherwise the gaussian collapses
    ### into a single bin and returns a meaningless sigma far below the resolution
    bw = h.GetBinWidth(1)
    g = ROOT.TF1(f"g_{h.GetName()}","gaus",lo,hi)
    for i in range(niter):
        h.Fit(g,"QN0R")
        m,s = g.GetParameter(1),abs(g.GetParameter(2))
        if(s<=0): return None,None,None
        half = max(2*s,3*bw)
        lo,hi = m-half,m+half
        g = ROOT.TF1(f"g_{h.GetName()}","gaus",lo,hi)
    h.Fit(g,"QN0R")
    sig = abs(g.GetParameter(2))
    if(sig<bw): return None,None,None   ### narrower than one bin is not a measurement
    return sig,g.GetParError(2),g

### the table
UB = {}
print("\n"+"="*129)
print(f"{'det':10s}{'axis':6s}{'ext':5s}{'N':>8}{'core [um]':>12}{'+-':>7}{'leverage':>10}{'sigma_true [um]':>17}{'pull core':>11}{'excl1 [um]':>13}{'excl1 pull':>12}")
print("="*129)
res = {}
fits = {}
for det in dets:
    for ax in ("x","y"):
        for e in EXTS:
            hr = H[f"h_res_{ax}_{det}_e{e}"]; hp = H[f"h_pull_{ax}_{det}_e{e}"]
            s,se,gr = corefit(hr,-0.015,0.015)
            p,pe,gp = corefit(hp,-4,4)
            fits[(det,ax,e,"res")] = gr; fits[(det,ax,e,"pull")] = gp
            if(s is None):
                print(f"{det:10s}{ax:6s}{e:<5d}{hr.GetEntries():>8.0f}   too few clusters, keeping the neighbouring extent")
                continue
            strue = s/LEV[det]
            res.setdefault(det,{}).setdefault(ax,{})[e] = strue
            ### the exclude-one view: sigma_unb^2 = sigma_hit^2 + sigma_pred^2, and the
            ### unbiased pull is 1 when sigma_hit is right - no leverage assumption
            hu = H[f"h_ures_{ax}_{det}_e{e}"]; hup = H[f"h_upull_{ax}_{det}_e{e}"]
            su,_,gu = corefit(hu,-0.030,0.030)
            pu,_,gpu = corefit(hup,-4,4)
            fits[(det,ax,e,"ures")] = gu; fits[(det,ax,e,"upull")] = gpu
            UB[(det,ax,e)] = (su,pu)
            print(f"{det:10s}{ax:6s}{e:<5d}{hr.GetEntries():>8.0f}{s*1e3:>12.2f}{se*1e3:>7.2f}{LEV[det]:>10.3f}{strue*1e3:>17.2f}{(p if p else -1):>11.3f}{(su*1e3 if su else -1):>13.2f}{(pu if pu else -1):>12.3f}")
print("="*129)

### ready to paste. everything above is in the TRACKING frame, but CLSRES is used inside
### build() which is the CHIP frame, and the swap happens later where dxTnoGmm=dymm.
### so emit chip x from the tracking y measurement and chip y from the tracking x one.
### this is the ONLY place the swap is applied.
print("\n### paste this into tracker_lib/objects.py  (chip frame, no swap needed downstream)")
print("CLSRES = {")
def g(d,e):
    if(e in d): return d[e]
    return d[1] if(1 in d) else (d[2] if(2 in d) else 0.005)
for det in dets:
    if(det not in res): continue
    chipx = res[det].get("y",{})   ### tracking y was binned by nx -> chip x
    chipy = res[det].get("x",{})   ### tracking x was binned by ny -> chip y
    print(f'    "{det}": {{"x":{{1:{g(chipx,1):.2e}, 2:{g(chipx,2):.2e}}}, "y":{{1:{g(chipy,1):.2e}, 2:{g(chipy,2):.2e}}}}},')
print("}")

### the plots
c = ROOT.TCanvas("c","c",1400,900)
c.Print(outname+"[")
for kind in ("res","pull"):
    for det in dets:
        c.Clear(); c.Divide(2,2)
        ip = 1
        for ax in ("x","y"):
            for e in EXTS:
                c.cd(ip); ip += 1
                h = H[f"h_{kind}_{ax}_{det}_e{e}"]
                h.SetLineColor(ROOT.kBlack); h.Draw("hist e")
                g = fits.get((det,ax,e,kind))
                if(g is not None):
                    g.SetLineColor(ROOT.kRed); g.Draw("same")
                    txt = ROOT.TLatex(); txt.SetNDC(); txt.SetTextSize(0.045)
                    unit = "um" if(kind=="res") else ""
                    val = g.GetParameter(2)*(1e3 if(kind=="res") else 1)
                    txt.DrawLatex(0.15,0.84,f"core #sigma = {val:.2f} {unit}")
                    if(kind=="res"): txt.DrawLatex(0.15,0.78,f"#sigma_{{true}} = {val/LEV[det]:.2f} um")
        c.Update(); c.Print(outname)
c.Print(outname+"]")
print(f"\nwrote {outname}")
