#!/usr/bin/python
### stave-to-stave alignment (step 2 of the ELI alignment, after each stave was aligned internally with
### alignment_fitter_multirun.py): fit the rigid move of one stave relative to the other, which is held fixed,
### from the tracks that cross both staves.
### 6 parameters, exactly the move utils.transform_to_real_space applies (deltax.. in [ALIGNMENT]):
###   r -> R*(r-P) + P + D,   R = Rz(deltathetaz)*Ry(deltathetay)*Rx(deltathetax),  P = stavepivot,  D = (deltax,deltay,deltaz)
### the reco positions (xTnoGmm..) already carry the move that is in the config, so the fit finds an increment on top
### of it. the printed config lines are the two combined, i.e. what to paste into the config for the next reco.
### the fit: every track's straight line is refitted for every trial move (the line is profiled out) and the total
### chi2 of the cross tracks is minimised with Gauss-Newton on the exact (not linearised) move.
### pdf: page 1 chi2/ndof, pages 2-5 residuals per chip before/after, then the 27 pages of alignment_fitter_multirun.py
### for the cross-stave tracks as reconstructed, i.e. before the fit (pages 6-32). no after-fit set: re-reco with the new lines instead.
### the track selection is the one of alignment_fitter_multirun.py, read from that script (not copied): pass_alignment_selections
### (success, chi2dofalgnrange, cut_maxcls, geoacc, dk/antidk, alignment_stave_tracks) and its per-run butterfly/strip/spot tables.
### so tightening e.g. chi2dofalgnrange in the config acts here exactly as there. -trksperrun is not used: all selected tracks.
### usage (project dir, ROOT env):
###   python scripts/stave_alignment_fitter.py -conf <config> -runname <name> -runs 53,54,55,56,57,58,59 [-stave 1] [-sigma 0.008] [-trim 0.9]
import os
import sys
import ast
import math
import copy
import pickle
import argparse
import collections
import numpy as np
import ROOT

parser = argparse.ArgumentParser(description='stave_alignment_fitter.py...')
parser.add_argument('-conf',    metavar='config file', required=True,  help='full path to the config file used for the reco')
parser.add_argument('-runname', metavar='run name',    required=True,  help='name of this fit (output folder and files)')
parser.add_argument('-runs',    metavar='runs',        required=True,  help='comma separated run numbers, e.g. 53,54,55')
parser.add_argument('-stave',   metavar='moving stave',required=False, help='the stave that moves (default 1); the other one is held fixed')
parser.add_argument('-sigma',   metavar='sigma [mm]',  required=False, help='a constant hit error in mm for x and y (default: the cluster errors of the alignment, utils.clserr_x/y)')
parser.add_argument('-trim',    metavar='fraction',    required=False, help='also refit with only this fraction of the best tracks after the first fit (default 0.9)')
argus = parser.parse_args()
configfile = argus.conf
runname    = argus.runname
runs       = [int(r) for r in argus.runs.split(",")]
MOVSTV     = int(argus.stave) if(argus.stave is not None) else 1
SIGMA      = float(argus.sigma) if(argus.sigma is not None) else -1
TRIM       = float(argus.trim)  if(argus.trim  is not None) else 0.9

sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), '..')))
from tracker_lib import config
from tracker_lib import utils
from tracker_lib import selections, mle_fit
TH2 = float(np.exp(mle_fit.highland_log_theta_sq(config.Config().map["fit_theta2_pMeV"]))) if(False) else None

ROOT.gROOT.SetBatch(1)
ROOT.gStyle.SetOptStat(0)
ROOT.gStyle.SetPadBottomMargin(0.15)
ROOT.gStyle.SetPadLeftMargin(0.13)

config.init_config(configfile, False)
cfg = config.Config().map
if(MOVSTV not in cfg["staves"] or len(cfg["staves"])!=2):
    sys.exit(f"needs exactly two staves and -stave one of them: staves={cfg['staves']}, -stave {MOVSTV}")
FIXSTV = [s for s in cfg["staves"] if(s!=MOVSTV)][0]
if(MOVSTV not in cfg["stave_move_pars"]["stavepivot"]):
    sys.exit(f"stave {MOVSTV} has no stavepivot in [ALIGNMENT] - the rotations need a pivot")
P     = np.array(cfg["stave_move_pars"]["stavepivot"][MOVSTV])
NAMES = ["deltax","deltay","deltaz","deltathetax","deltathetay","deltathetaz"]
UNITS = ["um","um","um","mrad","mrad","mrad"]
### finite-difference steps for the Jacobian: 0.1 um and 0.1 urad
STEPS = np.array([1e-4,1e-4,1e-4,1e-7,1e-7,1e-7])


#############################################################################
### the move and its composition with the one already in the config
def move_hits(H,mov,p):
    ### H: (n,3) hit positions, mov: bool mask of the moving-stave hits, p: the 6 parameters (mm, rad)
    X = H.copy()
    if(np.any(mov)):
        R = config.stave_rotation(p[3],p[4],p[5])
        X[mov] = (R@(H[mov]-P).T).T + P + p[:3]
    return X

def angles_of(R):
    ### R = Rz*Ry*Rx -> (tx,ty,tz), the inverse of config.stave_rotation
    ty = -math.asin(max(-1.,min(1.,R[2,0])))
    tx = math.atan2(R[2,1],R[2,2])
    tz = math.atan2(R[1,0],R[0,0])
    return tx,ty,tz

def compose(old,inc):
    ### both about the same pivot: inc after old.  R = Ri*Ro,  D = Ri*Do + Di
    Ro = config.stave_rotation(*old[3:]); Ri = config.stave_rotation(*inc[3:])
    D  = Ri@np.array(old[:3]) + np.array(inc[:3])
    return np.array(list(D)+list(angles_of(Ri@Ro)))

### the move the reco used (from the config), in mm and rad
pp  = cfg["stave_move_pars"]
OLD = np.array([pp["deltax"][MOVSTV], pp["deltay"][MOVSTV], pp["deltaz"][MOVSTV],
                pp["deltathetax"][MOVSTV]*np.pi/180., pp["deltathetay"][MOVSTV]*np.pi/180., pp["deltathetaz"][MOVSTV]*np.pi/180.])


#############################################################################
### the tracks: every track with clusters on both staves (cross) and, as a reference, the single-stave ones
fbasename = cfg["inputfile"].split("/")[1]
basepath  = "/".join(cfg["inputfile"].split("/")[:-1])
outdir    = f"alignment/{fbasename}/{runname}_stavealign{MOVSTV}"
outsfx    = f"{fbasename}_stave_alignment_{runname}_stave{MOVSTV}"
os.makedirs(outdir, exist_ok=True)

def errs(t,d):
    if(SIGMA>0): return SIGMA,SIGMA
    return utils.clserr_x(t.trkcls[d]), utils.clserr_y(t.trkcls[d])

### the selection of alignment_fitter_multirun.py. that script parses its arguments when imported, so its selection
### functions and per-run tables (top-level defs and assignments only) are taken from its source and executed here
MRSEL = ["butterfly","strip","spot","pass_alignment_selections","tilted_butterfly_RoI_cut","strip_cut","spot_cut"]
def load_multirun_selection():
    fmr = os.path.join(os.path.dirname(os.path.abspath(__file__)),"alignment_fitter_multirun.py")
    with open(fmr) as f: tree = ast.parse(f.read(),fmr)
    keep = [n for n in tree.body if((isinstance(n,ast.FunctionDef) and n.name in MRSEL) or
                                    (isinstance(n,ast.Assign) and any(isinstance(x,ast.Name) and x.id in MRSEL for x in n.targets)))]
    ns = {"math":math, "np":np, "config":config, "selections":selections, "utils":utils}
    exec(compile(ast.Module(body=keep,type_ignores=[]),fmr,"exec"), ns)
    missing = [n for n in MRSEL if(n not in ns)]
    if(missing): sys.exit(f"{fmr} has no {missing} - cannot reproduce its selection. Quitting.")
    return ns
MR = load_multirun_selection()
CUTS = ["pass_alignment_selections","tilted_butterfly_RoI_cut","strip_cut","spot_cut"]

def pass_selection(t,itrk,runnum,flow,stavesplit):
    ### the chain of the multirun track loop, same order; flow counts the first cut that rejects the track.
    ### stavesplit=False: the same cuts without alignment_stave_tracks (for the single-stave reference tracks)
    mode = cfg.get("alignment_stave_tracks","all")
    cfg["alignment_stave_tracks"] = mode if(stavesplit) else "all"
    ok = True
    for c in CUTS:
        ok = MR[c](t,itrk) if(c=="pass_alignment_selections") else MR[c](t,runnum)
        if(not ok):
            flow[c] += 1
            break
    cfg["alignment_stave_tracks"] = mode
    return ok

if(cfg.get("alignment_stave_tracks","all")=="single"):
    sys.exit("alignment_stave_tracks = single in the config: no cross-stave track can pass it (use cross). Quitting.")
flow_cross  = collections.Counter()
flow_single = collections.Counter()
c2reco_all  = [] ### the reco chi2/ndof of every cross-stave track in the pickles, before any cut
nmaxcls_all = 0
cross, single = [], []
for run in runs:
    path = f"{basepath}/{utils.format_run_number(run)}/tree_Run{run}_alltrks.pkl"
    if(not os.path.isfile(path)):
        print(f"WARNING: {path} does not exist, skipping run {run}")
        continue
    with open(path,'rb') as h:
        for itrk,e in enumerate(utils.read_pickle_stream(h)):
            t    = e["track"]
            dets = list(t.detectors)
            stv  = np.array([cfg["det2stvchp"][d][0] for d in dets])
            iscross = (np.any(stv==MOVSTV) and np.any(stv==FIXSTV))
            if(iscross):
                c2reco_all.append(t.chi2ndof)
                nmaxcls_all += (t.maxcls>cfg["cut_maxcls"])
            if(not pass_selection(t,itrk,e["eudaq_run_num"],(flow_cross if(iscross) else flow_single),iscross)): continue
            H    = np.array([[t.trkcls[d].xTnoGmm, t.trkcls[d].yTnoGmm, t.trkcls[d].zTnoGmm] for d in dets])
            E    = np.array([errs(t,d) for d in dets])
            loc  = [(t.trkcls[d].xmm, t.trkcls[d].ymm, t.trkcls[d].zmm) for d in dets]
            cl = [t.trkcls[d] for d in dets]; Cs = mle_fit.Cxy(mle_fit.scattering_structure(H[:,2],mle_fit.clusters_xX0(cl))) if(np.all(np.diff(H[:,2])>0) or cfg["fit_material_layers"]) else None
            assert Cs is not None
            th2 = float(np.exp(mle_fit.highland_log_theta_sq(cfg["fit_theta2_pMeV"]))); W = [np.linalg.inv(np.linalg.cholesky(np.diag(E[:,k]**2)+th2*Cs[k])) for k in (0,1)]
            rec  = {"W":W, "run":run, "dets":dets, "H":H, "E":E, "mov":(stv==MOVSTV), "loc":loc}
            if(iscross):
                ### for the alignment_fitter_multirun.py pages: the track (cluster sizes and errors) and the cluster errors even with -sigma
                rec["trk"]  = t
                rec["Ecls"] = np.array([(utils.clserr_x(t.trkcls[d]), utils.clserr_y(t.trkcls[d])) for d in dets])
                cross.append(rec)
            else: single.append(rec)
c2reco_all = np.array(c2reco_all)
lo,hi = cfg["chi2dofalgn_min"],cfg["chi2dofalgn_max"]
print(f"\nselection of alignment_fitter_multirun.py: chi2dofalgnrange=[{lo:g},{hi:g}] cut_maxcls={cfg['cut_maxcls']} "
      f"cut_dk_algn={cfg['cut_dk_algn']} cut_antidk_algn={cfg['cut_antidk_algn']} alignment_stave_tracks={cfg.get('alignment_stave_tracks','all')}")
if(len(c2reco_all)>0):
    q = np.percentile(c2reco_all,[5,50,95])
    print(f"   cross-stave tracks in the pickles: {len(c2reco_all)}, reco chi2/ndof 5/50/95% = {q[0]:.2f}/{q[1]:.2f}/{q[2]:.2f}; "
          f"{np.sum((c2reco_all<lo)|(c2reco_all>hi))} outside chi2dofalgnrange, {nmaxcls_all} above cut_maxcls")
print("   cross-stave tracks rejected by: " + ", ".join(f"{c} {flow_cross[c]}" for c in CUTS) + f"  ->  selected {len(cross)}")
print("   single-stave tracks (same cuts without the stave split) rejected by: " + ", ".join(f"{c} {flow_single[c]}" for c in CUTS) + f"  ->  selected {len(single)}")
print(f"cross-stave tracks: {len(cross)}   single-stave tracks: {len(single)}")
print("cross-stave tracks per run:", dict(collections.Counter(r["run"] for r in cross)))
nmin = max(50,cfg.get("alignmentmintrks",0))
if(len(cross)<nmin): sys.exit(f"fewer than {nmin} selected cross-stave tracks - not enough for a 6-parameter fit (chi2dofalgnrange too tight?). Quitting.")
print(f"moving stave {MOVSTV} (fixed stave {FIXSTV}), pivot P = {P.tolist()} mm")
print("the move already in the config (the reco used it): " + "  ".join(f"{n}={v*1e3:+.2f} {u}" for n,v,u in zip(NAMES,OLD,UNITS)))
print("hit errors: " + (f"constant {SIGMA*1e3:.1f} um" if(SIGMA>0) else "the cluster errors of the alignment (utils.clserr_x/y)"))


#############################################################################
### chi2 of one track for a trial move: refit its straight lines x(z), y(z), return the normalised residuals
def residuals(rec,p):
    X  = move_hits(rec["H"],rec["mov"],p)
    z  = X[:,2]
    out = []
    for k in (0,1):
        L  = rec["W"][k]; A = L@np.vstack([np.ones_like(z),z]).T; v = L@X[:,k]
        out.append(v-A@np.linalg.solve(A.T@A,A.T@v))
    return np.concatenate(out)

def chi2ndof(rec,p):
    r = residuals(rec,p)
    return (r@r)/(len(r)-4)

def fit(recs,nit=30,quiet=False):
    p = np.zeros(6)
    for it in range(nit):
        A = np.zeros((6,6)); g = np.zeros(6); c2 = 0.; nd = 0
        for rec in recs:
            r = residuals(rec,p)
            J = np.zeros((len(r),6))
            for k in range(6):
                dp = np.zeros(6); dp[k] = STEPS[k]
                J[:,k] = (residuals(rec,p+dp)-residuals(rec,p-dp))/(2*STEPS[k])
            A += J.T@J; g += J.T@r; c2 += r@r; nd += len(r)-4
        step = -np.linalg.solve(A,g)
        p   += step
        if(not quiet): print(f"   iteration {it+1}: chi2/ndof = {c2/nd:9.3f}   step " + " ".join(f"{s*1e3:+.3f}" for s in step))
        if(np.all(np.abs(step)<STEPS*0.01)): break
    C  = np.linalg.inv(A)
    c2 = sum(chi2ndof(rec,p)*(2*len(rec["dets"])-4) for rec in recs)
    nd = sum(2*len(rec["dets"])-4 for rec in recs)
    return p, C, c2/nd

def show(p,C,scale,label):
    e = np.sqrt(np.diag(C))*scale
    print(f"\n{label}")
    for i,(n,u) in enumerate(zip(NAMES,UNITS)):
        print(f"   {n:12s} {p[i]*1e3:+10.3f} +- {e[i]*1e3:7.3f} {u:5s}  ({abs(p[i])/e[i]:6.1f} sigma)")


#############################################################################
### the fit
print("\nFIT, all cross-stave tracks:")
p, C, c2n = fit(cross)
scale = math.sqrt(max(c2n,1.)) ### inflate the errors by sqrt(chi2/ndof) when it is above 1
c_before = np.array([chi2ndof(r,np.zeros(6)) for r in cross])
c_after  = np.array([chi2ndof(r,p) for r in cross])
c_single = np.array([chi2ndof(r,np.zeros(6)) for r in single]) if(len(single)>0) else np.array([np.nan])
show(p,C,scale,f"increment on top of the config's move, {len(cross)} tracks (errors scaled by sqrt(chi2/ndof) = {scale:.2f}):")
print(f"   median chi2/ndof of the cross-stave tracks: {np.median(c_before):.2f} -> {np.median(c_after):.2f}   (single-stave tracks: {np.median(c_single):.2f})")
cor = C/np.sqrt(np.outer(np.diag(C),np.diag(C)))
print("   correlations:\n" + "\n".join("      "+f"{NAMES[i]:12s}"+" ".join(f"{cor[i,j]:+5.2f}" for j in range(6)) for i in range(6)))

### robustness: trimmed, and per run
keep = [r for r,c in zip(cross,c_after) if(c<=np.percentile(c_after,100*TRIM))]
pt,Ct,_ = fit(keep,quiet=True)
print(f"\ntrimmed (best {100*TRIM:.0f}%, {len(keep)} tracks): " + "  ".join(f"{n}={v*1e3:+.2f}" for n,v in zip(NAMES,pt)))
print("per run (runs with at least 30 cross-stave tracks):")
perrun = {}
for run in runs:
    rr = [r for r in cross if(r["run"]==run)]
    if(len(rr)<30):
        print(f"   run {run}: {len(rr)} cross-stave tracks, skipped")
        continue
    pr,Cr,c2r = fit(rr,quiet=True)
    er = np.sqrt(np.diag(Cr))*math.sqrt(max(c2r,1.))
    perrun[run] = (pr,er)
    print(f"   run {run} ({len(rr):4d}): " + "  ".join(f"{n}={v*1e3:+8.2f}+-{s*1e3:5.2f}" for n,v,s in zip(NAMES,pr,er)))


#############################################################################
### the new config lines: the fitted increment composed with the config's move
NEW = compose(OLD,p)
def fmt(stv,i):
    if(stv!=MOVSTV):
        v = pp[NAMES[i]][stv]
        return f"{stv}:{v:g}"
    v = NEW[i] if(i<3) else NEW[i]*180./np.pi
    return f"{stv}:{v:.6f}"
lines = [f"{n:11s} = " + " ".join(fmt(stv,i) for stv in cfg["staves"]) for i,n in enumerate(NAMES)]
print("\nthe new total move of stave", MOVSTV, "(config's move + this fit): " + "  ".join(f"{n}={v*1e3:+.2f} {u}" for n,v,u in zip(NAMES,NEW,UNITS)))
print("config lines for [ALIGNMENT] (shifts in mm, rotations in degrees; stavepivot unchanged):")
for l in lines: print("   "+l)


#############################################################################
### closure through the reco's own transform: recompute the moving-stave hits from their chip-local coordinates
### with the new constants, as the next reco will, and compare with the fitted model
def reco_positions(rec):
    X = rec["H"].copy()
    for k,(d,(xl,yl,zl)) in enumerate(zip(rec["dets"],rec["loc"])):
        rt = utils.undo_global_offsets(utils.transform_to_real_space([xl,yl,zl],d),d)
        X[k] = rt
    return X
dev0 = max(np.abs(reco_positions(r)-r["H"]).max() for r in cross[:300])
mv_save = copy.deepcopy(cfg["stave_move"][MOVSTV])
R_new = config.stave_rotation(*NEW[3:])
cfg["stave_move"][MOVSTV] = {"on":True, "P":P.tolist(), "D":NEW[:3].tolist(), "T":NEW[3:].tolist(), "M":(R_new-np.eye(3)).tolist()}
dev1 = 0.; c_reco = []
for r in cross:
    X = reco_positions(r)
    dev1 = max(dev1, np.abs(X-move_hits(r["H"],r["mov"],p)).max())
    rr = dict(r); rr["H"] = X
    c_reco.append(chi2ndof(rr,np.zeros(6)))
cfg["stave_move"][MOVSTV] = mv_save
print(f"\nclosure: the config's constants reproduce the stored hit positions to {dev0*1e3:.4f} um" + ("" if(dev0<1e-5) else "   <-- NOT the config the reco ran with?"))
print(f"closure: the new constants through utils.transform_to_real_space vs the fitted model: max deviation {dev1*1e3:.4f} um")
print(f"closure: median cross-stave chi2/ndof with the new constants through the reco transform: {np.median(c_reco):.2f}")


print("DONE")
