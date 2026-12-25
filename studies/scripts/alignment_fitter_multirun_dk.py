#!/usr/bin/python
import multiprocessing as mp
# from multiprocessing.pool import ThreadPool
import time
import sys
import os
import os.path
import math
import subprocess
import array
import numpy as np
import ROOT
from scipy.optimize import minimize
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d import Axes3D
from mpl_toolkits.mplot3d.art3d import Poly3DCollection, Line3DCollection
from scipy.optimize import curve_fit,basinhopping,least_squares
from iminuit import Minuit
import pickle
from pathlib import Path
import ctypes
import random

import argparse
parser = argparse.ArgumentParser(description='alignment_fitter.py...')
parser.add_argument('-conf', metavar='config file', required=True,  help='full path to config file')
parser.add_argument('-runname', metavar='run name', required=True,  help='run name')
parser.add_argument('-trksperrun', metavar='N tracks per run',required=False, help='N tracks per run')
parser.add_argument('-ref', metavar='reference detectors', required=False,  help='reference detectors (comma separated)')
parser.add_argument('-pltonly', metavar='plots only, no fit', required=False,  help='plots only, no fit?[0/1]')
argus = parser.parse_args()
configfile = argus.conf
refdet     = argus.ref             if(argus.ref is not None)                                    else ""
runname    = argus.runname         if(argus.runname is not None)                                else "testX"
trksperrun = int(argus.trksperrun) if(argus.trksperrun is not None and int(argus.trksperrun)>0) else -1
plotonly   = int(argus.pltonly)    if(argus.pltonly is not None)                                else 0
if(trksperrun>0 and trksperrun<10): 
    print(f"Try to include more tracks per run so the alignment fit can be executed properly. Quitting now.")
    quit()


refdet = refdet.split(",") if(refdet!="") else []
print(f"Reference detectors for alignment: {refdet}")


sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), '..')))
from tracker_lib import config
from tracker_lib import objects, Pixels, Clusters, candidate, selections, hists, errors, counters, noise, utils, svd_fit, chi2_fit, mle_fit



ROOT.gROOT.SetBatch(1)
ROOT.gStyle.SetOptFit(0)
ROOT.gStyle.SetOptStat(0)
# ROOT.gStyle.SetPalette(ROOT.kRust)
# ROOT.gStyle.SetPalette(ROOT.kSolar)
# ROOT.gStyle.SetPalette(ROOT.kInvertedDarkBodyRadiator)
ROOT.gStyle.SetPalette(ROOT.kDarkBodyRadiator)
# ROOT.gStyle.SetPalette(ROOT.kRainbow)
ROOT.gStyle.SetPadBottomMargin(0.15)
ROOT.gStyle.SetPadLeftMargin(0.13)
ROOT.gStyle.SetPadRightMargin(0.16)
ROOT.gStyle.SetGridColor(ROOT.kGray)
ROOT.gStyle.SetGridWidth(1)
# ROOT.gStyle.SetImageScaling(2.)

ROOT.gErrorIgnoreLevel = ROOT.kError
# ROOT.gErrorIgnoreLevel = ROOT.kWarning

### defined below as global
allhistos = {}


#runs = [943, 945, 949, 951, 954, 955, 956, 958]
runs = [940] ### darkcurrent

butterfly = {
    943:{"X0":{"ALPIDE_0":475,"ALPIDE_1":490,"ALPIDE_2":500,"ALPIDE_3":510,"ALPIDE_4":520},
         "Y0":{"ALPIDE_0":230,"ALPIDE_1":235,"ALPIDE_2":235,"ALPIDE_3":235,"ALPIDE_4":235},
         "a":500,"b":27,"t":0*(np.pi/180.),"c":200},
    945:{"X0":{"ALPIDE_0":475,"ALPIDE_1":490,"ALPIDE_2":500,"ALPIDE_3":510,"ALPIDE_4":520},
         "Y0":{"ALPIDE_0":55,"ALPIDE_1":60,"ALPIDE_2":60,"ALPIDE_3":60,"ALPIDE_4":60},
         "a":500,"b":27,"t":-4*(np.pi/180.),"c":200},
    949:{"X0":{"ALPIDE_0":1200,"ALPIDE_1":1200,"ALPIDE_2":1200,"ALPIDE_3":1200,"ALPIDE_4":1200},
         "Y0":{"ALPIDE_0":225,"ALPIDE_1":230,"ALPIDE_2":230,"ALPIDE_3":230,"ALPIDE_4":230},
         "a":500,"b":27,"t":-2*(np.pi/180.),"c":250},
    951:{"X0":{"ALPIDE_0":500,"ALPIDE_1":500,"ALPIDE_2":500,"ALPIDE_3":500,"ALPIDE_4":500},
         "Y0":{"ALPIDE_0":357,"ALPIDE_1":380,"ALPIDE_2":383,"ALPIDE_3":383,"ALPIDE_4":383},
         "a":500,"b":27,"t":2*(np.pi/180.),"c":250},
    954:{"X0":{"ALPIDE_0":80,"ALPIDE_1":80,"ALPIDE_2":80,"ALPIDE_3":80,"ALPIDE_4":80},
         "Y0":{"ALPIDE_0":375,"ALPIDE_1":380,"ALPIDE_2":383,"ALPIDE_3":383,"ALPIDE_4":380},
         "a":500,"b":27,"t":2*(np.pi/180.),"c":250},
    955:{"X0":{"ALPIDE_0":1200,"ALPIDE_1":1200,"ALPIDE_2":1200,"ALPIDE_3":1200,"ALPIDE_4":1200},
         "Y0":{"ALPIDE_0":35,"ALPIDE_1":40,"ALPIDE_2":40,"ALPIDE_3":40,"ALPIDE_4":40},
         "a":500,"b":27,"t":-4*(np.pi/180.),"c":250},
    956:{"X0":{"ALPIDE_0":50,"ALPIDE_1":50,"ALPIDE_2":50,"ALPIDE_3":50,"ALPIDE_4":50},
         "Y0":{"ALPIDE_0":45,"ALPIDE_1":50,"ALPIDE_2":50,"ALPIDE_3":50,"ALPIDE_4":50},
         "a":500,"b":27,"t":-4*(np.pi/180.),"c":250},
    958:{"X0":{"ALPIDE_0":950,"ALPIDE_1":950,"ALPIDE_2":950,"ALPIDE_3":950,"ALPIDE_4":950},
         "Y0":{"ALPIDE_0":385,"ALPIDE_1":390,"ALPIDE_2":390,"ALPIDE_3":390,"ALPIDE_4":390},
         "a":500,"b":27,"t":2*(np.pi/180.),"c":250}
}

### no beam in run940, so reuse the run943 RoI to count fakes where the signal sits
butterfly[940] = butterfly[943]

def tilted_butterfly_RoI_cut(track,runnum):
    cfg = config.Config().map
    X0 = butterfly[runnum]["X0"] ### x center
    Y0 = butterfly[runnum]["Y0"] ### y center
    a  = butterfly[runnum]["a"] ### long radius
    b  = butterfly[runnum]["b"] ### short radius  
    t  = butterfly[runnum]["t"] ### angle wrt the x axis
    c  = butterfly[runnum]["c"] ### opening curvature. Smaller c = wider "wings". (Physically similar to the Rayleigh length or beta*)
    ### start calculate
    for det,cluster in track.trkcls.items():
        dx = cluster.x - X0[det]
        dy = cluster.y - Y0[det]
        ### rotate to align with beam axis (x', y') where x' is along the beam, y' is perpendicular (waist)
        x_prime =  dx * math.cos(t) + dy * math.sin(t)
        y_prime = -dx * math.sin(t) + dy * math.cos(t)
        ### check hyperbolic width, with the equation: y' < b * sqrt(1 + (x'/c)^2)
        boundary_y = b * math.sqrt(1 + (x_prime/c)**2)
        # print(f"pix xy={pix.x,pix.y}, boundary_y={boundary_y}, y_prime={y_prime}")
        if(abs(y_prime)>boundary_y):
            # print("fail")
            return False
    return True


def fit1(h,col,xmin,xmax):
    g1 = ROOT.TF1("g1", "gaus", xmin,xmax)
    g1.SetLineColor(col)
    h.Fit(g1,"EMRS")
    chi2dof = g1.GetChisquare()/g1.GetNDF() if(g1.GetNDF()>0) else -1
    print("g1 chi2/Ndof=",chi2dof)
    h_band = h.Clone("band")
    h_band.Reset()
    h_band.SetFillColorAlpha(ROOT.kBlue,0.3)
    h_band.SetLineColorAlpha(ROOT.kBlue,0.3)
    h_band.SetMarkerSize(0)
    ROOT.TVirtualFitter.GetFitter().GetConfidenceIntervals(h_band, 0.9545)
    return g1, h_band


def pass_alignment_selections(track,itrk=-1):
    cfg = config.Config().map
    utils.check_track_errors(track) ### the stored chi2/dof cut on here must come from the hit errors of this config (utils.clserr_x/y)
    if(not track.success):                             return False
    if(track.chi2ndof<cfg["chi2dofalgn_min"]):         return False
    if(track.chi2ndof>cfg["chi2dofalgn_max"]):         return False
    if(track.maxcls>cfg["cut_maxcls"]):                return False
    if(not selections.pass_geoacc_selection(track)):   return False
    if(cfg["cut_dk_algn"]==1):
        if(not selections.pass_dk_at_detector(track)):     return False ### dk cut
    if(cfg["cut_antidk_algn"]==1):
        if(not selections.pass_antidk_at_detector(track)): return False ### anti dk cut
    if(not selections.pass_stave_tracks(track)):     return False ### config alignment_stave_tracks: all/single/cross
    return True


def fill_track_histos(histos,track,det,loo=None):
    xTnoG,yTnoG,zTnoG = utils.get_track_at_det_noG(det,track)
    ### leave-one-out residuals and pulls: the track predicted from the OTHER planes (mle_fit.loo_track) minus the
    ### cluster. lvx,lvy: variance of that prediction (incl. the fixed scattering term when the chi2 has it), so a
    ### pull is dx/sqrt(sigma_cls^2+lvx). loo = mle_fit.loo_track(track), computed once per track by the caller
    dx,dy,lvx,lvy = (loo if(loo is not None) else mle_fit.loo_track(track))[det]
    r0,rN,rW,rF,rD = utils.get_track_point_at_extremes(track,ismultiproc=False)
    
    histos[f"h_cls_size_{det}"].Fill(track.trkcls[det].nx+track.trkcls[det].ny)
    histos[f"h_cls_size_x_{det}"].Fill(track.trkcls[det].ny) ### swapped on purpose!
    histos[f"h_cls_size_y_{det}"].Fill(track.trkcls[det].nx) ### swapped on purpose!
    
    histos[f"h_residual_xy_{det}"].Fill(dx,dy)
    histos[f"h_residual_xy_mid_{det}"].Fill(dx,dy)
    histos[f"h_residual_x_{det}"].Fill(dx)
    histos[f"h_residual_y_{det}"].Fill(dy)
    histos[f"h_residual_x_mid_{det}"].Fill(dx)
    histos[f"h_residual_y_mid_{det}"].Fill(dy)
    histos[f"h_response_x_{det}"].Fill(dx/np.sqrt(utils.clserr_x(track.trkcls[det])**2+lvx))
    histos[f"h_response_y_{det}"].Fill(dy/np.sqrt(utils.clserr_y(track.trkcls[det])**2+lvy))

    histos[f"h_y_vs_x_{det}"].Fill(xTnoG,yTnoG)

    histos[f"h_dx_vs_x_{det}"].Fill(xTnoG,dx)
    histos[f"h_dx_vs_y_{det}"].Fill(yTnoG,dx)
    histos[f"h_dy_vs_x_{det}"].Fill(xTnoG,dy)
    histos[f"h_dy_vs_y_{det}"].Fill(yTnoG,dy)

    histos[f"h_dx_vs_x_zoom_{det}"].Fill(xTnoG,dx)
    histos[f"h_dx_vs_y_zoom_{det}"].Fill(yTnoG,dx)
    histos[f"h_dy_vs_x_zoom_{det}"].Fill(xTnoG,dy)
    histos[f"h_dy_vs_y_zoom_{det}"].Fill(yTnoG,dy)
    
    histos[f"h_residual_zeroshrcls_xy_{det}"].Fill(dx,dy)
    histos[f"h_residual_zeroshrcls_xy_mid_{det}"].Fill(dx,dy)
    
    histos["hDipole"].Fill(rD[0],rD[1])
    histos["hFlange"].Fill(rF[0],rF[1])
    histos["hWindow"].Fill(rW[0],rW[1])
    
    histos[f"h_residual_x_sml_inc"].Fill(dx)
    histos[f"h_residual_x_mid_inc"].Fill(dx)
    histos[f"h_residual_x_ful_inc"].Fill(dx)
    histos[f"h_residual_y_sml_inc"].Fill(dy)
    histos[f"h_residual_y_mid_inc"].Fill(dy)
    histos[f"h_residual_y_ful_inc"].Fill(dy)
    ### pulls with the hit error of the fit (utils.clserr_x/y: use_const_clserr_for_algnmnt if set), not the cluster's own error
    histos[f"h_response_x_sml_inc"].Fill(dx/np.sqrt(utils.clserr_x(track.trkcls[det])**2+lvx))
    histos[f"h_response_x_ful_inc"].Fill(dx/np.sqrt(utils.clserr_x(track.trkcls[det])**2+lvx))
    histos[f"h_response_y_sml_inc"].Fill(dy/np.sqrt(utils.clserr_y(track.trkcls[det])**2+lvy))
    histos[f"h_response_y_ful_inc"].Fill(dy/np.sqrt(utils.clserr_y(track.trkcls[det])**2+lvy))
    
    histos[f"h_residual_x_sml_{det}"].Fill(dx)
    histos[f"h_residual_x_mid_{det}"].Fill(dx)
    histos[f"h_residual_x_ful_{det}"].Fill(dx)
    histos[f"h_residual_y_sml_{det}"].Fill(dy)
    histos[f"h_residual_y_mid_{det}"].Fill(dy)
    histos[f"h_residual_y_ful_{det}"].Fill(dy)
    histos[f"h_response_x_sml_{det}"].Fill(dx/np.sqrt(utils.clserr_x(track.trkcls[det])**2+lvx))
    histos[f"h_response_x_ful_{det}"].Fill(dx/np.sqrt(utils.clserr_x(track.trkcls[det])**2+lvx))
    histos[f"h_response_y_sml_{det}"].Fill(dy/np.sqrt(utils.clserr_y(track.trkcls[det])**2+lvy))
    histos[f"h_response_y_ful_{det}"].Fill(dy/np.sqrt(utils.clserr_y(track.trkcls[det])**2+lvy))


def init_params(axes,ndet2align,params):
    cfg = config.Config().map
    dxFinal    = [0]*ndet2align
    dyFinal    = [0]*ndet2align
    thetaFinal = [0]*ndet2align
    nparperdet = -1
    if(axes=="xytheta"):
        nparperdet = 3
        dxFinal    = params[0:ndet2align]
        dyFinal    = params[ndet2align:ndet2align*2]
        thetaFinal = params[ndet2align*2:ndet2align*3]
    elif(axes=="xy"):
        nparperdet = 2
        dxFinal    = params[0:ndet2align]
        dyFinal    = params[ndet2align:ndet2align*2]
    elif(axes=="xtheta"):
        nparperdet = 2
        dxFinal    = params[0:ndet2align]
        thetaFinal = params[ndet2align:ndet2align*2]
    elif(axes=="ytheta"):
        nparperdet = 2
        dyFinal    = params[0:ndet2align]
        thetaFinal = params[ndet2align:ndet2align*2]
    elif(axes=="x"):
        nparperdet = 1
        dxFinal = params[0:ndet2align]
    elif(axes=="y"):
        nparperdet = 1
        dyFinal = params[0:ndet2align]
    elif(axes=="theta"):
        nparperdet = 1
        thetaFinal = params[0:ndet2align]
    else:
        print("Unknown axes combination. Quitting.")
        quit()
    return dxFinal,dyFinal,thetaFinal,nparperdet



def track_layers(track):
    ### the material layers of the reco's fit (fit_material_layers), None when they are off (E320)
    if(not cfg["fit_material_layers"]): return None
    return mle_fit.MSLayers([track.trkcls[det] for det in track.detectors])


def RefitTrack_Fast(dets, coords, dx_f, dy_f, dt_f, refdet, det_map, layers=None):
    ### layers: all the material along the track (track_layers). None: the same material at every hit plane
    ### make a working copy to avoid modify the shared data
    working_coords = coords.copy()
    for i, det in enumerate(dets):
        if det not in refdet and det in det_map:
            idx = det_map[det]
            theta = dt_f[idx]
            c, s = np.cos(theta), np.sin(theta)
            x_old, y_old = working_coords[i, 0], working_coords[i, 1]
            working_coords[i, 0] = x_old * c - y_old * s + dx_f[idx]
            working_coords[i, 1] = x_old * s + y_old * c + dy_f[idx]
    
    # Perform fit on working_coords
    x, y, z = working_coords[:, 0], working_coords[:, 1], working_coords[:, 2]
    ex, ey = working_coords[:, 3], working_coords[:, 4]
    ex, ey = working_coords[:, 3], working_coords[:, 4]
    ez = np.zeros_like(ex)
    params  = None
    parerr  = None
    parcov  = None
    chisq   = None
    ndof    = None
    nll     = None
    theta2  = None
    success = None
    if(cfg["fit_method"]=="CHI2"):  params,parerr,parcov,chisq,ndof,success = chi2_fit.fit_line_3d_chi2err(x,y,z,ex,ey,ez)
    elif(cfg["fit_method"]=="MLE"): params,parerr,parcov,nll,chisq,ndof,success = mle_fit.fit_line_3d_mle(x,y,z,ex,ey,ez,fixtheta2=True,runsimplex=True,xX0=layers)
    else: print(f"unsupported version of the fit_method")
    return chisq,ndof,nll,success



def fit_misalignment_fast(tracks, ndet2align, nparperdet, refdet, axes):
    cfg = config.Config().map
    
    ### map only aligned detectors to 0...ndet2align indices
    aligned_detectors = [d for d in cfg["detectors"] if d not in refdet]
    det_map = {det: i for i, det in enumerate(aligned_detectors)}
    
    ### pre-extract data into numpy arrays to avoid object overhead in the loop (this is a one-time cost)
    track_data = []
    for track in tracks:
        t_dets = []
        t_coords = [] # [x, y, z, ex, ey]
        for det in track.detectors:
            t_dets.append(det)
            t_coords.append([
                track.trkcls[det].xTnoGmm,
                track.trkcls[det].yTnoGmm,
                track.trkcls[det].zTnoGmm,
                utils.clserr_x(track.trkcls[det]),
                utils.clserr_y(track.trkcls[det])
            ])
        track_data.append((t_dets, np.array(t_coords), track_layers(track)))

    ### the cost function
    def metric_function_to_minimize(params):
        dx_f, dy_f, dt_f, _ = init_params(axes,ndet2align,params)
        total_metric = 0.0
        n_tracks = len(track_data)
        for dets, coords, layers in track_data:
            chisq,ndof,nll,success = RefitTrack_Fast(dets, coords, dx_f, dy_f, dt_f, refdet, det_map, layers)
            #########################
            ### important !!! #######
            if(not success):
                total_metric += 1e9 # Huge penalty
                continue
            #########################
            ### collect all results
            if(cfg["fit_method"]=="CHI2"):  total_metric += chisq
            elif(cfg["fit_method"]=="MLE"): total_metric += nll
            else: print("Error: fit_method unknown/not implemented")
            #########################
        return total_metric
    
    ### apply bounds from config
    ranges = []
    if "x"     in axes: ranges.extend([(cfg["alignmentbounds"]["dx"]["min"],    cfg["alignmentbounds"]["dx"]["max"])] * ndet2align)
    if "y"     in axes: ranges.extend([(cfg["alignmentbounds"]["dy"]["min"],    cfg["alignmentbounds"]["dy"]["max"])] * ndet2align)
    if "theta" in axes: ranges.extend([(cfg["alignmentbounds"]["theta"]["min"], cfg["alignmentbounds"]["theta"]["max"])] * ndet2align)
    range_params = tuple(ranges)
    
    #################################################
    #################################################
    #################################################
    minimizer = "scipy" ### or minuit
    params = None
    parerr = None
    parcov = None
    chisq  = None
    valid  = None
    n_params = nparperdet * ndet2align
    param_names = [f"p{i}" for i in range(n_params)]
    initial_values = np.zeros(n_params) ### initial guesses
    if(minimizer=="minuit"):
        ### create the Minuit object
        m = Minuit(metric_function_to_minimize, initial_values)
        for i, name in enumerate(param_names):
            m.var2pos[name] = i
            m.limits[name] = ranges[i]
            m.errors[name] = 0.001 if((i+1)%3==0) else 0.05  ### initial step size 0.1 mrad for thetas and 10 um for x/y
        ### the miminization call
        print("Starting Minuit Migrad Alignment with Hesse errors...")
        m.migrad()  ### the gradient descent
        m.hesse()   ### to get correlations
        params = np.array(m.values)
        parerr = np.array(m.errors) ### the calculated errors from Hesse
        parcov = m.covariance.tolist()
        chisq  = m.fval
        valid  = m.valid
    elif(minimizer=="scipy"):
        print("Starting Powell Alignment with Hesse errors...")
        # result = minimize(metric_function_to_minimize,initial_values,method='Nelder-Mead',options={'xatol':1e-4,'disp':True}) # Tolerance 0.1 micron
        result = minimize(metric_function_to_minimize, initial_values, method='Powell', bounds=range_params, options={'disp': True, 'maxiter':2000})
        params = result.x
        metric = result.fun
        valid  = result.success
        m = Minuit(metric_function_to_minimize, params)
        m.hesse() # This calculates the errors at the minimum found by Nelder-Mead
        parerr = np.array(m.errors) ### the calculated errors from Hesse
    ###########################################
    ###########################################
    ###########################################
    
    return params, parerr, parcov, metric, valid
    

####################################
####################################
####################################


if __name__ == "__main__":
    # get the start time
    st = time.time()
    
    #############################################
    ### Initialize Config in the main process ###
    config.init_config(configfile, False)
    cfg = config.Config().map
    config.show_config(cfg)
    #############################################
    
    
    ### get the file name
    tfilenamein = utils.make_run_dirs(cfg["inputfile"])
    
    
    ### the reference detector, if any
    if(len(refdet)>0):
        for det in refdet:
            if(det not in cfg["detectors"]):
                print("Unknown detector:",det," --> quitting")
                quit()
    

    ### the axes to align
    axes       = cfg["axes2align"]
    ndet2align = len(cfg["detectors"])-len(refdet)
    nparperdet = -1
    if  (axes=="xytheta"):                                nparperdet = 3
    elif(axes=="xy" or axes=="xtheta" or axes=="ytheta"): nparperdet = 2
    elif(axes=="x"  or axes=="y"      or axes=="theta"):  nparperdet = 1
    else:
        print("Unknown axes combination. Quitting.")
        quit()
    
    ### some histos
    histos     = {}
    NscanBins  = 50
    absRes     = 0.05
    nResBins   = 50
    nResBins2D = 80
    
    ### chi2
    name = "hChi2";       histos.update({ name: ROOT.TH1D(name,";#chi^{2};Tracks",200,0,50*4)})
    name = "hChi2_full";  histos.update({ name: ROOT.TH1D(name,";#chi^{2};Tracks",200,0,cfg["cut_chi2dof_max"]*4)})
    name = "hChi2_mid";   histos.update({ name: ROOT.TH1D(name,";#chi^{2};Tracks",200,0,200*4)})
    name = "hChi2_small"; histos.update({ name: ROOT.TH1D(name,";#chi^{2};Tracks",100,0,20*4)})
    name = "hChi2_zoom";  histos.update({ name: ROOT.TH1D(name,";#chi^{2};Tracks",200,0,5*4)})
    ### inclusive residuals
    name = f"h_residual_x_sml_inc"; histos.update( { name:ROOT.TH1D(name,det+";#Deltax_{LOO} [mm];Tracks",int(nResBins*0.6),-absRes*0.6,+absRes*0.6) } )
    name = f"h_residual_y_sml_inc"; histos.update( { name:ROOT.TH1D(name,det+";#Deltay_{LOO} [mm];Tracks",int(nResBins*0.6),-absRes*0.6,+absRes*0.6) } )
    name = f"h_residual_x_mid_inc"; histos.update( { name:ROOT.TH1D(name,det+";#Deltax_{LOO} [mm];Tracks",nResBins,-absRes*3,+absRes*3) } )
    name = f"h_residual_y_mid_inc"; histos.update( { name:ROOT.TH1D(name,det+";#Deltay_{LOO} [mm];Tracks",nResBins,-absRes*3,+absRes*3) } )
    name = f"h_residual_x_ful_inc"; histos.update( { name:ROOT.TH1D(name,det+";#Deltax_{LOO} [mm];Tracks",nResBins*2,-0.05,+0.05) } )
    name = f"h_residual_y_ful_inc"; histos.update( { name:ROOT.TH1D(name,det+";#Deltay_{LOO} [mm];Tracks",nResBins*2,-0.05,+0.05) } )
    ### inclusive response
    name = f"h_response_x_sml_inc"; histos.update( { name:ROOT.TH1D(name,det+";#Deltax_{LOO}/#sigma_{LOO};Tracks",50,-5,+5) } )
    name = f"h_response_y_sml_inc"; histos.update( { name:ROOT.TH1D(name,det+";#Deltay_{LOO}/#sigma_{LOO};Tracks",50,-5,+5) } )
    name = f"h_response_x_ful_inc"; histos.update( { name:ROOT.TH1D(name,det+";#Deltax_{LOO}/#sigma_{LOO};Tracks",50,-5,+5) } )
    name = f"h_response_y_ful_inc"; histos.update( { name:ROOT.TH1D(name,det+";#Deltay_{LOO}/#sigma_{LOO};Tracks",50,-5,+5) } )
    
    for det in cfg["detectors"]:
        
        ### cluster size
        name = f"h_cls_size_{det}"; histos.update( { name:ROOT.TH1D(name,det+";N^{pix};Tracks",6,0,6) } )
        name = f"h_cls_size_x_{det}"; histos.update( { name:ROOT.TH1D(name,det+";N_{x}^{pix};Tracks",6,0,6) } )
        name = f"h_cls_size_y_{det}"; histos.update( { name:ROOT.TH1D(name,det+";N_{y}^{pix};Tracks",6,0,6) } )
        ### residuals
        name = f"dx_{det}"; histos.update( {name:ROOT.TH1D(name,det+";dx [mm];#sum#Deltax [mm]",NscanBins,cfg["alignmentbounds"]["dx"]["min"],cfg["alignmentbounds"]["dx"]["max"])} )
        name = f"dy_{det}"; histos.update( {name:ROOT.TH1D(name,det+";dy [mm];#sum#Deltay [mm]",NscanBins,cfg["alignmentbounds"]["dy"]["min"],cfg["alignmentbounds"]["dy"]["max"])} )
        name = f"dt_{det}"; histos.update( {name:ROOT.TH1D(name,det+";d#theta [rad];#sum#Deltar [mm]",NscanBins,cfg["alignmentbounds"]["theta"]["min"],cfg["alignmentbounds"]["theta"]["max"])} )
        name = f"h_residual_x_{det}"; histos.update( {name:ROOT.TH1D(name,"det+;#Deltax_{LOO} [mm];Tracks",nResBins,-absRes*3,+absRes*3) } )
        name = f"h_residual_y_{det}"; histos.update( {name:ROOT.TH1D(name,"det+;#Deltay_{LOO} [mm];Tracks",nResBins,-absRes*3,+absRes*3) } )
        name = f"h_residual_x_mid_{det}"; histos.update( {name:ROOT.TH1D(name,det+";#Deltax_{LOO} [mm];Tracks",nResBins*2,-absRes*5,+absRes*5) } )
        name = f"h_residual_y_mid_{det}"; histos.update( {name:ROOT.TH1D(name,det+";#Deltay_{LOO} [mm];Tracks",nResBins*2,-absRes*5,+absRes*5) } )
        name = f"h_residual_xy_{det}";     histos.update( {name:ROOT.TH2D(name,det+";#Deltax_{LOO} [mm];#Deltay_{LOO} [mm];Tracks",nResBins2D,-absRes*3,+absRes*3, nResBins2D,-absRes*3,+absRes*3) } )
        name = f"h_residual_xy_mid_{det}"; histos.update( {name:ROOT.TH2D(name,det+";#Deltax_{LOO} [mm];#Deltay_{LOO} [mm];Tracks",nResBins2D,-absRes*5,+absRes*5, nResBins2D,-absRes*5,+absRes*5) } )
        name = f"h_response_x_{det}"; histos.update( {name:ROOT.TH1D(name,det+";#Deltax_{LOO}/#sigma_{LOO};Tracks",100,-12.5,+12.5) } )
        name = f"h_response_y_{det}"; histos.update( {name:ROOT.TH1D(name,det+";#Deltay_{LOO}/#sigma_{LOO};Tracks",100,-12.5,+12.5) } )

        ### the occupancy
        name = f"h_y_vs_x_{det}"; histos.update( {name:ROOT.TH2D(name,f"{det};x_{{trk}} [mm];y_{{trk}} [mm];Tracks", 128,-cfg["chipY"]/2.,+cfg["chipY"]/2., 128,-cfg["chipX"]/2.,+cfg["chipX"]/2.) } )
        ### the corelation of the residuals and the positions
        name = f"h_dx_vs_x_{det}"; histos.update( {name:ROOT.TH2D(name,f"{det};x_{{trk}} [mm];#Deltax_{{LOO}} [mm];Tracks", 128,-cfg["chipY"]/2.,+cfg["chipY"]/2., nResBins*2,-absRes*20,+absRes*20) } )
        name = f"h_dx_vs_y_{det}"; histos.update( {name:ROOT.TH2D(name,f"{det};y_{{trk}} [mm];#Deltax_{{LOO}} [mm];Tracks", 128,-cfg["chipX"]/2.,+cfg["chipX"]/2., nResBins*2,-absRes*20,+absRes*20) } )
        name = f"h_dy_vs_x_{det}"; histos.update( {name:ROOT.TH2D(name,f"{det};x_{{trk}} [mm];#Deltay_{{LOO}} [mm];Tracks", 128,-cfg["chipY"]/2.,+cfg["chipY"]/2., nResBins*2,-absRes*20,+absRes*20) } )
        name = f"h_dy_vs_y_{det}"; histos.update( {name:ROOT.TH2D(name,f"{det};y_{{trk}} [mm];#Deltay_{{LOO}} [mm];Tracks", 128,-cfg["chipX"]/2.,+cfg["chipX"]/2., nResBins*2,-absRes*20,+absRes*20) } )
        ### same but more ganular and zoomed in
        name = f"h_dx_vs_x_zoom_{det}"; histos.update( {name:ROOT.TH2D(name,f"{det};x_{{trk}} [mm];#Deltax_{{LOO}} [mm];Tracks", 500,-cfg["chipY"]/2.,+cfg["chipY"]/2.,  300,-0.1,+0.1) } )
        name = f"h_dx_vs_y_zoom_{det}"; histos.update( {name:ROOT.TH2D(name,f"{det};y_{{trk}} [mm];#Deltax_{{LOO}} [mm];Tracks", 1000,-cfg["chipX"]/2.,+cfg["chipX"]/2., 300,-0.1,+0.1) } )
        name = f"h_dy_vs_x_zoom_{det}"; histos.update( {name:ROOT.TH2D(name,f"{det};x_{{trk}} [mm];#Deltay_{{LOO}} [mm];Tracks", 500,-cfg["chipY"]/2.,+cfg["chipY"]/2.,  300,-0.1,+0.1) } )
        name = f"h_dy_vs_y_zoom_{det}"; histos.update( {name:ROOT.TH2D(name,f"{det};y_{{trk}} [mm];#Deltay_{{LOO}} [mm];Tracks", 1000,-cfg["chipX"]/2.,+cfg["chipX"]/2., 300,-0.1,+0.1) } )
        ### the 2D residuals
        name = f"h_residual_zeroshrcls_xy_{det}";     histos.update( { name:ROOT.TH2D(name,det+";#Deltax_{LOO} [mm];#Deltay_{LOO} [mm];Tracks",nResBins,-absRes*3,+absRes*3, nResBins,-absRes*3,+absRes*3) } )
        name = f"h_residual_zeroshrcls_xy_mid_{det}"; histos.update( { name:ROOT.TH2D(name,det+";#Deltax_{LOO} [mm];#Deltay_{LOO} [mm];Tracks",nResBins,-absRes*5,+absRes*5, nResBins,-absRes*5,+absRes*5) } )
        ### the dipole exit
        name = "hDipole"; histos.update({ name: ROOT.TH2D(name,"Dipole exit plane;x [mm];y [mm];Extrapolated Tracks",200,-80,+80, 200,-70,+90) })
        name = "hFlange"; histos.update({ name: ROOT.TH2D(name,"Dipole flange plane;x [mm];y [mm];Extrapolated Tracks",120,-80,+80, 120,-70,+90) })
        name = "hWindow"; histos.update({ name: ROOT.TH2D(name,"Vacuum window plane;x [mm];y [mm];Extrapolated Tracks",120,-70,+70, 120,50,+190) })
        ### residuals
        name = f"h_residual_x_sml_{det}"; histos.update( { name:ROOT.TH1D(name,det+";#Deltax_{LOO} [mm];Tracks",int(nResBins*0.6),-absRes*0.6,+absRes*0.6) } )
        name = f"h_residual_y_sml_{det}"; histos.update( { name:ROOT.TH1D(name,det+";#Deltay_{LOO} [mm];Tracks",int(nResBins*0.6),-absRes*0.6,+absRes*0.6) } )
        name = f"h_residual_x_mid_{det}"; histos.update( { name:ROOT.TH1D(name,det+";#Deltax_{LOO} [mm];Tracks",nResBins,-absRes*3,+absRes*3) } )
        name = f"h_residual_y_mid_{det}"; histos.update( { name:ROOT.TH1D(name,det+";#Deltay_{LOO} [mm];Tracks",nResBins,-absRes*3,+absRes*3) } )
        name = f"h_residual_x_ful_{det}"; histos.update( { name:ROOT.TH1D(name,det+";#Deltax_{LOO} [mm];Tracks",nResBins*2,-0.05,+0.05) } )
        name = f"h_residual_y_ful_{det}"; histos.update( { name:ROOT.TH1D(name,det+";#Deltay_{LOO} [mm];Tracks",nResBins*2,-0.05,+0.05) } )
        ### response
        name = f"h_response_x_sml_{det}"; histos.update( { name:ROOT.TH1D(name,det+";#Deltax_{LOO}/#sigma_{LOO};Tracks",50,-5,+5) } )
        name = f"h_response_y_sml_{det}"; histos.update( { name:ROOT.TH1D(name,det+";#Deltay_{LOO}/#sigma_{LOO};Tracks",50,-5,+5) } )
        name = f"h_response_x_ful_{det}"; histos.update( { name:ROOT.TH1D(name,det+";#Deltax_{LOO}/#sigma_{LOO};Tracks",50,-5,+5) } )
        name = f"h_response_y_ful_{det}"; histos.update( { name:ROOT.TH1D(name,det+";#Deltay_{LOO}/#sigma_{LOO};Tracks",50,-5,+5) } )
    
    dipole = ROOT.TPolyLine()
    xMinD = cfg["xDipoleExitMin"]
    xMaxD = cfg["xDipoleExitMax"]
    yMinD = cfg["yDipoleExitMin"]
    yMaxD = cfg["yDipoleExitMax"]    
    dipole.SetNextPoint(xMinD,yMinD)
    dipole.SetNextPoint(xMinD,yMaxD)
    dipole.SetNextPoint(xMaxD,yMaxD)
    dipole.SetNextPoint(xMaxD,yMinD)
    dipole.SetNextPoint(xMinD,yMinD)
    dipole.SetLineColor(ROOT.kBlue)
    dipole.SetLineWidth(1)

    flange = ROOT.TPolyLine()
    xMinF = cfg["xFlangeMin"]
    xMaxF = cfg["xFlangeMax"]
    yMinF = cfg["yFlangeMin"]
    yMaxF = cfg["yFlangeMax"]    
    flange.SetNextPoint(xMinF,yMinF)
    flange.SetNextPoint(xMinF,yMaxF)
    flange.SetNextPoint(xMaxF,yMaxF)
    flange.SetNextPoint(xMaxF,yMinF)
    flange.SetNextPoint(xMinF,yMinF)
    flange.SetLineColor(ROOT.kAzure+1)
    flange.SetLineWidth(1)
    
    window = ROOT.TPolyLine()
    xMinW = -cfg["xWindowWidth"]/2.
    xMaxW = +cfg["xWindowWidth"]/2.
    yMinW = cfg["yWindowMin"]
    yMaxW = cfg["yWindowMin"]+cfg["yWindowHeight"]
    window.SetNextPoint(xMinW,yMinW)
    window.SetNextPoint(xMinW,yMaxW)
    window.SetNextPoint(xMaxW,yMaxW)
    window.SetNextPoint(xMaxW,yMinW)
    window.SetNextPoint(xMinW,yMinW)    
    window.SetLineColor(ROOT.kBlue)
    window.SetLineWidth(1)
    
    
    ### Correctly map only aligned detectors to 0...ndet2align indices
    aligned_detectors = [d for d in cfg["detectors"] if d not in refdet]
    det_map = {det: i for i, det in enumerate(aligned_detectors)}
    
    
    ###################################
    ### first bundle the files into one
    
    inputfile=cfg["inputfile"]
    print(f'inputfile={cfg["inputfile"]}')
    rootfile = inputfile.split("/")[-1]
    basepath_with_slash = inputfile.replace(rootfile,"")
    basepath = basepath_with_slash[:-1]
    print(f'basepath={basepath}')
    
    # basepath = "data/e320_prototype_beam_Jun102026_noalignment/runs"
    runpath  = "run_0000"
    fprfx    = "tree_Run"
    pklfiles = []
    for run in runs:
        pklfiles.append( f"{basepath}/{runpath}{run}/{fprfx}{run}_alltrks.pkl" )
    
    
    ### to randomize uniformly N tracks per run
    rnd = ROOT.TRandom()
    rnd.SetSeed(1234)
    
    rnd_tracks = []
    for path in pklfiles:
        with open(path,'rb') as handle:
            selected_data = []
            ### select the good tracks
            for itrk,entry in enumerate(utils.read_pickle_stream(handle)):
                track  = entry["track"]
                runnum = entry["eudaq_run_num"]
                if(not pass_alignment_selections(track,itrk)): continue
                if(not tilted_butterfly_RoI_cut(track,runnum)): continue
                selected_data.append( entry )

            ### select the track indices randomly per run
            Ndata = len(selected_data)
            itrk_to_pick = []
            if(trksperrun>0):
                for i in range(trksperrun):
                    itrk = int(rnd.Uniform(0,Ndata))
                    if(itrk>Ndata-1): itrk = Ndata-1
                    itrk_to_pick.append( itrk )
            else:
                for itrk in range(Ndata):
                    itrk_to_pick.append( itrk )
            
            ### fill the tracks array to use
            for itrk in itrk_to_pick:
                run   = selected_data[itrk]["eudaq_run_num"]
                track = selected_data[itrk]["track"]
                thistrk = {"run":run, "itrk":itrk, "track":track}
                rnd_tracks.append( thistrk )
            
    fpklname = "plots/e320_Jun102026_radtrks.pkl"
    fpkltrks = open(fpklname,'wb')
    pickle.dump(rnd_tracks,fpkltrks,protocol=pickle.HIGHEST_PROTOCOL) ### dump to pickle
    fpkltrks.close()
    print(f"Done collecting {len(rnd_tracks)} tracks with {trksperrun} tracks per run from {len(runs)} runs")
    
    
    
    
    
    ### save all good tracks
    goodtracks  = []
    chisqtot0   = 0
    chisq0      = 0
    nll0        = 0
    alltracks   = 0
    ngoodtracks = 0
    for rndtrk in rnd_tracks:
        run   = rndtrk["run"]
        itrk  = rndtrk["itrk"]
        track = rndtrk["track"]
        if(alltracks%50==0 and alltracks>0): print(f"Reading track #{alltracks} itrk={itrk} from run={run}")
        alltracks += 1
        
        histos["hChi2"].Fill(track.chi2ndof)
        histos["hChi2_full"].Fill(track.chi2ndof)
        histos["hChi2_mid"].Fill(track.chi2ndof)
        histos["hChi2_small"].Fill(track.chi2ndof)
        histos["hChi2_zoom"].Fill(track.chi2ndof)
        
        t_dets = []
        t_coords = [] # [x, y, z, ex, ey]
        for det in track.detectors:
            t_dets.append(det)
            t_coords.append([track.trkcls[det].xTnoGmm,
                             track.trkcls[det].yTnoGmm,
                             track.trkcls[det].zTnoGmm,
                             utils.clserr_x(track.trkcls[det]),
                             utils.clserr_y(track.trkcls[det])
                         ])
        n_params = nparperdet * ndet2align
        dx_f, dy_f, dt_f, _ = init_params(axes, ndet2align, np.zeros(n_params))
        chisq,ndof,nll,success = RefitTrack_Fast(t_dets, np.array(t_coords), dx_f, dy_f, dt_f, refdet, det_map, track_layers(track))
        chi2dof = chisq/ndof
        
        ### TODO: this is new
        if(not success): continue
        
        ### fill histos
        loo = mle_fit.loo_track(track) ### leave-one-out residuals of all hits, once per track
        for det in track.detectors:
            fill_track_histos(histos,track,det,loo)
        
        ### count and proceed
        if(ngoodtracks%25==0 and ngoodtracks>0): print(f"Added {ngoodtracks} tracks")
        
        ngoodtracks   += 1
        chisq0        += chi2dof
        nll0          += nll if(nll is not None and cfg["fit_method"]=="MLE") else 0
        chisqtot0     += chisq
        
        goodtracks.append(track)

    ### summarize
    chisq0 = chisq0/ngoodtracks
    nll0   = nll0/ngoodtracks
    print(f"Done collecting {ngoodtracks} tracks (out of {alltracks}) with chisqtot0={chisqtot0} and nll0={nll0}. Now going to fit misalignments\n\n")
    
    
    
    ### save plots as root and pdf
    fbasename    = tfilenamein.split("/")[1]
    frootnameout = f"{fbasename}_aligment_scan_inputs_{trksperrun}_{runname}.root"
    fpdfnameout  = f"{fbasename}_aligment_scan_inputs_{trksperrun}_{runname}.pdf"
    
    ### x-y in chips
    cnv = ROOT.TCanvas("cnv","",1500,500)
    cnv.Divide(5,1)
    for idet,det in enumerate(cfg["detectors"]):
        cnv.cd(idet+1)
        ROOT.gPad.SetTicks(1,1)
        histos[f"h_y_vs_x_{det}"].Draw("col")
        ROOT.gPad.RedrawAxis()
    cnv.Update()
    cnv.SaveAs(f"{fpdfnameout}(")
    del cnv
    
    ### x-y dipole etc
    cnv = ROOT.TCanvas("cnv","",1500,500)
    cnv.Divide(3,1)
    cnv.cd(1)
    ROOT.gPad.SetTicks(1,1)
    histos[f"hDipole"].Draw("col")
    dipole.Draw()
    ROOT.gPad.RedrawAxis()
    cnv.cd(2)
    ROOT.gPad.SetTicks(1,1)
    histos[f"hFlange"].Draw("col")
    flange.Draw()
    ROOT.gPad.RedrawAxis()
    cnv.cd(3)
    ROOT.gPad.SetTicks(1,1)
    histos[f"hWindow"].Draw("col")
    window.Draw()
    ROOT.gPad.RedrawAxis()
    cnv.Update()
    cnv.SaveAs(f"{fpdfnameout}(")
    del cnv
    
    #######
    cnv = ROOT.TCanvas("cnv","",2500,500)
    cnv.Divide(5,1)
    for idet,det in enumerate(cfg["detectors"]):
        cnv.cd(idet+1)
        ROOT.gPad.SetTicks(1,1)
        histos[f"h_residual_zeroshrcls_xy_{det}"].Draw("colz")
        ROOT.gPad.RedrawAxis()
    cnv.Update()
    cnv.SaveAs(f"{fpdfnameout}")
    del cnv
    cnv = ROOT.TCanvas("cnv","",2500,500)
    cnv.Divide(5,1)
    for idet,det in enumerate(cfg["detectors"]):
        cnv.cd(idet+1)
        ROOT.gPad.SetTicks(1,1)
        histos[f"h_residual_zeroshrcls_xy_mid_{det}"].Draw("colz")
        ROOT.gPad.RedrawAxis()
    cnv.Update()
    cnv.SaveAs(f"{fpdfnameout}")
    del cnv
    
    #######
    cnv = ROOT.TCanvas("cnv","",2500,500)
    cnv.Divide(5,1)
    for idet,det in enumerate(cfg["detectors"]):
        cnv.cd(idet+1)
        ROOT.gPad.SetTicks(1,1)
        ROOT.gPad.SetLogy()
        hmax = -1
        hmax = histos[f"h_cls_size_{det}"].GetMaximum() if(histos[f"h_cls_size_{det}"].GetMaximum()>hmax) else hmax
        hmax = histos[f"h_cls_size_x_{det}"].GetMaximum() if(histos[f"h_cls_size_x_{det}"].GetMaximum()>hmax) else hmax
        hmax = histos[f"h_cls_size_y_{det}"].GetMaximum() if(histos[f"h_cls_size_y_{det}"].GetMaximum()>hmax) else hmax
        hmax *= 5
        histos[f"h_cls_size_{det}"].SetMaximum(hmax)
        histos[f"h_cls_size_x_{det}"].SetMaximum(hmax)
        histos[f"h_cls_size_y_{det}"].SetMaximum(hmax)
        histos[f"h_cls_size_{det}"].SetLineColor(ROOT.kBlack)
        histos[f"h_cls_size_x_{det}"].SetLineColor(ROOT.kRed)
        histos[f"h_cls_size_y_{det}"].SetLineColor(ROOT.kBlue)        
        histos[f"h_cls_size_{det}"].Draw("hist")
        histos[f"h_cls_size_x_{det}"].Draw("hist same")
        histos[f"h_cls_size_y_{det}"].Draw("hist same")
        ROOT.gPad.RedrawAxis()
    cnv.Update()
    cnv.SaveAs(f"{fpdfnameout}")
    del cnv
    
    #######
    cnv = ROOT.TCanvas("cnv","",1500,500)
    cnv.Divide(5,1)
    for idet,det in enumerate(cfg["detectors"]):
        cnv.cd(idet+1)
        ROOT.gPad.SetTicks(1,1)
        histos[f"h_dx_vs_x_{det}"].Draw("col")
        ROOT.gPad.RedrawAxis()
    cnv.Update()
    cnv.SaveAs(f"{fpdfnameout}")
    del cnv
    cnv = ROOT.TCanvas("cnv","",1500,500)
    cnv.Divide(5,1)
    for idet,det in enumerate(cfg["detectors"]):
        cnv.cd(idet+1)
        ROOT.gPad.SetTicks(1,1)
        histos[f"h_dx_vs_x_zoom_{det}"].Draw("col")
        ROOT.gPad.RedrawAxis()
    cnv.Update()
    cnv.SaveAs(f"{fpdfnameout}")
    del cnv
    cnv = ROOT.TCanvas("cnv","",1500,500)
    cnv.Divide(5,1)
    for idet,det in enumerate(cfg["detectors"]):
        cnv.cd(idet+1)
        ROOT.gPad.SetTicks(1,1)
        histos[f"h_dx_vs_y_{det}"].Draw("col")
        ROOT.gPad.RedrawAxis()
    cnv.Update()
    cnv.SaveAs(f"{fpdfnameout}")
    del cnv
    
    cnv = ROOT.TCanvas("cnv","",1500,500)
    cnv.Divide(5,1)
    for idet,det in enumerate(cfg["detectors"]):
        cnv.cd(idet+1)
        ROOT.gPad.SetTicks(1,1)
        histos[f"h_dx_vs_y_zoom_{det}"].Draw("col")
        ROOT.gPad.RedrawAxis()
    cnv.Update()
    cnv.SaveAs(f"{fpdfnameout}")
    del cnv
    cnv = ROOT.TCanvas("cnv","",1500,500)
    cnv.Divide(5,1)
    for idet,det in enumerate(cfg["detectors"]):
        cnv.cd(idet+1)
        ROOT.gPad.SetTicks(1,1)
        histos[f"h_dy_vs_x_{det}"].Draw("col")
        ROOT.gPad.RedrawAxis()
    cnv.Update()
    cnv.SaveAs(f"{fpdfnameout}")
    del cnv
    cnv = ROOT.TCanvas("cnv","",1500,500)
    cnv.Divide(5,1)
    for idet,det in enumerate(cfg["detectors"]):
        cnv.cd(idet+1)
        ROOT.gPad.SetTicks(1,1)
        histos[f"h_dy_vs_x_zoom_{det}"].Draw("col")
        ROOT.gPad.RedrawAxis()
    cnv.Update()
    cnv.SaveAs(f"{fpdfnameout}")
    del cnv
    cnv = ROOT.TCanvas("cnv","",1500,500)
    cnv.Divide(5,1)
    for idet,det in enumerate(cfg["detectors"]):
        cnv.cd(idet+1)
        ROOT.gPad.SetTicks(1,1)
        histos[f"h_dy_vs_y_{det}"].Draw("col")
        ROOT.gPad.RedrawAxis()
    cnv.Update()
    cnv.SaveAs(f"{fpdfnameout}")
    del cnv
    cnv = ROOT.TCanvas("cnv","",1500,500)
    cnv.Divide(5,1)
    for idet,det in enumerate(cfg["detectors"]):
        cnv.cd(idet+1)
        ROOT.gPad.SetTicks(1,1)
        histos[f"h_dy_vs_y_zoom_{det}"].Draw("col")
        ROOT.gPad.RedrawAxis()
    cnv.Update()
    cnv.SaveAs(f"{fpdfnameout}")
    del cnv
    #######
    cnv = ROOT.TCanvas("cnv","",500,500)
    cnv.SetTicks(1,1)
    histos["hChi2"].Draw("hist")
    cnv.SetLogy()
    cnv.RedrawAxis()
    cnv.Update()
    cnv.SaveAs(f"{fpdfnameout}")
    del cnv
    cnv = ROOT.TCanvas("cnv","",500,500)
    cnv.SetTicks(1,1)
    histos["hChi2_full"].Draw("hist")
    cnv.SetLogy()
    cnv.RedrawAxis()
    cnv.Update()
    cnv.SaveAs(f"{fpdfnameout}")
    del cnv
    cnv = ROOT.TCanvas("cnv","",500,500)
    cnv.SetTicks(1,1)
    histos["hChi2_mid"].Draw("hist")
    cnv.SetLogy()
    cnv.RedrawAxis()
    cnv.Update()
    cnv.SaveAs(f"{fpdfnameout}")
    del cnv
    cnv = ROOT.TCanvas("cnv","",500,500)
    cnv.SetTicks(1,1)
    histos["hChi2_small"].Draw("hist")
    cnv.RedrawAxis()
    cnv.Update()
    cnv.SaveAs(f"{fpdfnameout}")
    del cnv
    
    
    cnv = ROOT.TCanvas("cnv","",2500,500)
    cnv.Divide(5,1)
    for idet,det in enumerate(cfg["detectors"]):
        cnv.cd(idet+1)
        ROOT.gPad.SetTicks(1,1)
        histos[f"h_residual_x_ful_{det}"].Draw("col")
        ROOT.gPad.RedrawAxis()
    cnv.Update()
    cnv.SaveAs(f"{fpdfnameout}")
    del cnv
    cnv = ROOT.TCanvas("cnv","",2500,500)
    cnv.Divide(5,1)
    for idet,det in enumerate(cfg["detectors"]):
        cnv.cd(idet+1)
        ROOT.gPad.SetTicks(1,1)
        histos[f"h_residual_y_ful_{det}"].Draw("col")
        ROOT.gPad.RedrawAxis()
    cnv.Update()
    cnv.SaveAs(f"{fpdfnameout}")
    del cnv
    
    
    cnv = ROOT.TCanvas("cnv","",2500,500)
    cnv.Divide(5,1)
    for idet,det in enumerate(cfg["detectors"]):
        cnv.cd(idet+1)
        ROOT.gPad.SetTicks(1,1)
        histos[f"h_response_x_ful_{det}"].Draw("col")
        ROOT.gPad.RedrawAxis()
    cnv.Update()
    cnv.SaveAs(f"{fpdfnameout}")
    del cnv
    cnv = ROOT.TCanvas("cnv","",2500,500)
    cnv.Divide(5,1)
    for idet,det in enumerate(cfg["detectors"]):
        cnv.cd(idet+1)
        ROOT.gPad.SetTicks(1,1)
        histos[f"h_response_y_ful_{det}"].Draw("col")
        ROOT.gPad.RedrawAxis()
    cnv.Update()
    cnv.SaveAs(f"{fpdfnameout}")
    del cnv
    
    
    cnv = ROOT.TCanvas("cnv","",500,500)
    cnv.SetTicks(1,1)
    # histos["h_residual_x_ful_inc"].Draw("hist")
    ###
    histos["h_residual_x_ful_inc"].SetMinimum(0)
    histos["h_residual_x_ful_inc"].SetMarkerSize(0.8)
    histos["h_residual_x_ful_inc"].SetMarkerStyle(20)
    histos["h_residual_x_ful_inc"].SetMarkerColor(ROOT.kBlack)
    histos["h_residual_x_ful_inc"].SetLineColor(ROOT.kBlack)
    histos["h_residual_x_ful_inc"].Draw("e1p")
    xmin = histos["h_residual_x_ful_inc"].GetXaxis().GetXmin()
    xmax = histos["h_residual_x_ful_inc"].GetXaxis().GetXmax()
    mm2um = 1e3
    func,h_band_resx = fit1(histos["h_residual_x_ful_inc"],ROOT.kBlue,xmin,xmax)
    # h_band_resx.Draw("e4 same")
    # h.Draw("e1p same")
    # func.Draw("same")
    s = ROOT.TLatex()
    s.SetNDC(1)
    s.SetTextAlign(13)
    s.SetTextColor(ROOT.kBlack)
    s.SetTextFont(22)
    s.SetTextSize(0.06)
    s.DrawLatex(0.2,0.85,ROOT.Form("#mu = %.2f#pm%.2f #mum" % (mm2um*func.GetParameter(1),mm2um*func.GetParError(1))))
    s.DrawLatex(0.2,0.78,ROOT.Form("#sigma = %.2f#pm%.2f #mum" % (mm2um*func.GetParameter(2),mm2um*func.GetParError(2))))
    ###
    cnv.RedrawAxis()
    cnv.Update()
    cnv.SaveAs(f"{fpdfnameout}")
    del cnv
    cnv = ROOT.TCanvas("cnv","",500,500)
    cnv.SetTicks(1,1)
    # histos["h_residual_y_ful_inc"].Draw("hist")
    ###
    histos["h_residual_y_ful_inc"].SetMinimum(0)
    histos["h_residual_y_ful_inc"].SetMarkerSize(0.8)
    histos["h_residual_y_ful_inc"].SetMarkerStyle(20)
    histos["h_residual_y_ful_inc"].SetMarkerColor(ROOT.kBlack)
    histos["h_residual_y_ful_inc"].SetLineColor(ROOT.kBlack)
    histos["h_residual_y_ful_inc"].Draw("e1p")
    xmin = histos["h_residual_y_ful_inc"].GetXaxis().GetXmin()
    xmax = histos["h_residual_y_ful_inc"].GetXaxis().GetXmax()
    mm2um = 1e3
    func,h_band_resx = fit1(histos["h_residual_y_ful_inc"],ROOT.kBlue,xmin,xmax)
    # h_band_resx.Draw("e4 same")
    # h.Draw("e1p same")
    # func.Draw("same")
    s = ROOT.TLatex()
    s.SetNDC(1)
    s.SetTextAlign(13)
    s.SetTextColor(ROOT.kBlack)
    s.SetTextFont(22)
    s.SetTextSize(0.06)
    s.DrawLatex(0.2,0.85,ROOT.Form("#mu = %.2f#pm%.2f #mum" % (mm2um*func.GetParameter(1),mm2um*func.GetParError(1))))
    s.DrawLatex(0.2,0.78,ROOT.Form("#sigma = %.2f#pm%.2f #mum" % (mm2um*func.GetParameter(2),mm2um*func.GetParError(2))))
    ###
    cnv.RedrawAxis()
    cnv.Update()
    cnv.SaveAs(f"{fpdfnameout}")
    del cnv
    
    
    cnv = ROOT.TCanvas("cnv","",500,500)
    cnv.SetTicks(1,1)
    # histos["h_response_x_ful_inc"].Draw("hist")
    ###
    histos["h_response_x_ful_inc"].SetMinimum(0)
    histos["h_response_x_ful_inc"].SetMarkerSize(0.8)
    histos["h_response_x_ful_inc"].SetMarkerStyle(20)
    histos["h_response_x_ful_inc"].SetMarkerColor(ROOT.kBlack)
    histos["h_response_x_ful_inc"].SetLineColor(ROOT.kBlack)
    histos["h_response_x_ful_inc"].Draw("e1p")
    xmin = histos["h_response_x_ful_inc"].GetXaxis().GetXmin()
    xmax = histos["h_response_x_ful_inc"].GetXaxis().GetXmax()
    mm2um = 1e3
    func,h_band_resx = fit1(histos["h_response_x_ful_inc"],ROOT.kBlue,xmin,xmax)
    # h_band_resx.Draw("e4 same")
    # h.Draw("e1p same")
    # func.Draw("same")
    s = ROOT.TLatex()
    s.SetNDC(1)
    s.SetTextAlign(13)
    s.SetTextColor(ROOT.kBlack)
    s.SetTextFont(22)
    s.SetTextSize(0.06)
    s.DrawLatex(0.2,0.85,ROOT.Form("#mu = %.2f#pm%.2f" % (func.GetParameter(1),func.GetParError(1))))
    s.DrawLatex(0.2,0.78,ROOT.Form("#sigma = %.2f#pm%.2f" % (func.GetParameter(2),func.GetParError(2))))
    ###
    cnv.RedrawAxis()
    cnv.Update()
    cnv.SaveAs(f"{fpdfnameout}")
    del cnv
    cnv = ROOT.TCanvas("cnv","",500,500)
    cnv.SetTicks(1,1)
    # histos["h_response_y_ful_inc"].Draw("hist")
    ###
    histos["h_response_y_ful_inc"].SetMinimum(0)
    histos["h_response_y_ful_inc"].SetMarkerSize(0.8)
    histos["h_response_y_ful_inc"].SetMarkerStyle(20)
    histos["h_response_y_ful_inc"].SetMarkerColor(ROOT.kBlack)
    histos["h_response_y_ful_inc"].SetLineColor(ROOT.kBlack)
    histos["h_response_y_ful_inc"].Draw("e1p")
    xmin = histos["h_response_y_ful_inc"].GetXaxis().GetXmin()
    xmax = histos["h_response_y_ful_inc"].GetXaxis().GetXmax()
    mm2um = 1e3
    func,h_band_resx = fit1(histos["h_response_y_ful_inc"],ROOT.kBlue,xmin,xmax)
    # h_band_resx.Draw("e4 same")
    # h.Draw("e1p same")
    # func.Draw("same")
    s = ROOT.TLatex()
    s.SetNDC(1)
    s.SetTextAlign(13)
    s.SetTextColor(ROOT.kBlack)
    s.SetTextFont(22)
    s.SetTextSize(0.06)
    s.DrawLatex(0.2,0.85,ROOT.Form("#mu = %.2f#pm%.2f" % (func.GetParameter(1),func.GetParError(1))))
    s.DrawLatex(0.2,0.78,ROOT.Form("#sigma = %.2f#pm%.2f" % (func.GetParameter(2),func.GetParError(2))))
    ###
    cnv.RedrawAxis()
    cnv.Update()
    cnv.SaveAs(f"{fpdfnameout})")
    del cnv
    
    
    
    ### save histos
    fOut = ROOT.TFile(frootnameout,"RECREATE")
    fOut.cd()
    for hname,hist in histos.items(): hist.Write()
    fOut.Write()
    fOut.Close()
    ###################
    
    
    ### if just plot
    if(plotonly): quit()
    else:         print("\n")
    
    
    ### check if there are enough tracks
    if(ngoodtracks<cfg["alignmentmintrks"]):
        print(f'Too few tracks collected ({ngoodtracks}) for the chi2/dof window chi2dofalgnrange={cfg["chi2dofalgnrange"]} --> try to increase it in the config file.')
        print("Quitting")
        quit()
    
    
    
    #######################
    ### Run the fit !!! ###
    #######################
    params, parerr, parcov, metric, success = fit_misalignment_fast(goodtracks,ndet2align,nparperdet,refdet,axes)
    

    ########################
    ### and now check it ###
    ########################
    chisqtot1   = 0
    chisq1      = 0
    nll1        = 0 
    ngoodtracks = 0
    dxFinal,dyFinal,thetaFinal,nparperdet = init_params(axes,ndet2align,params)
    for track in goodtracks:
        t_dets = []
        t_coords = [] # [x, y, z, ex, ey]
        for det in track.detectors:
            t_dets.append(det)
            t_coords.append([track.trkcls[det].xTnoGmm,
                             track.trkcls[det].yTnoGmm,
                             track.trkcls[det].zTnoGmm,
                             utils.clserr_x(track.trkcls[det]),
                             utils.clserr_y(track.trkcls[det])
                         ])
        n_params = nparperdet * ndet2align
        chisq,ndof,nll,success = RefitTrack_Fast(t_dets, np.array(t_coords), dxFinal,dyFinal,thetaFinal, refdet, det_map, track_layers(track))
        
        #############################
        ### important!!! ############
        if(not success): continue ###
        #############################
        
        nll1        += nll if(nll is not None and cfg["fit_method"]=="MLE") else 0
        chi2dof     = chisq/ndof
        ngoodtracks += 1
        chisq1      += chi2dof
        chisqtot1   += chisq

    nll1   = nll1/ngoodtracks
    chisq1 = chisq1/ngoodtracks
    
    
    ### sumarize
    print("\n----------------------------------------")
    print(f"Alignment axes: {axes}")
    if(len(refdet)>0): print(f"Reference detectors: {refdet}")
    else:              print(f"No reference detector")
    print(f"Tracks used: {ngoodtracks}")
    print(f"Success?     {success}")
    if(cfg["fit_method"]=="MLE"): print(f"nll:     {nll1:3f} (original: {nll0:3f})")
    print(f"chi2:        {chisqtot1:3f} (original: {chisqtot0:3f})")
    print(f"theta final: {thetaFinal}")
    print(f"Parameters:  {params}")
    print(f"Errors:      {parerr}")
    print("----------------------------------------\n")
    ### NOTE: the numbers below assume the pickles being read were produced by
    ### multiproc_analyzer.py with EXACTLY the misalignment currently in this config,
    ### because the cluster coordinates already carry it and what is fitted here is only
    ### the leftover. after pasting a new misalignment into the config, re-run
    ### multiproc_analyzer.py before fitting again - otherwise the same leftover is
    ### measured a second time and gets counted twice. the "this iteration only" line
    ### should shrink towards zero from one iteration to the next; if it does not, the
    ### tracks were most likely not reproduced with the updated config.
    salignment = "misalignment = "
    ### the increment fitted in THIS iteration, printed next to the accumulated total
    sincrement = "this iteration only: "
    k = 0
    for det in cfg["detectors"]:
        if(det in refdet):
            salignment += f'{det}:dx={cfg["misalignment"][det]["dx"]:.2E},dy={cfg["misalignment"][det]["dy"]:.2E},theta={cfg["misalignment"][det]["theta"]:.2E} '
            sincrement += f"{det}:dx=0.00E+00,dy=0.00E+00,theta=0.00E+00 " ### reference detector, not fitted
        else:
            ### the clusters already carry the misalignment of this config, so what was just
            ### fitted is the LEFTOVER on top of it and the two have to be composed, not added.
            ### applying (dx0,dy0,th0) and then (dxf,dyf,thf) is the same as applying once:
            ###   theta = th0 + thf   and   d = R(thf)*d0 + df
            ### so the old offset must be rotated by the NEW angle before adding. adding them
            ### directly is only right on the first iteration, where the old offset is still 0.
            dx0 = cfg["misalignment"][det]["dx"]
            dy0 = cfg["misalignment"][det]["dy"]
            dx0r,dy0r = utils.rotate(thetaFinal[k],dx0,dy0)
            dx = dxFinal[k]    + dx0r
            dy = dyFinal[k]    + dy0r
            dt = thetaFinal[k] + cfg["misalignment"][det]["theta"]
            salignment += f"{det}:dx={dx:.2E},dy={dy:.2E},theta={dt:.2E} "
            ### show the step separately from the total, so a diverging iteration is visible
            sincrement += f"{det}:dx={dxFinal[k]:.2E},dy={dyFinal[k]:.2E},theta={thetaFinal[k]:.2E} "
            k += 1
    print(sincrement)
    print(salignment)
    
    # get the end time
    et = time.time()
    # get the execution time
    elapsed_time = et - st
    print(f'ֿֿ\nExecution time: {elapsed_time}, seconds')
