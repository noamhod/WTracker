# WTracker - written by Noam Tal Hod (noam.hod@weizmann.ac.il)
"""The histograms and outline shapes of the analysis step (port of book_histos / book_shapes of
scripts/pickle_analyzer.py; names, binnings and booking order unchanged)."""
import numpy as np

from ..io.rootenv import import_root
from ..reco.histograms import book_mctruth_production, log_binning
from .helpers import TRKTYPES, zELIwall

ROOT = import_root()


def book_histos(cfg, geo):
    ### some histos
    histos = {}
    
    trkarr = log_binning(75,0.5,3000)
    ntrkarr = len(trkarr)-1

    theta1arr = log_binning(100,1e-13,1e-1)
    ntheta1arr = len(theta1arr)-1
    
    theta2arr = log_binning(100,1e-22,1e-3)
    ntheta2arr = len(theta2arr)-1

    relerrarr_small  = log_binning(100,1e-3,100)
    nrelerrarr_small = len(relerrarr_small)-1
    relerrarr_large  = log_binning(100,1,200)
    nrelerrarr_large = len(relerrarr_large)-1
    
    histos.update({ "hTriggers": ROOT.TH1D("hTriggers",";;Triggers",2,0,2)})
    histos["hTriggers"].GetXaxis().SetBinLabel(1,"All")
    histos["hTriggers"].GetXaxis().SetBinLabel(2,"Good")
    
    histos.update({ "hTriggersParity": ROOT.TH1D("hTriggersParity",";;Triggers",5,0,5)})
    histos["hTriggersParity"].GetXaxis().SetBinLabel(1,"All")
    histos["hTriggersParity"].GetXaxis().SetBinLabel(2,"Good")
    histos["hTriggersParity"].GetXaxis().SetBinLabel(3,"Unshut")
    histos["hTriggersParity"].GetXaxis().SetBinLabel(4,"Even")
    histos["hTriggersParity"].GetXaxis().SetBinLabel(5,"Odd")

    histos.update( { "h_nPixels_full_even"         : ROOT.TH1D("h_nPixels_full_even",";N_{pixels}/layer;Events",300,0,3000) } )
    histos.update( { "h_nPixels_full_odd"          : ROOT.TH1D("h_nPixels_full_odd",";N_{pixels}/layer;Events",300,0,3000) } )
    histos.update( { "h_nClusters_full_even"       : ROOT.TH1D("h_nClusters_full_even",";N_{clusters}/layer;Events",1500,0,1500) } )
    histos.update( { "h_nClusters_full_odd"        : ROOT.TH1D("h_nClusters_full_odd",";N_{clusters}/layer;Events",1500,0,1500) } )
    histos.update( { "h_nPixels_full_shuttered"    : ROOT.TH1D("h_nPixels_full_shuttered",";N_{pixels}/layer;Events",300,0,3000) } )
    histos.update( { "h_nClusters_full_shuttered"  : ROOT.TH1D("h_nClusters_full_shuttered",";N_{clusters}/layer;Events",150,0,1500) } )
    
    histos.update( { "h_nPixels_even"         : ROOT.TH1D("h_nPixels_even",";N_{pixels}/layer;Events",200,0,200) } )
    histos.update( { "h_nPixels_odd"          : ROOT.TH1D("h_nPixels_odd",";N_{pixels}/layer;Events",200,0,200) } )
    histos.update( { "h_nClusters_even"       : ROOT.TH1D("h_nClusters_even",";N_{clusters}/layer;Events",100,0,100) } )
    histos.update( { "h_nClusters_odd"        : ROOT.TH1D("h_nClusters_odd",";N_{clusters}/layer;Events",100,0,100) } )
    histos.update( { "h_nPixels_shuttered"    : ROOT.TH1D("h_nPixels_shuttered",";N_{pixels}/layer;Events",50,0,50) } )
    histos.update( { "h_nClusters_shuttered"  : ROOT.TH1D("h_nClusters_shuttered",";N_{clusters}/layer;Events",20,0,20) } )
    
    histos.update( { "h_nTunnels"             : ROOT.TH1D("h_nTunnels",";N_{tunnels}/Event;Events",250,0,250) } )
    histos.update( { "h_nTunnels_log"         : ROOT.TH1D("h_nTunnels_log",";N_{tunnels}/Event;Events",ntrkarr,trkarr) } )
    histos.update( { "h_nTunnels_full"        : ROOT.TH1D("h_nTunnels_full",";N_{tunnels}/Event;Events",2000,0,20000) } )
    histos.update( { "h_nTunnels_mid"         : ROOT.TH1D("h_nTunnels_mid",";N_{tunnels}/Event;Events",100,0,100) } )
    histos.update( { "h_nTunnels_zoom"        : ROOT.TH1D("h_nTunnels_zoom",";N_{tunnels}/Event;Events",40,0,40) } )
    histos.update( { "h_nSeeds"               : ROOT.TH1D("h_nSeeds",";N_{seeds}/Event;Events",250,0,250) } )
    histos.update( { "h_nSeeds_log"           : ROOT.TH1D("h_nSeeds_log",";N_{seeds}/Event;Events",ntrkarr,trkarr) } )
    histos.update( { "h_nSeeds_full"          : ROOT.TH1D("h_nSeeds_full",";N_{seeds}/Event;Events",2000,0,20000) } )
    histos.update( { "h_nSeeds_mid"           : ROOT.TH1D("h_nSeeds_mid",";N_{seeds}/Event;Events",100,0,100) } )
    histos.update( { "h_nSeeds_zoom"          : ROOT.TH1D("h_nSeeds_zoom",";N_{seeds}/Event;Events",40,0,40) } )
    histos.update( { "h_nTracks"              : ROOT.TH1D("h_nTracks",";N_{tracks}/Event;Events",250,0,250) } )
    histos.update( { "h_nTracks_log"          : ROOT.TH1D("h_nTracks_log",";N_{tracks}/Event;Events",ntrkarr,trkarr) } )
    histos.update( { "h_nTracks_full"         : ROOT.TH1D("h_nTracks_full",";N_{tracks}/Event;Events",2000,0,20000) } )
    histos.update( { "h_nTracks_mid"          : ROOT.TH1D("h_nTracks_mid",";N_{tracks}/Event;Events",100,0,100) } )
    histos.update( { "h_nTracks_zoom"         : ROOT.TH1D("h_nTracks_zoom",";N_{tracks}/Event;Events",40,0,40) } )
    histos.update( { "h_nTracks_btrfly"       : ROOT.TH1D("h_nTracks_btrfly",";N_{tracks}/Event;Events",250,0,250) } )
    histos.update( { "h_nTracks_btrfly_log"   : ROOT.TH1D("h_nTracks_btrfly_log",";N_{tracks}/Event;Events",ntrkarr,trkarr) } )
    histos.update( { "h_nTracks_btrfly_full"  : ROOT.TH1D("h_nTracks_btrfly_full",";N_{tracks}/Event;Events",2000,0,20000) } )
    histos.update( { "h_nTracks_btrfly_mid"   : ROOT.TH1D("h_nTracks_btrfly_mid",";N_{tracks}/Event;Events",100,0,100) } )
    histos.update( { "h_nTracks_btrfly_zoom"  : ROOT.TH1D("h_nTracks_btrfly_zoom",";N_{tracks}/Event;Events",40,0,40) } )
    
    histos.update( { "h_nTracks_btrfly_even"      : ROOT.TH1D("h_nTracks_btrfly_even",";N_{tracks}/Event;Events",15,0,15) } )
    histos.update( { "h_nTracks_btrfly_odd"       : ROOT.TH1D("h_nTracks_btrfly_odd",";N_{tracks}/Event;Events",15,0,15) } )
    histos.update( { "h_nTracks_btrfly_shuttered" : ROOT.TH1D("h_nTracks_btrfly_shuttered",";N_{tracks}/Event;Events",15,0,15) } )

    histos.update( { "h_nIntersectionsPerTrack" : ROOT.TH1D("h_nIntersectionsPerTrack",";N_{intersections}/Track;Tracks",25,0,25) } )
    
    
    
    parNames = ["x_{0}", "m_{x}", "y_{0}", "m_{y}", "log#theta^{2}"]
    nParMLEfit = 4
    for i in range(nParMLEfit+1):
        if(i<4): histos.update( { f"hParRelErr_{i}"  : ROOT.TH1D(f"hParRelErr_{i}",f";MLE fit: {parNames[i]} rel. error [%];N_{{tracks}}",nrelerrarr_small,relerrarr_small) } )
        else:    histos.update( { f"hParRelErr_{i}"  : ROOT.TH1D(f"hParRelErr_{i}",f";MLE fit: {parNames[i]} rel. error [%];N_{{tracks}}",nrelerrarr_large,relerrarr_large) } )
    
    histos.update({ "hChi2DoF_zeroshrcls_even":            ROOT.TH1D("hChi2DoF_zeroshrcls_even",";#chi^{2}/N_{DoF};Tracks",200,0,50)})
    histos.update({ "hChi2DoF_zeroshrcls_odd":             ROOT.TH1D("hChi2DoF_zeroshrcls_odd",";#chi^{2}/N_{DoF};Tracks",200,0,50)})
    histos.update({ "hChi2DoF_zeroshrcls_shuttered":       ROOT.TH1D("hChi2DoF_zeroshrcls_shuttered",";#chi^{2}/N_{DoF};Tracks",200,0,50)})
    histos.update({ "hChi2DoF_small_zeroshrcls_even":      ROOT.TH1D("hChi2DoF_small_zeroshrcls_even",";#chi^{2}/N_{DoF};Tracks",100,0,20)})
    histos.update({ "hChi2DoF_small_zeroshrcls_odd":       ROOT.TH1D("hChi2DoF_small_zeroshrcls_odd",";#chi^{2}/N_{DoF};Tracks",100,0,20)})
    histos.update({ "hChi2DoF_small_zeroshrcls_shuttered": ROOT.TH1D("hChi2DoF_small_zeroshrcls_shuttered",";#chi^{2}/N_{DoF};Tracks",100,0,20)})
    
    histos.update({ "hChi2DoF_full_alowshrcls": ROOT.TH1D("hChi2DoF_full_alowshrcls",";#chi^{2}/N_{DoF};Tracks",200,0,cfg["cut_chi2dof_max"])})
    histos.update({ "hChi2DoF_full_zeroshrcls": ROOT.TH1D("hChi2DoF_full_zeroshrcls",";#chi^{2}/N_{DoF};Tracks",200,0,cfg["cut_chi2dof_max"])})
    histos.update({ "hChi2DoF_lrg_alowshrcls": ROOT.TH1D("hChi2DoF_lrg_alowshrcls",";#chi^{2}/N_{DoF};Tracks",200,0,1000)})
    histos.update({ "hChi2DoF_lrg_zeroshrcls": ROOT.TH1D("hChi2DoF_lrg_zeroshrcls",";#chi^{2}/N_{DoF};Tracks",200,0,1000)})
    histos.update({ "hChi2DoF_mid_alowshrcls": ROOT.TH1D("hChi2DoF_mid_alowshrcls",";#chi^{2}/N_{DoF};Tracks",200,0,200)})
    histos.update({ "hChi2DoF_mid_zeroshrcls": ROOT.TH1D("hChi2DoF_mid_zeroshrcls",";#chi^{2}/N_{DoF};Tracks",200,0,200)})
    histos.update({ "hChi2DoF_alowshrcls": ROOT.TH1D("hChi2DoF_alowshrcls",";#chi^{2}/N_{DoF};Tracks",200,0,50)})
    histos.update({ "hChi2DoF_zeroshrcls": ROOT.TH1D("hChi2DoF_zeroshrcls",";#chi^{2}/N_{DoF};Tracks",200,0,50)})
    histos.update({ "hChi2DoF_small_alowshrcls": ROOT.TH1D("hChi2DoF_small_alowshrcls",";#chi^{2}/N_{DoF};Tracks",100,0,20)})
    histos.update({ "hChi2DoF_small_zeroshrcls": ROOT.TH1D("hChi2DoF_small_zeroshrcls",";#chi^{2}/N_{DoF};Tracks",100,0,20)})
    histos.update({ "hChi2DoF_zoom_alowshrcls": ROOT.TH1D("hChi2DoF_zoom_alowshrcls",";#chi^{2}/N_{DoF};Tracks",200,0,5)})
    histos.update({ "hChi2DoF_zoom_zeroshrcls": ROOT.TH1D("hChi2DoF_zoom_zeroshrcls",";#chi^{2}/N_{DoF};Tracks",200,0,5)})

    ### truth-matching degree: how many of the 5 clusters came from one and the same particle.
    ### MC only - there is no truth to match to in the data. y goes to nplanes with half-integer
    ### edges so the integer degrees sit on bin centres.
    if(cfg["isMC"] and cfg["isFakeMC"]):
        npl = len(cfg["detectors"])
        histos.update({ "hTrkMatch": ROOT.TH1D("hTrkMatch",";truth-matching degree [clusters from the same particle];Tracks",npl+1,-0.5,npl+0.5)})
        histos.update({ "hTrkMatch_vs_chi2dof_lrg":  ROOT.TH2D("hTrkMatch_vs_chi2dof_lrg",";#chi^{2}/N_{DoF};truth-matching degree",200,0,1000,npl+1,-0.5,npl+0.5)})
        histos.update({ "hTrkMatch_vs_chi2dof_mid":  ROOT.TH2D("hTrkMatch_vs_chi2dof_mid",";#chi^{2}/N_{DoF};truth-matching degree",200,0,200, npl+1,-0.5,npl+0.5)})
        histos.update({ "hTrkMatch_vs_chi2dof_zoom": ROOT.TH2D("hTrkMatch_vs_chi2dof_zoom",";#chi^{2}/N_{DoF};truth-matching degree",200,0,5,  npl+1,-0.5,npl+0.5)})
        ### and the chi2/dof of each degree separately, which is what actually answers whether the
        ### two peaks are different kinds of track or the same kind fitted differently
        for m in range(npl+1):
            histos.update({ f"hChi2DoF_lrg_match{m}": ROOT.TH1D(f"hChi2DoF_lrg_match{m}",f";#chi^{{2}}/N_{{DoF}} (matching degree {m}/{npl});Tracks",200,0,1000)})
    
    histos.update({ "hChi2_alowshrcls": ROOT.TH1D("hChi_alowshrcls",";#chi^{2};Tracks",200,0,50*4)})
    histos.update({ "hChi2_zeroshrcls": ROOT.TH1D("hChi_zeroshrcls",";#chi^{2};Tracks",200,0,50*4)})
    histos.update({ "hChi2_full_alowshrcls": ROOT.TH1D("hChi2_full_alowshrcls",";#chi^{2};Tracks",200,0,cfg["cut_chi2dof_max"]*4)})
    histos.update({ "hChi2_full_zeroshrcls": ROOT.TH1D("hChi2_full_zeroshrcls",";#chi^{2};Tracks",200,0,cfg["cut_chi2dof_max"]*4)})
    histos.update({ "hChi2_mid_alowshrcls": ROOT.TH1D("hChi2_mid_alowshrcls",";#chi^{2};Tracks",200,0,200*4)})
    histos.update({ "hChi2_mid_zeroshrcls": ROOT.TH1D("hChi2_mid_zeroshrcls",";#chi^{2};Tracks",200,0,200*4)})
    histos.update({ "hChi2_small_alowshrcls": ROOT.TH1D("hChi2_small_alowshrcls",";#chi^{2};Tracks",100,0,20*4)})
    histos.update({ "hChi2_small_zeroshrcls": ROOT.TH1D("hChi2_small_zeroshrcls",";#chi^{2};Tracks",100,0,20*4)})
    histos.update({ "hChi2_zoom_alowshrcls": ROOT.TH1D("hChi2_zoom_alowshrcls",";#chi^{2};Tracks",200,0,5*4)})
    histos.update({ "hChi2_zoom_zeroshrcls": ROOT.TH1D("hChi2_zoom_zeroshrcls",";#chi^{2};Tracks",200,0,5*4)})

    histos.update({ "h_MLE_theta1_linx_before_cuts": ROOT.TH1D("h_MLE_theta1_linx_before_cuts",";#theta_{RMS} [rad];Tracks",100,2e-7,1e-6)})
    histos.update({ "h_MLE_theta2_linx_before_cuts": ROOT.TH1D("h_MLE_theta2_linx_before_cuts",";MLE #theta^{2} [rad^{2}];Tracks",100,5e-14,1e-12)})
    histos.update({ "h_MLE_theta1_linx_after_cuts":  ROOT.TH1D("h_MLE_theta1_linx_after_cuts",";#theta_{RMS} [rad];Tracks",100,2e-7,1e-6)})
    histos.update({ "h_MLE_theta2_linx_after_cuts":  ROOT.TH1D("h_MLE_theta2_linx_after_cuts",";MLE #theta^{2} [rad^{2}];Tracks",100,5e-14,1e-12)})
    
    histos.update({ "h_MLE_theta1_logx_before_cuts": ROOT.TH1D("h_MLE_theta1_logx_before_cuts",";#theta_{RMS} [rad];Tracks",ntheta1arr,theta1arr)})
    histos.update({ "h_MLE_theta2_logx_before_cuts": ROOT.TH1D("h_MLE_theta2_logx_before_cuts",";MLE #theta^{2} [rad^{2}];Tracks",ntheta2arr,theta2arr)})
    histos.update({ "h_MLE_theta1_logx_after_cuts": ROOT.TH1D("h_MLE_theta1_logx_after_cuts",";#theta_{RMS} [rad];Tracks",ntheta1arr,theta1arr)})
    histos.update({ "h_MLE_theta2_logx_after_cuts": ROOT.TH1D("h_MLE_theta2_logx_after_cuts",";MLE #theta^{2} [rad^{2}];Tracks",ntheta2arr,theta2arr)})
    
    histos.update({ "h_MLE_theta1_logx_after_cuts_even": ROOT.TH1D("h_MLE_theta1_logx_after_cuts_even",";#theta_{RMS} [rad];Tracks",ntheta1arr,theta1arr)})
    histos.update({ "h_MLE_theta1_logx_after_cuts_odd": ROOT.TH1D("h_MLE_theta1_logx_after_cuts_odd",";#theta_{RMS} [rad];Tracks",ntheta1arr,theta1arr)})
    histos.update({ "h_MLE_theta2_logx_after_cuts_even": ROOT.TH1D("h_MLE_theta2_logx_after_cuts_even",";MLE #theta^{2} [rad^{2}];Tracks",ntheta2arr,theta2arr)})
    histos.update({ "h_MLE_theta2_logx_after_cuts_odd": ROOT.TH1D("h_MLE_theta2_logx_after_cuts_odd",";MLE #theta^{2} [rad^{2}];Tracks",ntheta2arr,theta2arr)})
    
    histos.update({ "hPf_vs_dExit": ROOT.TH2D("hPf_vs_dExit",";d_{exit} [mm];p(#theta(fit)) [GeV];Tracks",50,0,+35, 50,0,10) })
    histos.update({ "hPd_vs_dExit": ROOT.TH2D("hPd_vs_dExit",";d_{exit} [mm];p(#theta(d_{exit}) [GeV];Tracks",50,0,+35, 50,0,10) })
    histos.update({ "hPr_vs_dExit": ROOT.TH2D("hPr_vs_dExit",";d_{exit} [mm];p(#theta(r) [GeV];Tracks",50,0,+35, 50,0,10) })

    histos.update({ "hPf_vs_thetaf": ROOT.TH2D("hPf_vs_thetaf",";#theta_{yz}(fit) [rad];p(#theta(fit)) [GeV];Tracks",50,0,0.05, 50,0,10) })
    histos.update({ "hPd_vs_thetad": ROOT.TH2D("hPd_vs_thetad",";#theta_{yz}(d_{exit}) [rad];p(#theta(d_{exit})) [GeV];Tracks",50,0,0.05, 50,0,10) })
    histos.update({ "hPr_vs_thetar": ROOT.TH2D("hPr_vs_thetar",";#theta_{yz}(r) [rad];p(#theta(r)) [GeV];Tracks",50,0,0.05, 50,0,10) })

    histos.update({ "hDexit_vs_thetaf": ROOT.TH2D("hDexit_vs_thetaf",";#theta_{yz}(fit) [rad];d_{exit} [mm];Tracks",50,0,0.05, 50,0,+35) })
    histos.update({ "hDexit_vs_thetad": ROOT.TH2D("hDexit_vs_thetad",";#theta_{yz}(d_{exit}) [rad];d_{exit} [mm];Tracks",50,0,0.05, 50,0,+35) })
    histos.update({ "hDexit_vs_thetar": ROOT.TH2D("hDexit_vs_thetar",";#theta_{yz}(r) [rad];d_{exit} [mm];Tracks",50,0,0.05, 50,0,+35) })
    
    histos.update({ "hThetad_vs_thetaf": ROOT.TH2D("hThetad_vs_thetaf",";#theta_{yz}(fit) [rad];#theta(d_{exit}) [rad];Tracks",50,0,0.05, 50,0,0.05) })
    histos.update({ "hThetar_vs_thetaf": ROOT.TH2D("hThetar_vs_thetaf",";#theta_{yz}(fit) [rad];#theta(r) [rad];Tracks",50,0,0.05, 50,0,0.05) })

    histos.update({ "hF_before_cuts": ROOT.TH2D("hF_before_cuts","Dipole flange plane;x [mm];y [mm];Extrapolated Tracks",120,-80,+80, 120,-70,+90) })
    histos.update({ "hF_after_cuts":  ROOT.TH2D("hF_after_cuts","Dipole flange plane;x [mm];y [mm];Extrapolated Tracks",120,-80,+80, 120,-70,+90) })

    histos.update({ "hD_before_cuts_coarse": ROOT.TH2D("hD_before_cuts_coarse","Dipole exit plane;x [mm];y [mm];Extrapolated Tracks",120,-80,+80, 120,-70,+90) })
    histos.update({ "hD_after_cuts_coarse":  ROOT.TH2D("hD_after_cuts_coarse","Dipole exit plane;x [mm];y [mm];Extrapolated Tracks",120,-80,+80, 120,-70,+90) })
    
    histos.update({ "hD_before_cuts": ROOT.TH2D("hD_before_cuts","Dipole exit plane;x [mm];y [mm];Extrapolated Tracks",200,-80,+80, 200,-70,+90) })
    histos.update({ "hD_after_cuts":  ROOT.TH2D("hD_after_cuts","Dipole exit plane;x [mm];y [mm];Extrapolated Tracks",200,-80,+80, 200,-70,+90) })
    
    histos.update({ "hD_before_cuts_even": ROOT.TH2D("hD_before_cuts_even","Dipole exit plane: Pre-cuts, Even;x [mm];y [mm];Extrapolated Tracks",200,-80,+80, 200,-70,+90) })
    histos.update({ "hD_after_cuts_even":  ROOT.TH2D("hD_after_cuts_even","Dipole exit plane: Post-cuts, Even;x [mm];y [mm];Extrapolated Tracks",200,-80,+80, 200,-70,+90) })
    histos.update({ "hD_before_cuts_odd": ROOT.TH2D("hD_before_cuts_odd","Dipole exit plane: Pre-cuts, Odd;x [mm];y [mm];Extrapolated Tracks",200,-80,+80, 200,-70,+90) })
    histos.update({ "hD_after_cuts_odd":  ROOT.TH2D("hD_after_cuts_odd","Dipole exit plane: Post-cuts, Odd;x [mm];y [mm];Extrapolated Tracks",200,-80,+80, 200,-70,+90) })

    histos.update({ "hD_zoomout_before_cuts": ROOT.TH2D("hD_zoomout_before_cuts","Dipole exit plane;x [mm];y [mm];Extrapolated Tracks",120,-1000,+1000, 120,-1000,+1000) })
    histos.update({ "hD_zoomout_after_cuts":  ROOT.TH2D("hD_zoomout_after_cuts","Dipole exit plane;x [mm];y [mm];Extrapolated Tracks",120,-1000,+1000, 120,-1000,+1000) })
    dex = {k: (cfg[k] if k in cfg else 0.) for k in ("xDipoleExitMin", "xDipoleExitMax", "yDipoleExitMin", "yDipoleExitMax")}   ### no dipole: 0, as the old ELI configs
    histos.update({ "hD_zoomin_before_cuts":  ROOT.TH2D("hD_zoomin_before_cuts","Dipole exit plane;x [mm];y [mm];Extrapolated Tracks",200,1.2*dex["xDipoleExitMin"],1.2*dex["xDipoleExitMax"], 200,1.1*dex["yDipoleExitMin"],1.1*dex["yDipoleExitMax"]) })
    histos.update({ "hD_zoomin_after_cuts":   ROOT.TH2D("hD_zoomin_after_cuts","Dipole exit plane;x [mm];y [mm];Extrapolated Tracks", 200,1.2*dex["xDipoleExitMin"],1.2*dex["xDipoleExitMax"], 200,1.1*dex["yDipoleExitMin"],1.1*dex["yDipoleExitMax"]) })
    
    ### same as the dipole exit plane above but at the ELI concrete wall
    histos.update({ "hD_ELI_wall":  ROOT.TH2D("hD_ELI_wall",f"ELI wall plane (z~{zELIwall} mm);x [mm];y [mm];Extrapolated Tracks", 100,-1000,+1000, 100,-1000,+1000) })

    ### track types: every reconstructed track (before the cuts) and the ones written to the alltrks pickle (after the cuts)
    for name,title in (("hTrkTypes_all","all reconstructed tracks (before the cuts)"),("hTrkTypes_sel","tracks after the cuts (written to the alltrks pickle)")):
        histos.update({ name: ROOT.TH1D(name,title+";;Tracks",4,-0.5,3.5) })
        for ib,lab in enumerate(TRKTYPES): histos[name].GetXaxis().SetBinLabel(ib+1,lab)

    ### the dipole exit split by the truth-matching degree: the 5/5 tracks against all the rest.
    ### this is what tells a pointing BIAS of the real tracks apart from a pointing bias that only
    ### the mis-associated tracks have. same binning as the coarse pages above so they overlay.
    if(cfg["isMC"] and cfg["isFakeMC"]):
        for w in ("before","after"):
            for s,ttl in (("match5","5/5 matched"),("matchlo","0/5-4/5 matched")):
                histos.update({ f"hD_{w}_cuts_{s}": ROOT.TH2D(f"hD_{w}_cuts_{s}",f"Dipole exit, {w} cuts, {ttl};x [mm];y [mm];Extrapolated Tracks",120,-80,+80, 120,-70,+90) })
        ### residual against the truth production point, which sits ON the dipole exit plane.
        ### absolute, in mm: the RELATIVE version divides by a truth x of about -1.6 mm with a
        ### 1.5 mm spread, so it crosses zero and the ratio diverges - that is why hD_x_response
        ### is unusable. truth y is ~11.3 +/- 1.5 mm and never crosses zero, so there the
        ### relative version is still meaningful and is kept.
        for s,ttl in (("match5","5/5 matched"),("matchlo","0/5-4/5 matched")):
            histos.update({ f"hD_x_resid_{s}":    ROOT.TH1D(f"hD_x_resid_{s}",   f"{ttl};x_{{rec}}-x_{{tru}} at dipole exit [mm];Tracks",200,-50,+50) })
            histos.update({ f"hD_y_resid_{s}":    ROOT.TH1D(f"hD_y_resid_{s}",   f"{ttl};y_{{rec}}-y_{{tru}} at dipole exit [mm];Tracks",200,-50,+50) })
            histos.update({ f"hD_y_response_{s}": ROOT.TH1D(f"hD_y_response_{s}",f"{ttl};(y_{{rec}}-y_{{tru}})/y_{{tru}} at dipole exit;Tracks",200,-5,+5) })

    ### the MC truth at production - only exists for the fake MC
    if(cfg["isMC"] and cfg["isFakeMC"]):
        histos.update( book_mctruth_production(cfg) )
    
    histos.update({ "hW_before_cuts": ROOT.TH2D("hW_before_cuts","Vacuum window plane;x [mm];y [mm];Extrapolated Tracks",120,-70,+70, 120,50,+190) })
    histos.update({ "hW_after_cuts":  ROOT.TH2D("hW_after_cuts","Vacuum window plane;x [mm];y [mm];Extrapolated Tracks",120,-70,+70, 120,50,+190) })
    
    histos.update({ "hThetaf_yz": ROOT.TH1D("hThetaf_yz",";#theta_{yz}^{trk}(fit) [rad];Tracks",100,0,0.1)})
    histos.update({ "hThetad_yz": ROOT.TH1D("hThetad_yz",";#theta_{yz}(d_{exit}) [rad];Tracks",100,0,0.1)})
    histos.update({ "hThetar_yz": ROOT.TH1D("hThetar_yz",";#theta_{yz}(r) [rad];Tracks",100,0,0.1)})
    
    histos.update({ "hTheta_xz_before_cuts": ROOT.TH1D("hTheta_xz_before_cuts",";#theta_{xz}^{trk} [rad];Tracks",50,-0.015,0.015)})
    histos.update({ "hTheta_xz_after_cuts":  ROOT.TH1D("hTheta_xz_after_cuts",";#theta_{xz}^{trk} [rad];Tracks",50,-0.015,0.015)})
    histos.update({ "hTheta_yz_before_cuts": ROOT.TH1D("hTheta_yz_before_cuts",";#theta_{yz}^{trk} [rad];Tracks",50,0,0.05)})
    histos.update({ "hTheta_yz_after_cuts":  ROOT.TH1D("hTheta_yz_after_cuts",";#theta_{yz}^{trk} [rad];Tracks",50,0,0.05)})
    
    histos.update({ "hTheta_xz_labframe_before_cuts": ROOT.TH1D("hTheta_xzlabframe_before_cuts",";#theta_{xz}^{lab} [rad];Tracks",50,-0.015,0.015)})
    histos.update({ "hTheta_xz_labframe_after_cuts":  ROOT.TH1D("hTheta_xzlabframe_after_cuts",";#theta_{xz}^{lab} [rad];Tracks",50,-0.015,0.015)})
    histos.update({ "hTheta_yz_labframe_before_cuts": ROOT.TH1D("hTheta_yzlabframe_before_cuts",";#theta_{yz}^{lab} [rad];Tracks",50,0,0.05)})
    histos.update({ "hTheta_yz_labframe_after_cuts":  ROOT.TH1D("hTheta_yzlabframe_after_cuts",";#theta_{yz}^{lab} [rad];Tracks",50,0,0.05)})
    
    histos.update({ "hTheta_xz_tru": ROOT.TH1D("hTheta_xz_tru",";#theta_{xz} [rad];Tracks",50,-0.015,0.015)})   ### same binning as hTheta_xz_after_cuts, they are overlaid
    histos.update({ "hTheta_yz_tru": ROOT.TH1D("hTheta_yz_tru",";#theta_{yz} [rad];Tracks",50,0,0.05)})         ### same binning as hTheta_yz_after_cuts, they are overlaid
    
    histos.update({ "hTheta_xz_tru_all": ROOT.TH1D("hTheta_xz_tru_all",";#theta_{xz} [rad];Tracks",50,-0.015,0.015)})
    histos.update({ "hTheta_yz_tru_all": ROOT.TH1D("hTheta_yz_tru_all",";#theta_{yz} [rad];Tracks",50,0,0.05)})
    
    histos.update({ "hdExit":    ROOT.TH1D("hdExit",";d_{exit} [mm];Tracks",120,-70,+90)})
    
    histos.update({ "hTheta_xz_response": ROOT.TH1D("hThetaf_xz_response",";#frac{#theta_{xz}^{rec}-#theta_{xz}^{tru}}{#theta_{xz}^{tru}};Tracks",100,-0.5,0.5)})
    histos.update({ "hTheta_yz_response": ROOT.TH1D("hThetaf_yz_response",";#frac{#theta_{yz}^{rec}-#theta_{yz}^{tru}}{#theta_{yz}^{tru}};Tracks",100,-0.05,0.05)})
    histos.update({ "hD_x_response": ROOT.TH1D("hD_x_response",";#frac{x_{vtx}^{rec}-x_{vtx}^{tru}}{x_{vtx}^{tru}};Tracks",100,-0.5,0.5)})
    histos.update({ "hD_y_response": ROOT.TH1D("hD_y_response",";#frac{y_{vtx}^{rec}-y_{vtx}^{tru}}{y_{vtx}^{tru}};Tracks",100,-0.5,0.5)})
    
    histos.update({ "hPf": ROOT.TH1D("hPf",";p(fit) [GeV];Tracks",100,0,10)})
    histos.update({ "hPd": ROOT.TH1D("hPd",";p(d_{exit}) [GeV];Tracks",100,0,10)})
    histos.update({ "hPr": ROOT.TH1D("hPr",";p(r) [GeV];Tracks",100,0,10)})
    
    histos.update({ "hPf_small": ROOT.TH1D("hPf_small",";p(fit) [GeV];Tracks",50,1.5,4.5)})
    histos.update({ "hPd_small": ROOT.TH1D("hPd_small",";p(d_{exit}) [GeV];Tracks",50,1.5,4.5)})
    histos.update({ "hPr_small": ROOT.TH1D("hPr_small",";p(r) [GeV];Tracks",50,1.5,4.5)})
    
    ### MC truth counterparts, each with the binning of the reconstructed histogram it is
    ### overlaid on, so the two curves are comparable bin to bin
    histos.update({ "hThetaf_yz_tru": ROOT.TH1D("hThetaf_yz_tru",";#theta_{yz} [rad];Tracks",100,0,0.1)})
    histos.update({ "hPf_tru":        ROOT.TH1D("hPf_tru",";p [GeV];Tracks",100,0,10)})
    histos.update({ "hPf_small_tru":  ROOT.TH1D("hPf_small_tru",";p [GeV];Tracks",50,1.5,4.5)})
    histos.update({ "hPf_zoom_tru":   ROOT.TH1D("hPf_zoom_tru",";p [GeV];Tracks",40,1.5,3.5)})

    histos.update({ "hPf_zoom": ROOT.TH1D("hPf_zoom",";p(fit) [GeV];Tracks",40,1.5,3.5)})
    histos.update({ "hPd_zoom": ROOT.TH1D("hPd_zoom",";p(d_{exit}) [GeV];Tracks",40,1.5,3.5)})
    histos.update({ "hPr_zoom": ROOT.TH1D("hPr_zoom",";p(r) [GeV];Tracks",40,1.5,3.5)})    

    ### the x of the track at the first detector: the signal band vs the background
    histos.update({ "h_trk_x0_before_cuts":       ROOT.TH1D("h_trk_x0_before_cuts","Track x at first detector, before cuts;x_{0} [mm];Tracks",160,-8,+8) })
    histos.update({ "h_trk_x0_after_cuts":        ROOT.TH1D("h_trk_x0_after_cuts","Track x at first detector, after cuts;x_{0} [mm];Tracks",160,-8,+8) })
    histos.update({ "h_trk_x0_vs_y0_before_cuts": ROOT.TH2D("h_trk_x0_vs_y0_before_cuts","Track at first detector, before cuts;x_{0} [mm];y_{0} [mm];Tracks",160,-8,+8, 120,50,110) })

    thetaxmin = 0     #np.pi/2-cfg["seed_thetax_scale_mid"]*np.pi/2.
    thetaxmax = np.pi #np.pi/2+cfg["seed_thetax_scale_mid"]*np.pi/2.
    thetaymin = 0     #np.pi/2-cfg["seed_thetay_scale_mid"]*np.pi/2.
    thetaymax = np.pi #np.pi/2+cfg["seed_thetay_scale_mid"]*np.pi/2.
    nthetarhobins = 500
    histos.update({ "hWaves_zx" : ROOT.TH2D("hWaves_zx",";#theta_{zx};#rho_{zx};",nthetarhobins,thetaxmin,thetaxmax,nthetarhobins,-90,90) })
    histos.update({ "hWaves_zy" : ROOT.TH2D("hWaves_zy",";#theta_{zy};#rho_{zy};",nthetarhobins,thetaymin,thetaymax,nthetarhobins,-90,90) })
    histos.update({ "hWaves_zx_intersections" : ROOT.TH2D("hWaves_zx_intersections",";#theta_{zx};#rho_{zx};",nthetarhobins,thetaxmin,thetaxmax,nthetarhobins,-90,90) })
    histos.update({ "hWaves_zy_intersections" : ROOT.TH2D("hWaves_zy_intersections",";#theta_{zy};#rho_{zy};",nthetarhobins,thetaymin,thetaymax,nthetarhobins,-90,90) })
    
    absRes   = 0.05
    nResBins = 50
    limtnl = {}
    for det in cfg["detectors"]:
        tdm = cfg["det2tdm"][det]
        if  (tdm==0): limtnl.update({det:[0.0,0.35]})
        elif(tdm==1): limtnl.update({det:[0.0,0.50]})
        elif(tdm==2): limtnl.update({det:[0.0,0.65]})
        elif(tdm==3): limtnl.update({det:[0.0,0.80]})
        elif(tdm==4): limtnl.update({det:[0.0,0.95]})
    bintnl = 60
    
    
    histos.update({ "h_cls_absdx": ROOT.TH1D("h_cls_absdx",";dx(detA,detB) [mm];Tracks",100,0,2)})
    histos.update({ "h_cls_absdy": ROOT.TH1D("h_cls_absdy",";dy(detA,detB) [mm];Tracks",100,0,5)})



    name = "h_residual_alowshrcls_x_sml_inc"; histos.update( { name:ROOT.TH1D(name,det+";x_{trk}^{LOO}-x_{cls} [mm];Tracks",int(nResBins*0.6),-absRes*0.6,+absRes*0.6) } )
    name = "h_residual_alowshrcls_y_sml_inc"; histos.update( { name:ROOT.TH1D(name,det+";y_{trk}^{LOO}-y_{cls} [mm];Tracks",int(nResBins*0.6),-absRes*0.6,+absRes*0.6) } )
    name = "h_residual_alowshrcls_x_mid_inc"; histos.update( { name:ROOT.TH1D(name,det+";x_{trk}^{LOO}-x_{cls} [mm];Tracks",nResBins,-absRes*3,+absRes*3) } )
    name = "h_residual_alowshrcls_y_mid_inc"; histos.update( { name:ROOT.TH1D(name,det+";y_{trk}^{LOO}-y_{cls} [mm];Tracks",nResBins,-absRes*3,+absRes*3) } )
    name = "h_residual_alowshrcls_x_ful_inc"; histos.update( { name:ROOT.TH1D(name,det+";x_{trk}^{LOO}-x_{cls} [mm];Tracks",nResBins*2,-absRes*5,+absRes*5) } )
    name = "h_residual_alowshrcls_y_ful_inc"; histos.update( { name:ROOT.TH1D(name,det+";y_{trk}^{LOO}-y_{cls} [mm];Tracks",nResBins*2,-absRes*5,+absRes*5) } )

    name = "h_response_alowshrcls_x_sml_inc"; histos.update( { name:ROOT.TH1D(name,det+";#frac{x_{trk}^{LOO}-x_{cls}}{#sigma_{LOO}};Tracks",30,-12.5,+12.5) } )
    name = "h_response_alowshrcls_y_sml_inc"; histos.update( { name:ROOT.TH1D(name,det+";#frac{y_{trk}^{LOO}-y_{cls}}{#sigma_{LOO}};Tracks",30,-12.5,+12.5) } )
    name = "h_response_alowshrcls_x_ful_inc"; histos.update( { name:ROOT.TH1D(name,det+";#frac{x_{trk}^{LOO}-x_{cls}}{#sigma_{LOO}};Tracks",30,-12.5,+12.5) } )
    name = "h_response_alowshrcls_y_ful_inc"; histos.update( { name:ROOT.TH1D(name,det+";#frac{y_{trk}^{LOO}-y_{cls}}{#sigma_{LOO}};Tracks",30,-12.5,+12.5) } )

    name = "h_residual_zeroshrcls_x_sml_inc"; histos.update( { name:ROOT.TH1D(name,det+";x_{trk}^{LOO}-x_{cls} [mm];Tracks",int(nResBins*0.6),-absRes*0.6,+absRes*0.6) } )
    name = "h_residual_zeroshrcls_y_sml_inc"; histos.update( { name:ROOT.TH1D(name,det+";y_{trk}^{LOO}-y_{cls} [mm];Tracks",int(nResBins*0.6),-absRes*0.6,+absRes*0.6) } )
    name = "h_residual_zeroshrcls_x_mid_inc"; histos.update( { name:ROOT.TH1D(name,det+";x_{trk}^{LOO}-x_{cls} [mm];Tracks",nResBins,-absRes*3,+absRes*3) } )
    name = "h_residual_zeroshrcls_y_mid_inc"; histos.update( { name:ROOT.TH1D(name,det+";y_{trk}^{LOO}-y_{cls} [mm];Tracks",nResBins,-absRes*3,+absRes*3) } )
    name = "h_residual_zeroshrcls_x_ful_inc"; histos.update( { name:ROOT.TH1D(name,det+";x_{trk}^{LOO}-x_{cls} [mm];Tracks",nResBins*2,-absRes*5,+absRes*5) } )
    name = "h_residual_zeroshrcls_y_ful_inc"; histos.update( { name:ROOT.TH1D(name,det+";y_{trk}^{LOO}-y_{cls} [mm];Tracks",nResBins*2,-absRes*5,+absRes*5) } )

    name = "h_response_zeroshrcls_x_sml_inc"; histos.update( { name:ROOT.TH1D(name,det+";#frac{x_{trk}^{LOO}-x_{cls}}{#sigma_{LOO}};Tracks",30,-5,+5) } )
    name = "h_response_zeroshrcls_y_sml_inc"; histos.update( { name:ROOT.TH1D(name,det+";#frac{y_{trk}^{LOO}-y_{cls}}{#sigma_{LOO}};Tracks",30,-5,+5) } )
    name = "h_response_zeroshrcls_x_ful_inc"; histos.update( { name:ROOT.TH1D(name,det+";#frac{x_{trk}^{LOO}-x_{cls}}{#sigma_{LOO}};Tracks",30,-12.5,+12.5) } )
    name = "h_response_zeroshrcls_y_ful_inc"; histos.update( { name:ROOT.TH1D(name,det+";#frac{y_{trk}^{LOO}-y_{cls}}{#sigma_{LOO}};Tracks",30,-12.5,+12.5) } )
    
    for det in cfg["detectors"]:
        ### these are filled with xTnoGmm,yTnoGmm so the box must be the chip's own one in that
        ### same frame. the nominal half chip sizes only work when the chip sits at the origin
        ### there, which is true for E320 but not for the ELI stave that is ~27mm away in y.
        occxmin,occxmax,occymin,occymax,_ = geo.chip_bounds_noG(det)
        name = f"h_cls_occ_2D_{det}"; histos.update({name : ROOT.TH2D(name,f"{det} cls before cuts;x [mm];y [mm];Track clusters",128,occxmin,occxmax, 128,occymin,occymax) } )
        name = f"h_trk_occ_2D_{det}"; histos.update({name : ROOT.TH2D(name,f"{det} trk before cuts;x [mm];y [mm];Tracks",        128,occxmin,occxmax, 128,occymin,occymax) } )

        name = f"h_cls_occ_2D_{det}_after_cuts"; histos.update({name : ROOT.TH2D(name,f"{det} cls after cuts;x [mm];y [mm];Track clusters",128,occxmin,occxmax, 128,occymin,occymax) } )
        name = f"h_trk_occ_2D_{det}_after_cuts"; histos.update({name : ROOT.TH2D(name,f"{det} trk after cuts;x [mm];y [mm];Tracks",        128,occxmin,occxmax, 128,occymin,occymax) } )
        
        name = f"h_residual_alowshrcls_x_sml_{det}"; histos.update( { name:ROOT.TH1D(name,det+";x_{trk}^{LOO}-x_{cls} [mm];Tracks",int(nResBins*0.6),-absRes*0.6,+absRes*0.6) } )
        name = f"h_residual_alowshrcls_y_sml_{det}"; histos.update( { name:ROOT.TH1D(name,det+";y_{trk}^{LOO}-y_{cls} [mm];Tracks",int(nResBins*0.6),-absRes*0.6,+absRes*0.6) } )
        name = f"h_residual_alowshrcls_x_mid_{det}"; histos.update( { name:ROOT.TH1D(name,det+";x_{trk}^{LOO}-x_{cls} [mm];Tracks",nResBins,-absRes*3,+absRes*3) } )
        name = f"h_residual_alowshrcls_y_mid_{det}"; histos.update( { name:ROOT.TH1D(name,det+";y_{trk}^{LOO}-y_{cls} [mm];Tracks",nResBins,-absRes*3,+absRes*3) } )
        name = f"h_residual_alowshrcls_x_ful_{det}"; histos.update( { name:ROOT.TH1D(name,det+";x_{trk}^{LOO}-x_{cls} [mm];Tracks",nResBins*2,-absRes*5,+absRes*5) } )
        name = f"h_residual_alowshrcls_y_ful_{det}"; histos.update( { name:ROOT.TH1D(name,det+";y_{trk}^{LOO}-y_{cls} [mm];Tracks",nResBins*2,-absRes*5,+absRes*5) } )

        name = f"h_response_alowshrcls_x_sml_{det}"; histos.update( { name:ROOT.TH1D(name,det+";#frac{x_{trk}^{LOO}-x_{cls}}{#sigma_{LOO}};Tracks",30,-12.5,+12.5) } )
        name = f"h_response_alowshrcls_y_sml_{det}"; histos.update( { name:ROOT.TH1D(name,det+";#frac{y_{trk}^{LOO}-y_{cls}}{#sigma_{LOO}};Tracks",30,-12.5,+12.5) } )
        name = f"h_response_alowshrcls_x_ful_{det}"; histos.update( { name:ROOT.TH1D(name,det+";#frac{x_{trk}^{LOO}-x_{cls}}{#sigma_{LOO}};Tracks",30,-12.5,+12.5) } )
        name = f"h_response_alowshrcls_y_ful_{det}"; histos.update( { name:ROOT.TH1D(name,det+";#frac{y_{trk}^{LOO}-y_{cls}}{#sigma_{LOO}};Tracks",30,-12.5,+12.5) } )
        
        name = f"h_residual_zeroshrcls_x_sml_{det}"; histos.update( { name:ROOT.TH1D(name,det+";x_{trk}^{LOO}-x_{cls} [mm];Tracks",int(nResBins*0.6),-absRes*0.6,+absRes*0.6) } )
        name = f"h_residual_zeroshrcls_y_sml_{det}"; histos.update( { name:ROOT.TH1D(name,det+";y_{trk}^{LOO}-y_{cls} [mm];Tracks",int(nResBins*0.6),-absRes*0.6,+absRes*0.6) } )
        name = f"h_residual_zeroshrcls_x_mid_{det}"; histos.update( { name:ROOT.TH1D(name,det+";x_{trk}^{LOO}-x_{cls} [mm];Tracks",nResBins,-absRes*3,+absRes*3) } )
        name = f"h_residual_zeroshrcls_y_mid_{det}"; histos.update( { name:ROOT.TH1D(name,det+";y_{trk}^{LOO}-y_{cls} [mm];Tracks",nResBins,-absRes*3,+absRes*3) } )
        name = f"h_residual_zeroshrcls_x_ful_{det}"; histos.update( { name:ROOT.TH1D(name,det+";x_{trk}^{LOO}-x_{cls} [mm];Tracks",nResBins*2,-absRes*5,+absRes*5) } )
        name = f"h_residual_zeroshrcls_y_ful_{det}"; histos.update( { name:ROOT.TH1D(name,det+";y_{trk}^{LOO}-y_{cls} [mm];Tracks",nResBins*2,-absRes*5,+absRes*5) } )

        name = f"h_response_zeroshrcls_x_sml_{det}"; histos.update( { name:ROOT.TH1D(name,det+";#frac{x_{trk}^{LOO}-x_{cls}}{#sigma_{LOO}};Tracks",30,-5,+5) } )
        name = f"h_response_zeroshrcls_y_sml_{det}"; histos.update( { name:ROOT.TH1D(name,det+";#frac{y_{trk}^{LOO}-y_{cls}}{#sigma_{LOO}};Tracks",30,-5,+5) } )
        name = f"h_response_zeroshrcls_x_ful_{det}"; histos.update( { name:ROOT.TH1D(name,det+";#frac{x_{trk}^{LOO}-x_{cls}}{#sigma_{LOO}};Tracks",30,-12.5,+12.5) } )
        name = f"h_response_zeroshrcls_y_ful_{det}"; histos.update( { name:ROOT.TH1D(name,det+";#frac{y_{trk}^{LOO}-y_{cls}}{#sigma_{LOO}};Tracks",30,-12.5,+12.5) } )
        
        name = f"h_residual_zeroshrcls_xy_{det}";    histos.update( { name:ROOT.TH2D(name,det+";x_{trk}^{LOO}-x_{cls} [mm];y_{trk}^{LOO}-y_{cls} [mm];Tracks",nResBins,-absRes*3,+absRes*3, nResBins,-absRes*3,+absRes*3) } )
        name = f"h_residual_zeroshrcls_xy_mid_{det}";histos.update( { name:ROOT.TH2D(name,det+";x_{trk}^{LOO}-x_{cls} [mm];y_{trk}^{LOO}-y_{cls} [mm];Tracks",nResBins,-absRes*5,+absRes*5, nResBins,-absRes*5,+absRes*5) } )

        ### residual vs position, the alignment signatures: a slope of dx vs y or dy vs x is a
        ### rotation, an offset is a shift. "alowshrcls" = every good track before any track
        ### selection, "zeroshrcls" = after it. comparing the two shows what the selection removes.
        ### the position window is centred on the chip's nominal x,y (rdetectors): 0 for E320, but the
        ### ELI ALPIDE_0-4 stave sits at y=27.4mm, so a window around 0 only caught its overlap strip
        cx,cy = cfg["rdetectors"][det][0],cfg["rdetectors"][det][1]
        for stage in ("alowshrcls","zeroshrcls"):
            for res,pos,rlab,plab,plim in (("dx","x","x_{trk}^{LOO}-x_{cls} [mm]","x_{trk} [mm]",8.),("dx","y","x_{trk}^{LOO}-x_{cls} [mm]","y_{trk} [mm]",16.),
                                           ("dy","x","y_{trk}^{LOO}-y_{cls} [mm]","x_{trk} [mm]",8.),("dy","y","y_{trk}^{LOO}-y_{cls} [mm]","y_{trk} [mm]",16.)):
                name = f"h_{res}_vs_{pos}_{stage}_{det}"
                pc = cx if(pos=="x") else cy
                histos.update( { name:ROOT.TH2D(name,det+";"+plab+";"+rlab+";Tracks",100,pc-plim,pc+plim, 120,-absRes*3,+absRes*3) } )
        ### residual vs the track slope, same two stages: a plane that sits dz off its nominal z gives
        ### dx ~ -m_x*dz and dy ~ -m_y*dz, so the profiles of dx vs m_x and dy vs m_y slope like -dz.
        ### slope ranges: cosmics are spread to ~0.3, the E320 beam to a few mrad. the residual range is tight
        ### (+-0.04 mm) since a dz of ~30 um moves the residual by only ~4 um over the cosmic slope range
        isELIb   = cfg["isELI"]
        slopelim = {"mx":(-0.25,+0.25),"my":(-0.45,+0.45)} if(isELIb) else {"mx":(-0.015,+0.015),"my":(0.,0.05)}
        for stage in ("alowshrcls","zeroshrcls"):
            for res,sl,rlab,slab in (("dx","mx","x_{trk}^{LOO}-x_{cls} [mm]","m_{x}^{trk}"),("dx","my","x_{trk}^{LOO}-x_{cls} [mm]","m_{y}^{trk}"),
                                     ("dy","mx","y_{trk}^{LOO}-y_{cls} [mm]","m_{x}^{trk}"),("dy","my","y_{trk}^{LOO}-y_{cls} [mm]","m_{y}^{trk}")):
                name = f"h_{res}_vs_{sl}_{stage}_{det}"
                histos.update( { name:ROOT.TH2D(name,det+";"+slab+";"+rlab+";Tracks",40,slopelim[sl][0],slopelim[sl][1], 160,-0.04,+0.04) } )
    
        name = f"h_tunnel_width_x_{det}"; histos.update( { name:ROOT.TH1D(name,det+";Tunnel width [mm];Tracks",bintnl,limtnl[det][0],limtnl[det][1]) } )
        name = f"h_tunnel_width_y_{det}"; histos.update( { name:ROOT.TH1D(name,det+";Tunnel width [mm];Tracks",bintnl,limtnl[det][0],limtnl[det][1]) } )
 
        
        ### x binning: 128,-cfg["chipY"]/2.,+cfg["chipY"]/2.
        ### y binning: 128,-cfg["chipX"]/2.,+cfg["chipX"]/2.
        name = f"h_residual_zeroshrcls_dx_vs_x_{det}"; histos.update( { name:ROOT.TH2D(name,det+";x_{trk} [mm];x_{trk}^{LOO}-x_{cls} [mm];Tracks", 128,cx-cfg["chipY"]/2.,cx+cfg["chipY"]/2., nResBins*2,-absRes*20,+absRes*20) } )
        name = f"h_residual_zeroshrcls_dx_vs_y_{det}"; histos.update( { name:ROOT.TH2D(name,det+";y_{trk} [mm];x_{trk}^{LOO}-x_{cls} [mm];Tracks", 128,cy-cfg["chipX"]/2.,cy+cfg["chipX"]/2., nResBins*2,-absRes*20,+absRes*20) } )
        ###
        name = f"h_residual_zeroshrcls_dy_vs_x_{det}"; histos.update( { name:ROOT.TH2D(name,det+";x_{trk} [mm];y_{trk}^{LOO}-y_{cls} [mm];Tracks", 128,cx-cfg["chipY"]/2.,cx+cfg["chipY"]/2., nResBins*2,-absRes*20,+absRes*20) } )
        name = f"h_residual_zeroshrcls_dy_vs_y_{det}"; histos.update( { name:ROOT.TH2D(name,det+";y_{trk} [mm];y_{trk}^{LOO}-y_{cls} [mm];Tracks", 128,cy-cfg["chipX"]/2.,cy+cfg["chipX"]/2., nResBins*2,-absRes*20,+absRes*20) } )
        
    
    ####################################################
    for hname,hist in histos.items(): hist.Sumw2() #####
    ####################################################
    return histos


def book_shapes(cfg):
    dipole, flange = None, None   ### no dipole ([DIPOLE] left out): not drawn
    if("zDipoleExit" in cfg): dipole, flange = _dipole_shapes(cfg)
    if("xWindowWidth" not in cfg): return dipole, flange, None   ### no window (WORLD.world_*Window*): not drawn
    return dipole, flange, _window_shape(cfg)


def _dipole_shapes(cfg):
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
    return dipole, flange


def _window_shape(cfg):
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
    return window






##################################################
##################################################
##################################################
