# WTracker - written by Noam Tal Hod (noam.hod@weizmann.ac.il)
"""The histograms and outline shapes of the chip alignment (port of the booking part of
scripts/alignment_fitter_multirun.py; names, binnings and booking order unchanged)."""
from ..analysis.helpers import TRKTYPES, zELIwall
from ..analysis import hough_plots
from ..io.rootenv import import_root

ROOT = import_root()


def book_histos(cfg, iscross):
    """Returns the histograms, the dipole/flange/window outlines and the window settings the pages use."""
    ### some histos
    histos     = {}
    NscanBins  = 50
    absRes     = 0.05
    nResBins   = 50
    nResBins2D = 80
    ### cross-stave tracks carry the stave-to-stave offset (~0.8 mm in x) until the staves are aligned,
    ### so their dx spreads to ~+-0.7 mm (dy does not): wider dx windows for pages 4, 5, 8 and 10 there only
    dxcore     = 0.5 if(iscross) else absRes*3 ### page 4
    dxmid      = 0.8 if(iscross) else absRes*5 ### page 5
    dxzoom     = 0.8 if(iscross) else 0.25     ### pages 8 and 10
    ### track-slope ranges for the residual vs slope pages: cosmics are spread to ~0.3, the E320 beam to a few mrad
    slopelim   = cfg["track_slopes"]   ### the facility's (config/facilities.toml)
    ### residual range of the zoomed residual-vs-slope pages: a dz of ~30 um moves the residual by only ~4 um over
    ### the cosmic slope range, so it must be tight to see it (cross-stave residuals are broad before the stave alignment)
    slzoom     = dxzoom if(iscross) else 0.04

    ### track types (page 3): every track read from the pickles, and the selected ones (the tracks of all other pages)
    for name,title in (("hTrkTypes_all","all tracks in the pickles (before the alignment selections)"),("hTrkTypes_sel","selected tracks (used on all other pages)")):
        histos.update({ name: ROOT.TH1D(name,title+";;Tracks",4,-0.5,3.5) })
        for ib,lab in enumerate(TRKTYPES): histos[name].GetXaxis().SetBinLabel(ib+1,lab)

    ### chi2
    name = "hChi2DoF";       histos.update({ name: ROOT.TH1D(name,";#chi^{2}/N_{DoF};Tracks",200,0,50*4)})
    name = "hChi2DoF_full";  histos.update({ name: ROOT.TH1D(name,";#chi^{2}/N_{DoF};Tracks",200,0,cfg["cut_chi2dof_max"]*4)})
    name = "hChi2DoF_mid";   histos.update({ name: ROOT.TH1D(name,";#chi^{2}/N_{DoF};Tracks",200,0,200*4)})
    name = "hChi2DoF_small"; histos.update({ name: ROOT.TH1D(name,";#chi^{2}/N_{DoF};Tracks",100,0,20*4)})
    name = "hChi2DoF_zoom";  histos.update({ name: ROOT.TH1D(name,";#chi^{2}/N_{DoF};Tracks",200,0,5*4)})
    name = "hChi2DoF_tiny";  histos.update({ name: ROOT.TH1D(name,";#chi^{2}/N_{DoF};Tracks",200,0,5)})
    ### the layer-pair intersections in the track's Hough cell, as on the analysis pages (the user, 25 Dec 2026)
    name = "h_nIntersectionsPerTrack"; histos.update({ name: ROOT.TH1D(name,";N_{intersections}/Track;Tracks",25,0,25)})
    ### inclusive residuals: all chips of all tracks together (the title used to be the
    ### leftover det of the -ref loop, i.e. ALPIDE_0, and a NameError without -ref)
    name = "h_residual_x_sml_inc"; histos.update( { name:ROOT.TH1D(name,"all chips;#Deltax_{LOO} [mm];Tracks",int(nResBins*0.6),-absRes*0.6,+absRes*0.6) } )
    name = "h_residual_y_sml_inc"; histos.update( { name:ROOT.TH1D(name,"all chips;#Deltay_{LOO} [mm];Tracks",int(nResBins*0.6),-absRes*0.6,+absRes*0.6) } )
    name = "h_residual_x_mid_inc"; histos.update( { name:ROOT.TH1D(name,"all chips;#Deltax_{LOO} [mm];Tracks",nResBins,-absRes*3,+absRes*3) } )
    name = "h_residual_y_mid_inc"; histos.update( { name:ROOT.TH1D(name,"all chips;#Deltay_{LOO} [mm];Tracks",nResBins,-absRes*3,+absRes*3) } )
    name = "h_residual_x_ful_inc"; histos.update( { name:ROOT.TH1D(name,"all chips;#Deltax_{LOO} [mm];Tracks",nResBins*2,-0.05,+0.05) } )
    name = "h_residual_y_ful_inc"; histos.update( { name:ROOT.TH1D(name,"all chips;#Deltay_{LOO} [mm];Tracks",nResBins*2,-0.05,+0.05) } )
    ### inclusive response
    name = "h_response_x_sml_inc"; histos.update( { name:ROOT.TH1D(name,"all chips;#Deltax_{LOO}/#sigma_{LOO};Tracks",50,-5,+5) } )
    name = "h_response_y_sml_inc"; histos.update( { name:ROOT.TH1D(name,"all chips;#Deltay_{LOO}/#sigma_{LOO};Tracks",50,-5,+5) } )
    name = "h_response_x_ful_inc"; histos.update( { name:ROOT.TH1D(name,"all chips;#Deltax_{LOO}/#sigma_{LOO};Tracks",50,-5,+5) } )
    name = "h_response_y_ful_inc"; histos.update( { name:ROOT.TH1D(name,"all chips;#Deltay_{LOO}/#sigma_{LOO};Tracks",50,-5,+5) } )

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
        ### the same residuals and pulls split by cluster size, to calibrate the error per size.
        ### the error is per axis now: se_x=pitch/sqrt(12*nx), se_y=pitch/sqrt(12*ny), and the
        ### chip x/y are swapped into the tracking frame, so dxTnoGmm=dymm depends on NY.
        ### hence: the x residual is binned by ny and the y residual by nx.
        ### sizes are 1,2,3 and 4 meaning ">=4"
        for ncls in range(1,5):
            sfx = f"_n{ncls}" if(ncls<4) else "_n4up"
            ### the core is only a few um wide, so bin these much finer than the inclusive
            ### residuals: 0.25um per bin over +-25um, i.e. ~12 bins per sigma for a core fit
            name = f"h_residual_x_{det}{sfx}"; histos.update( {name:ROOT.TH1D(name,det+";#Deltax_{LOO} [mm];Tracks",200,-0.025,+0.025) } )
            name = f"h_residual_y_{det}{sfx}"; histos.update( {name:ROOT.TH1D(name,det+";#Deltay_{LOO} [mm];Tracks",200,-0.025,+0.025) } )
            name = f"h_response_x_{det}{sfx}"; histos.update( {name:ROOT.TH1D(name,det+";#Deltax_{LOO}/#sigma_{LOO};Tracks",100,-12.5,+12.5) } )
            name = f"h_response_y_{det}{sfx}"; histos.update( {name:ROOT.TH1D(name,det+";#Deltay_{LOO}/#sigma_{LOO};Tracks",100,-12.5,+12.5) } )

        ### the position windows are centred on the chip's nominal x,y (rdetectors): 0 for E320, but the
        ### ELI ALPIDE_0-4 stave sits at y=27.4mm, so a window around 0 only caught its overlap strip
        cx,cy = cfg["rdetectors"][det][0],cfg["rdetectors"][det][1]
        ### the occupancy
        name = f"h_y_vs_x_{det}"; histos.update( {name:ROOT.TH2D(name,f"{det};x_{{trk}} [mm];y_{{trk}} [mm];Tracks", 128,cx-cfg["chipY"]/2.,cx+cfg["chipY"]/2., 128,cy-cfg["chipX"]/2.,cy+cfg["chipX"]/2.) } )
        ### the corelation of the residuals and the positions
        name = f"h_dx_vs_x_{det}"; histos.update( {name:ROOT.TH2D(name,f"{det};x_{{trk}} [mm];#Deltax_{{LOO}} [mm];Tracks", 128,cx-cfg["chipY"]/2.,cx+cfg["chipY"]/2., nResBins*2,-absRes*20,+absRes*20) } )
        name = f"h_dx_vs_y_{det}"; histos.update( {name:ROOT.TH2D(name,f"{det};y_{{trk}} [mm];#Deltax_{{LOO}} [mm];Tracks", 128,cy-cfg["chipX"]/2.,cy+cfg["chipX"]/2., nResBins*2,-absRes*20,+absRes*20) } )
        name = f"h_dy_vs_x_{det}"; histos.update( {name:ROOT.TH2D(name,f"{det};x_{{trk}} [mm];#Deltay_{{LOO}} [mm];Tracks", 128,cx-cfg["chipY"]/2.,cx+cfg["chipY"]/2., nResBins*2,-absRes*20,+absRes*20) } )
        name = f"h_dy_vs_y_{det}"; histos.update( {name:ROOT.TH2D(name,f"{det};y_{{trk}} [mm];#Deltay_{{LOO}} [mm];Tracks", 128,cy-cfg["chipX"]/2.,cy+cfg["chipX"]/2., nResBins*2,-absRes*20,+absRes*20) } )
        ### same but more ganular and zoomed in
        name = f"h_dx_vs_x_zoom_{det}"; histos.update( {name:ROOT.TH2D(name,f"{det};x_{{trk}} [mm];#Deltax_{{LOO}} [mm];Tracks", 500,cx-cfg["chipY"]/2.,cx+cfg["chipY"]/2.,  300,-dxzoom,+dxzoom) } )
        name = f"h_dx_vs_y_zoom_{det}"; histos.update( {name:ROOT.TH2D(name,f"{det};y_{{trk}} [mm];#Deltax_{{LOO}} [mm];Tracks", 1000,cy-cfg["chipX"]/2.,cy+cfg["chipX"]/2., 300,-dxzoom,+dxzoom) } )
        name = f"h_dy_vs_x_zoom_{det}"; histos.update( {name:ROOT.TH2D(name,f"{det};x_{{trk}} [mm];#Deltay_{{LOO}} [mm];Tracks", 500,cx-cfg["chipY"]/2.,cx+cfg["chipY"]/2.,  300,-0.25,+0.25) } )
        name = f"h_dy_vs_y_zoom_{det}"; histos.update( {name:ROOT.TH2D(name,f"{det};y_{{trk}} [mm];#Deltay_{{LOO}} [mm];Tracks", 1000,cy-cfg["chipX"]/2.,cy+cfg["chipX"]/2., 300,-0.25,+0.25) } )
        ### the residuals vs the track slope: a plane that sits dz off its nominal z gives dx ~ -m_x*dz and dy ~ -m_y*dz
        ### (less what the line fit absorbs), so the profiles of dx vs m_x and dy vs m_y slope like -dz
        for sl,(slo,shi) in (("mx",slopelim["mx"]),("my",slopelim["my"])):
            stit = "m_{x}^{trk}" if(sl=="mx") else "m_{y}^{trk}"
            name = f"h_dx_vs_{sl}_{det}";      histos.update( {name:ROOT.TH2D(name,f"{det};{stit};#Deltax_{{LOO}} [mm];Tracks", 100,slo,shi, nResBins*2,-absRes*20,+absRes*20) } )
            name = f"h_dy_vs_{sl}_{det}";      histos.update( {name:ROOT.TH2D(name,f"{det};{stit};#Deltay_{{LOO}} [mm];Tracks", 100,slo,shi, nResBins*2,-absRes*20,+absRes*20) } )
            name = f"h_dx_vs_{sl}_zoom_{det}"; histos.update( {name:ROOT.TH2D(name,f"{det};{stit};#Deltax_{{LOO}} [mm];Tracks", 40,slo,shi, 160,-slzoom,+slzoom) } )
            name = f"h_dy_vs_{sl}_zoom_{det}"; histos.update( {name:ROOT.TH2D(name,f"{det};{stit};#Deltay_{{LOO}} [mm];Tracks", 40,slo,shi, 160,-slzoom,+slzoom) } )
        ### the 2D residuals
        name = f"h_residual_zeroshrcls_xy_{det}";     histos.update( { name:ROOT.TH2D(name,det+";#Deltax_{LOO} [mm];#Deltay_{LOO} [mm];Tracks",nResBins,-dxcore,+dxcore, nResBins,-absRes*3,+absRes*3) } )
        name = f"h_residual_zeroshrcls_xy_mid_{det}"; histos.update( { name:ROOT.TH2D(name,det+";#Deltax_{LOO} [mm];#Deltay_{LOO} [mm];Tracks",nResBins,-dxmid,+dxmid, nResBins,-absRes*5,+absRes*5) } )
        ### the dipole exit
        name = "hDipole"; histos.update({ name: ROOT.TH2D(name,"Dipole exit plane;x [mm];y [mm];Extrapolated Tracks",200,-80,+80, 200,-70,+90) })
        name = "hFlange"; histos.update({ name: ROOT.TH2D(name,"Dipole flange plane;x [mm];y [mm];Extrapolated Tracks",120,-80,+80, 120,-70,+90) })
        name = "hWindow"; histos.update({ name: ROOT.TH2D(name,"Vacuum window plane;x [mm];y [mm];Extrapolated Tracks",120,-70,+70, 120,50,+190) })
        ### ELI has no dipole: the tracks are extrapolated to the wall instead (as in pickle_analyzer)
        name = "hD_ELI_wall"; histos.update({ name: ROOT.TH2D(name,f"ELI wall plane (z~{zELIwall} mm);x [mm];y [mm];Extrapolated Tracks", 100,-1000,+1000, 100,-1000,+1000) })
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

    dipole, flange = None, None   ### no dipole ([DIPOLE] left out): not drawn
    if("zDipoleExit" in cfg):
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

    window = None   ### no window (WORLD.world_*Window*): not drawn
    if("xWindowWidth" in cfg):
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
    ### the Hough plots of the analysis (waves, intersections, tunnel widths), for the tracks of the combination
    ### (the user, 29 Dec 2026); last in the file and on the last two pages
    histos.update(hough_plots.book(cfg))
    return histos, (dipole, flange, window), dict(NscanBins=NscanBins, absRes=absRes, nResBins=nResBins,
                                                  nResBins2D=nResBins2D, dxcore=dxcore, dxmid=dxmid, dxzoom=dxzoom,
                                                  slopelim=slopelim, slzoom=slzoom)
