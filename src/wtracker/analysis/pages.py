# WTracker - written by Noam Tal Hod (noam.hod@weizmann.ac.il)
"""The PDF pages of the analysis step, <run>_allplots.pdf (port of the drawing part of scripts/pickle_analyzer.py).
The drawing also sets ranges and styles of the histograms that are written to <run>_allplots.root afterwards,
so it is kept as it was."""


from ..io.rootenv import import_root
from .helpers import draw_truth_overlay, fit1, get_error_graph, get_toy, h1h2max, th2_lsq_slope
from .multiplicity import draw_analysis_page as draw_multiplicity_page

ROOT = import_root()


def draw_pages(a):
    """All pages, in the old order; returns the three graphs that are also written (grxz, gryz, grpz)."""
    cfg, histos, histos0 = a.cfg, a.histos, a.histos0
    foupdfname, det_canvas, det_pad = str(a.pdf_path), a.det_canvas, a.det_pad
    beam_line, wall_page, bynumber, B, LB = a.beam_line, a.wall_page, a.pads_by_number, a.B, a.LB
    dipole, flange, window = a.dipole, a.flange, a.window
    arr_theta_xz, arr_theta_yz, arr_theta_yz_pass = a.arr_theta_xz, a.arr_theta_yz, a.arr_theta_yz_pass
    dotoyhsit, rnd = a.dotoyhsit, a.rnd
    runnum = a.runnum
    ### plot the geometry distributions

    ### the blank canvas keeps opening the pdf as before; the MC truth comes right after it
    cnv = ROOT.TCanvas("cnv_dipole_window","",500,500)
    cnv.Update()
    cnv.SaveAs(f"{foupdfname}(")
    del cnv

    if(cfg["isMC"] and cfg["isFakeMC"] and "h_mctruth_E" in histos):
        cnv = ROOT.TCanvas("cnv_mctruth_pos","",1500,900)
        cnv.Divide(3,2)
        for i,nm in enumerate(["h_mctruth_vz","h_mctruth_vx","h_mctruth_vy","h_mctruth_vy_vs_vx",
                               "h_mctruth_theta_xz","h_mctruth_theta_yz"]):
            cnv.cd(i+1); ROOT.gPad.SetTicks(1,1); ROOT.gPad.SetGridx(); ROOT.gPad.SetGridy()
            histos[nm].Draw("colz" if(histos[nm].InheritsFrom("TH2")) else "hist")
        cnv.Update(); cnv.SaveAs(f"{foupdfname}"); del cnv
        cnv = ROOT.TCanvas("cnv_mctruth_mom","",1500,900)
        cnv.Divide(3,2)
        for i,nm in enumerate(["h_mctruth_E","h_mctruth_pz","h_mctruth_px","h_mctruth_py","h_mctruth_py_vs_px"]):
            cnv.cd(i+1); ROOT.gPad.SetTicks(1,1); ROOT.gPad.SetGridx(); ROOT.gPad.SetGridy()
            histos[nm].Draw("colz" if(histos[nm].InheritsFrom("TH2")) else "hist")
        cnv.Update(); cnv.SaveAs(f"{foupdfname}"); del cnv

        ### per-plane truth occupancy: signal in red, background in blue, drawn on top of each
        ### other so the butterfly and the flat background are immediately distinguishable
        for what,lbl in (("pix","pixels"),("cls","clusters")):
            if(f"h_mctruth_{what}_sig_{cfg['detectors'][0]}" not in histos0): continue
            ### the chip is 1024x512 pixels, so a pad must be twice as wide as it is tall for the
            ### map to come out undistorted, and the chips are stacked top to bottom. ROOT fits
            ### the canvas to the page by WIDTH and clips whatever is too tall, so the canvas
            ### must not be taller than A4's own aspect (0.707): two pads of 2:1 give 1.0 and
            ### fit, three give 0.67 and the bottom chip is lost. hence two chips to a page.
            perpage = 2
            dets = cfg["detectors"]
            for ipage in range(0,len(dets),perpage):
                chunk = dets[ipage:ipage+perpage]
                padw  = 900
                cnv = ROOT.TCanvas(f"cnv_mctruth_{what}_{ipage}","",padw,int(len(chunk)*padw/2.))
                cnv.Divide(1,len(chunk))
                keepmc = []
                for i,det in enumerate(chunk):
                    cnv.cd(i+1); ROOT.gPad.SetTicks(1,1)
                    hs = histos0[f"h_mctruth_{what}_sig_{det}"]
                    hb = histos0[f"h_mctruth_{what}_bkg_{det}"]
                    hs.SetMarkerColor(ROOT.kRed);  hs.SetMarkerStyle(20); hs.SetMarkerSize(0.25)
                    hb.SetMarkerColor(ROOT.kBlue); hb.SetMarkerStyle(20); hb.SetMarkerSize(0.25)
                    hs.SetTitle(f"{det} truth {lbl};x [pixel];y [pixel]")
                    ### "scat" scales the dot density to each histogram's OWN maximum, so two
                    ### overlaid maps would be drawn on different scales and the eye would read
                    ### the wrong ratio. force a common maximum.
                    mx = max(hs.GetMaximum(),hb.GetMaximum())
                    hs.SetMaximum(mx); hb.SetMaximum(mx)
                    hs.SetMinimum(0.);  hb.SetMinimum(0.)
                    hs.Draw("scat"); hb.Draw("scat same")
                    keepmc += [hs,hb]
                    if(i==0):
                        lgmc = ROOT.TLegend(0.12,0.78,0.60,0.90); lgmc.SetBorderSize(0); lgmc.SetFillStyle(0)
                        lgmc.AddEntry(hs,"signal","p"); lgmc.AddEntry(hb,"background","p"); lgmc.Draw()
                        keepmc.append(lgmc)
                cnv.Update(); cnv.SaveAs(f"{foupdfname}"); del cnv

    ### the multiplicities per event: pixels and clusters per chip, tunnels, seeds and tracks (the user, 25 Dec 2026;
    ### the histograms were booked and filled as in the old code, but on no page)
    draw_multiplicity_page(foupdfname, cfg, histos, runnum, bdt=(getattr(a, "bdt", None) is not None))


    grxz = None
    gryz = None
    grpz = None

    if(beam_line):
        cnv = ROOT.TCanvas("cnv_dipole_window","",1000,500)
        cnv.Divide(2,1)
        cnv.cd(1)
        ROOT.gPad.SetTicks(1,1)
        histos["hD_zoomout_before_cuts"].Draw("colz")
        dipole.Draw()
        ROOT.gPad.RedrawAxis()
        cnv.cd(2)
        ROOT.gPad.SetTicks(1,1)
        histos["hD_zoomout_after_cuts"].Draw("colz")
        dipole.Draw()
        ROOT.gPad.RedrawAxis()
        cnv.Update()
        cnv.SaveAs(f"{foupdfname}")
        del cnv

        cnv = ROOT.TCanvas("cnv_dipole_window","",1000,500)
        cnv.Divide(2,1)
        cnv.cd(1)
        ROOT.gPad.SetTicks(1,1)
        ROOT.gPad.SetGridx()
        ROOT.gPad.SetGridy()
        # histos["hD_before_cuts"].Draw("colz")
        histos["hD_before_cuts_coarse"].Draw("colz")
        dipole.Draw()
        ROOT.gPad.RedrawAxis()
        cnv.cd(2)
        ROOT.gPad.SetTicks(1,1)
        ROOT.gPad.SetGridx()
        ROOT.gPad.SetGridy()
        # histos["hD_after_cuts"].Draw("colz")
        histos["hD_after_cuts_coarse"].Draw("colz")
        dipole.Draw()
        ROOT.gPad.RedrawAxis()
        cnv.Update()
        cnv.SaveAs(f"{foupdfname}")
        del cnv

        ### the same dipole exit plane, split by truth-matching degree. MC only.
        if("hD_before_cuts_match5" in histos):
            cnv = ROOT.TCanvas("cnv_dipole_match","",1000,1000)
            cnv.Divide(2,2)
            for i,nm in enumerate(["hD_before_cuts_match5","hD_before_cuts_matchlo",
                                   "hD_after_cuts_match5", "hD_after_cuts_matchlo"]):
                cnv.cd(i+1)
                ROOT.gPad.SetTicks(1,1); ROOT.gPad.SetGridx(); ROOT.gPad.SetGridy()
                histos[nm].Draw("colz")
                dipole.Draw()
                ROOT.gPad.RedrawAxis()
            cnv.Update()
            cnv.SaveAs(f"{foupdfname}")
            del cnv
            print("---------------dipole split by matching degree")

            ### and the residual against the truth production point, 5/5 vs the rest overlaid
            cnv = ROOT.TCanvas("cnv_dipole_resid","",1000,1000)
            cnv.Divide(2,2)
            for i,base in enumerate(["hD_x_resid","hD_y_resid","hD_y_response"]):
                cnv.cd(i+1)
                ROOT.gPad.SetTicks(1,1); ROOT.gPad.SetLogy()
                h5 = histos[f"{base}_match5"]; hl = histos[f"{base}_matchlo"]
                h5.SetLineColor(ROOT.kRed);  h5.SetLineWidth(2)
                hl.SetLineColor(ROOT.kBlue); hl.SetLineWidth(2)
                hmx = max(h5.GetMaximum(),hl.GetMaximum(),1.)
                h5.SetMaximum(2.*hmx); h5.SetMinimum(0.5)
                h5.Draw("hist"); hl.Draw("hist same")
                lgr = ROOT.TLegend(0.55,0.70,0.88,0.88); lgr.SetBorderSize(0); lgr.SetFillStyle(4000)
                lgr.AddEntry(h5,f"5/5 matched (mean {h5.GetMean():+.2f}, rms {h5.GetRMS():.2f})","l")
                lgr.AddEntry(hl,f"0/5-4/5 (mean {hl.GetMean():+.2f}, rms {hl.GetRMS():.2f})","l")
                lgr.Draw("same")
                ROOT.gPad.RedrawAxis()
                ROOT.SetOwnership(lgr,False)
            cnv.Update()
            cnv.SaveAs(f"{foupdfname}")
            del cnv
            print("---------------dipole residual vs truth")


        glb_dx = cfg["global_corr_dx"]
        glb_tx = cfg["global_corr_thetax"]
        # glb_ty = cfg["global_corr_thetay"]
        glb_dy = cfg["global_corr_dy"]
        cut_strp = cfg["cut_strip"]
        cut_spot = cfg["cut_spot"]
        # noGlobalAlignment      = (glb_tx==0 and glb_ty==0 and glb_dx==0 and glb_dy==0 and cut_strp==False and cut_spot==False)
        # noGlobAlgnWithStrip    = (glb_tx==0 and glb_ty==0 and glb_dx==0 and glb_dy==0 and cut_strp==True  and cut_spot==False) ## strip cut has to be around the orig blob
        # partialGlobalAlignment = (glb_tx!=0 and glb_ty!=0 and glb_dx==0 and glb_dy==0 and cut_strp==False and cut_spot==False)
        # partGlobalAlgnWithStrp = (glb_tx!=0 and glb_ty!=0 and glb_dx==0 and glb_dy==0 and cut_strp==True  and cut_spot==False) ## strip cut has to be around the new blob
        # fullGlobalAlignment    = (glb_tx!=0 and glb_ty!=0 and glb_dx!=0 and glb_dy!=0 and cut_strp==False and cut_spot==False)
        # fullGlobAlgnWithStrip  = (glb_tx!=0 and glb_ty!=0 and glb_dx!=0 and glb_dy!=0 and cut_strp==True  and cut_spot==False) ## strip cut has to be around the new blob
        # fullGlobAlgFullSel     = (glb_tx!=0 and glb_ty!=0 and glb_dx!=0 and glb_dy!=0 and cut_strp==False and cut_spot==True)

        noGlobalAlignment      = (glb_tx==0 and glb_dx==0 and glb_dy==0 and cut_strp==False and cut_spot==False)
        noGlobAlgnWithStrip    = (glb_tx==0 and glb_dx==0 and glb_dy==0 and cut_strp==True  and cut_spot==False) ## strip cut has to be around the orig blob
        partialGlobalAlignment = (glb_tx!=0 and glb_dx==0 and glb_dy==0 and cut_strp==False and cut_spot==False) 
        partGlobalAlgnWithStrp = (glb_tx!=0 and glb_dx==0 and glb_dy==0 and cut_strp==True  and cut_spot==False) ## strip cut has to be around the new blob
        fullGlobalAlignment    = (glb_tx!=0 and glb_dx!=0 and glb_dy!=0 and cut_strp==False and cut_spot==False)
        fullGlobAlgnWithStrip  = (glb_tx!=0 and glb_dx!=0 and glb_dy!=0 and cut_strp==True  and cut_spot==False) ## strip cut has to be around the new blob
        fullGlobAlgFullSel     = (glb_tx!=0 and glb_dx!=0 and glb_dy!=0 and cut_strp==False and cut_spot==True)

        algn_label = "NULL"
        if(noGlobalAlignment):      algn_label = "Before global alignment"
        if(noGlobAlgnWithStrip):    algn_label = "Outlier tracks removed"
        if(partialGlobalAlignment): algn_label = "Partial global alignment"
        if(partGlobalAlgnWithStrp): algn_label = "Partial alignment w/o outliers"
        if(fullGlobalAlignment):    algn_label = "Full global alignment"
        if(fullGlobAlgnWithStrip):  algn_label = "Global alignment w/o outliers"
        if(fullGlobAlgFullSel):     algn_label = "Full selection"
        algn_sufix = "NULL"
        if(noGlobalAlignment):      algn_sufix = ""
        if(noGlobAlgnWithStrip):    algn_sufix = "_no_outliers"
        if(partialGlobalAlignment): algn_sufix = "_partial_glob_algn"
        if(partGlobalAlgnWithStrp): algn_sufix = "_partial_glob_algn_no_outliers"
        if(fullGlobalAlignment):    algn_sufix = "_full_glob_algn"
        if(fullGlobAlgnWithStrip):  algn_sufix = "_full_glob_algn_no_outliers"
        if(fullGlobAlgFullSel):     algn_sufix = "_full_selection"

        print(f'cfg["xOffset0"]={cfg["xOffset0"]}, cfg["thetax"]={cfg["thetax"]}, cfg["yOffset0"]={cfg["yOffset0"]}, cfg["cut_strip"]={cfg["cut_strip"]}, cfg["cut_spot"]={cfg["cut_spot"]}')
        print(f"noGlobalAlignment={noGlobalAlignment}")
        print(f"noGlobAlgnWithStrip={noGlobAlgnWithStrip}")
        print(f"partialGlobalAlignment={partialGlobalAlignment}")
        print(f"fullGlobalAlignment={fullGlobalAlignment}")
        print(f"algn_label={algn_label}, algn_sufix={algn_sufix}")


        hDipoleExitNoCuts = histos["hD_before_cuts"].Clone("hDipoleExitNoCuts")
        hDipoleExitNoCuts.SetTitle("Dipole exit plane;x_{LAB} [mm];y_{LAB} [mm];Back-extrapolated tracks")
        ROOT.gStyle.SetPadRightMargin(0.15)
        cnv = ROOT.TCanvas("cnv_dipole_exit_no_cuts","",550,500)
        cnv.SetTicks(1,1)
        cnv.SetGridx()
        cnv.SetGridy()
        if(hDipoleExitNoCuts.GetMaximum()<3): hDipoleExitNoCuts.SetMaximum(3)
        hDipoleExitNoCuts.Draw("colz")
        palette = cnv.GetPrimitive("palette")
        if not palette: palette = hDipoleExitNoCuts.FindObject("palette")
        if palette:
            palette.SetX1NDC(0.86)
            palette.SetX2NDC(0.91)
        cnv.Modified()
        dipole.Draw()
        flange.Draw()
        s = ROOT.TLatex()
        s.SetNDC(1)
        s.SetTextAlign(13)
        s.SetTextColor(ROOT.kBlack)
        s.SetTextFont(22)
        s.SetTextSize(0.045)
        s.DrawLatex(0.15,0.88,f"Run {runnum}")
        #
        s = ROOT.TLatex()
        s.SetNDC(1)
        s.SetTextAlign(13)
        s.SetTextColor(ROOT.kBlack)
        s.SetTextFont(132)
        s.SetTextSize(0.045)
        s.DrawLatex(0.15,0.83,f"#mu_{{x}}={hDipoleExitNoCuts.GetMean(1):.1f} mm, #sigma_{{x}}={hDipoleExitNoCuts.GetStdDev(1):.1f} mm")
        s.DrawLatex(0.15,0.78,f"#mu_{{y}}={hDipoleExitNoCuts.GetMean(2):.1f} mm, #sigma_{{y}}={hDipoleExitNoCuts.GetStdDev(2):.1f} mm")
        #
        s = ROOT.TLatex()
        s.SetNDC(1)
        s.SetTextAlign(13)
        s.SetTextColor(ROOT.kBlack)
        s.SetTextFont(132)
        s.SetTextSize(0.045)
        s.DrawLatex(0.35,0.88,f"({algn_label})")
        #
        s = ROOT.TLatex()
        s.SetNDC(1)
        s.SetTextAlign(13)
        s.SetTextColor(ROOT.kBlue)
        s.SetTextFont(132)
        s.SetTextSize(0.045)
        s.DrawLatex(0.36,0.67,"Dipole aperture")
        #
        s = ROOT.TLatex()
        s.SetNDC(1)
        s.SetTextAlign(13)
        s.SetTextColor(ROOT.kAzure+1)
        s.SetTextFont(132)
        s.SetTextSize(0.045)
        s.DrawLatex(0.13,0.625,"Flange aperture")
        cnv.Update()
        cnv.SaveAs(f'{foupdfname.replace(".pdf","")}_dipole_exit_nocuts{algn_sufix}.pdf')
        del cnv
        print("---------------1")


        hDipoleExitWithCuts = histos["hD_after_cuts"].Clone("hDipoleExitWithCuts")
        hDipoleExitWithCuts.SetTitle("Dipole exit plane;x_{LAB} [mm];y_{LAB} [mm];Back-extrapolated tracks")
        cnv = ROOT.TCanvas("cnv_dipole_exit_with_cuts","",550,500)
        cnv.cd()
        ROOT.gStyle.SetPadRightMargin(0.15)
        cnv.SetTicks(1,1)
        cnv.SetGridx()
        cnv.SetGridy()
        if(hDipoleExitWithCuts.GetMaximum()<3): hDipoleExitWithCuts.SetMaximum(3)
        hDipoleExitWithCuts.Draw("colz")
        palette = cnv.GetPrimitive("palette")
        if not palette: palette = hDipoleExitWithCuts.FindObject("palette")
        if palette:
            palette.SetX1NDC(0.86)
            palette.SetX2NDC(0.91)
        cnv.Modified()
        dipole.Draw()
        flange.Draw()
        s = ROOT.TLatex()
        s.SetNDC(1)
        s.SetTextAlign(13)
        s.SetTextColor(ROOT.kBlack)
        s.SetTextFont(22)
        s.SetTextSize(0.045)
        s.DrawLatex(0.15,0.88,f"Run {runnum}")
        #
        s = ROOT.TLatex()
        s.SetNDC(1)
        s.SetTextAlign(13)
        s.SetTextColor(ROOT.kBlack)
        s.SetTextFont(132)
        s.SetTextSize(0.045)
        s.DrawLatex(0.15,0.83,f"#mu_{{x}}={hDipoleExitWithCuts.GetMean(1):.1f} mm, #sigma_{{x}}={hDipoleExitWithCuts.GetStdDev(1):.1f} mm")
        s.DrawLatex(0.15,0.78,f"#mu_{{y}}={hDipoleExitWithCuts.GetMean(2):.1f} mm, #sigma_{{y}}={hDipoleExitWithCuts.GetStdDev(2):.1f} mm")
        #
        s = ROOT.TLatex()
        s.SetNDC(1)
        s.SetTextAlign(13)
        s.SetTextColor(ROOT.kBlack)
        s.SetTextFont(132)
        s.SetTextSize(0.045)
        s.DrawLatex(0.35,0.88,f"({algn_label})")
        #
        s = ROOT.TLatex()
        s.SetNDC(1)
        s.SetTextAlign(13)
        s.SetTextColor(ROOT.kBlue)
        s.SetTextFont(132)
        s.SetTextSize(0.045)
        s.DrawLatex(0.36,0.67,"Dipole aperture")
        #
        s = ROOT.TLatex()
        s.SetNDC(1)
        s.SetTextAlign(13)
        s.SetTextColor(ROOT.kAzure+1)
        s.SetTextFont(132)
        s.SetTextSize(0.045)
        s.DrawLatex(0.13,0.625,"Flange aperture")
        cnv.Update()
        cnv.SaveAs(f'{foupdfname.replace(".pdf","")}_dipole_exit_withcuts{algn_sufix}.pdf')
        del cnv
        print("---------------2")


        cnv = ROOT.TCanvas("cnv_dipole_window","",1000,500)
        cnv.Divide(2,1)
        cnv.cd(1)
        ROOT.gPad.SetTicks(1,1)
        ROOT.gPad.SetGridy()
        ROOT.gPad.SetGridx()
        histos["hD_zoomin_before_cuts"].Draw("colz")
        dipole.Draw()
        ROOT.gPad.RedrawAxis()
        cnv.cd(2)
        ROOT.gPad.SetTicks(1,1)
        ROOT.gPad.SetGridy()
        ROOT.gPad.SetGridx()
        histos["hD_zoomin_after_cuts"].Draw("colz")
        dipole.Draw()
        ROOT.gPad.RedrawAxis()
        cnv.Update()
        cnv.SaveAs(f"{foupdfname}")
        del cnv


        cnv = ROOT.TCanvas("cnv_dipole_window","",1000,500)
        cnv.Divide(2,1)
        cnv.cd(1)
        ROOT.gPad.SetTicks(1,1)
        ROOT.gPad.SetGridx()
        ROOT.gPad.SetGridy()
        histos["hF_before_cuts"].Draw("colz")
        flange.Draw()
        ROOT.gPad.RedrawAxis()
        cnv.cd(2)
        ROOT.gPad.SetTicks(1,1)
        ROOT.gPad.SetGridx()
        ROOT.gPad.SetGridy()
        histos["hF_after_cuts"].Draw("colz")
        flange.Draw()
        ROOT.gPad.RedrawAxis()
        cnv.Update()
        cnv.SaveAs(f"{foupdfname}")
        del cnv
        print("---------------3")

        if(window is not None):   ### the vacuum window plane: only with a window (WORLD.world_*Window*)
            cnv = ROOT.TCanvas("cnv_dipole_window","",1000,500)
            cnv.Divide(2,1)
            cnv.cd(1)
            ROOT.gPad.SetTicks(1,1)
            ROOT.gPad.SetGridx()
            ROOT.gPad.SetGridy()
            histos["hW_before_cuts"].Draw("colz")
            window.Draw()
            ROOT.gPad.RedrawAxis()
            cnv.cd(2)
            ROOT.gPad.SetTicks(1,1)
            ROOT.gPad.SetGridx()
            ROOT.gPad.SetGridy()
            histos["hW_after_cuts"].Draw("colz")
            window.Draw()
            ROOT.gPad.RedrawAxis()
            cnv.Update()
            cnv.SaveAs(f"{foupdfname}")
            del cnv
        print("---------------4")

        ### the track angles after the cuts, xz on the left and yz on the right, with the MC
        ### truth of the same tracks on top. the before/after-cuts pair used to get a page each
        ### and both pads showed the same thing whenever the cuts kept everything.
        cnv = ROOT.TCanvas("cnv_dipole_window","",1000,500)
        cnv.Divide(2,1)
        keepang = []
        for ipad,proj in ((1,"xz"),(2,"yz")):
            cnv.cd(ipad)
            ROOT.gPad.SetTicks(1,1)
            hrec = histos[f"hTheta_{proj}_after_cuts"]
            hrec.SetLineColor(ROOT.kBlue)
            hrec.Draw("hist")
            keepang.append(hrec)
            if(cfg["isMC"] and cfg["isFakeMC"]):
                htru = histos[f"hTheta_{proj}_tru"]
                htru.SetLineColor(ROOT.kRed)
                htru.Draw("hist same")
                lgang = ROOT.TLegend(0.62,0.75,0.88,0.88); lgang.SetBorderSize(0); lgang.SetFillStyle(0)
                lgang.AddEntry(hrec,"Reco","l"); lgang.AddEntry(htru,"Truth","l"); lgang.Draw()
                keepang += [htru,lgang]
            ROOT.gPad.RedrawAxis()
        cnv.Update()
        cnv.SaveAs(f"{foupdfname}")
        del cnv
        print("---------------5")



        if(dotoyhsit):
            ROOT.gStyle.SetErrorX(0.5)
            hxz = histos["hTheta_xz_before_cuts"].Clone("hxz")
            hyz = histos["hTheta_yz_before_cuts"].Clone("hyz")
            hpz = histos["hPf_small"].Clone("hpz")
            hxz.SetBinErrorOption(ROOT.TH1.kPoisson)
            hyz.SetBinErrorOption(ROOT.TH1.kPoisson)
            hxzl = histos["hTheta_xz_before_cuts"].Clone("hxz_down")
            hxzh = histos["hTheta_xz_before_cuts"].Clone("hxz_up")
            hyzl = histos["hTheta_yz_before_cuts"].Clone("hyz_down")
            hyzh = histos["hTheta_yz_before_cuts"].Clone("hyz_up")
            hpzl = histos["hPf_small"].Clone("hpz_down")
            hpzh = histos["hPf_small"].Clone("hpz_up")
            err_xz_rad      = 0.001 ## [rad] ## From step 3 of the local-alignment process in the paper
            err_yz_rad      = 0.001 ## [rad] ## From step 3 of the local-alignment process in the paper
            err_thet_yz_rad = 0.001 ## [rad] ## This is due to the tilt: from the bin width of the θ_yz distribution (i.e., from the uncertainty on θ^max_yz)
            fOutToys = ROOT.TFile(str(a.paths.dir / f"{a.paths.stem}_toys.root"),"RECREATE")
            hyz.Write()
            hpz.Write()
            for i in range(1000): get_toy(i,arr_theta_xz,htH=hxzh,htL=hxzl,err=err_xz_rad,rnd=rnd,B=B,LB=LB)
            for i in range(1000): get_toy(i,arr_theta_yz,htH=hyzh,htL=hyzl,err=err_yz_rad,rnd=rnd,B=B,LB=LB)
            for i in range(1000): get_toy(i,arr_theta_yz_pass,htH=hyzh,htL=hyzl,err=err_yz_rad,rnd=rnd,B=B,LB=LB,hpzH=hpzh,hpzL=hpzl,err_thet_yz=err_thet_yz_rad)
            fOutToys.Close()
            grxz = get_error_graph(cfg,"grxz",h0=hxz,hh=hxzh,hl=hxzl)
            gryz = get_error_graph(cfg,"gryz",h0=hyz,hh=hyzh,hl=hyzl)
            grpz = get_error_graph(cfg,"grpz",h0=hpz,hh=hpzh,hl=hpzl)
            #
            hxz.GetXaxis().SetTitle("Track #theta_{xz} (LAB frame) [rad]")
            hyz.GetXaxis().SetTitle("Track #theta_{yz} (LAB frame) [rad]")
            hxz.SetMarkerStyle(20)
            hyz.SetMarkerStyle(20)
            hxz.SetMarkerSize(1)
            hyz.SetMarkerSize(1)
            hxz.SetMarkerColor(ROOT.kBlack)
            hyz.SetMarkerColor(ROOT.kBlack)
            hxz.SetLineColor(ROOT.kBlack)
            hyz.SetLineColor(ROOT.kBlack)
            #
            hxz.SetMaximum(420)
            hyz.SetMaximum(250)
            hxz.GetXaxis().SetTitleOffset(1.3)
            hyz.GetXaxis().SetTitleOffset(1.3)
            cnv = ROOT.TCanvas("cnv_dipole_window","",1100,500)
            cnv.Divide(2,1)
            cnv.cd(1)
            ROOT.gPad.SetTicks(1,1)
            hxz.Draw("e1p")
            grxz.Draw("E2 same")
            # grxz.SetMarkerStyle(25)
            # grxz.SetMarkerSize(1)
            # grxz.Draw("e1p same")
            cnv.RedrawAxis()
            s = ROOT.TLatex()
            s.SetNDC(1)
            s.SetTextAlign(13)
            s.SetTextColor(ROOT.kBlack)
            s.SetTextFont(22)
            s.SetTextSize(0.045)
            s.DrawLatex(0.57,0.85,f"Run {runnum}")
            #
            s = ROOT.TLatex()
            s.SetNDC(1)
            s.SetTextAlign(13)
            s.SetTextColor(ROOT.kBlack)
            s.SetTextFont(132)
            s.SetTextSize(0.045)
            s.DrawLatex(0.56,0.80,f"#mu={hxz.GetMean():.3f} rad")
            s.DrawLatex(0.56,0.75,f"#sigma={hxz.GetStdDev():.3f} rad")
            s.DrawLatex(0.56,0.70,f"#theta_{{xz}}^{{max}}={hxz.GetXaxis().GetBinCenter(hxz.GetMaximumBin()):.3f} rad")
            #
            cnv.cd(2)
            ROOT.gPad.SetTicks(1,1)
            hyz.Draw("e1p")
            gryz.Draw("E2 same")
            cnv.RedrawAxis()
            s = ROOT.TLatex()
            s.SetNDC(1)
            s.SetTextAlign(13)
            s.SetTextColor(ROOT.kBlack)
            s.SetTextFont(22)
            s.SetTextSize(0.045)
            s.DrawLatex(0.17,0.85,f"Run {runnum}")
            #
            s = ROOT.TLatex()
            s.SetNDC(1)
            s.SetTextAlign(13)
            s.SetTextColor(ROOT.kBlack)
            s.SetTextFont(132)
            s.SetTextSize(0.045)
            s.DrawLatex(0.16,0.80,f"#mu={hyz.GetMean():.3f} rad")
            s.DrawLatex(0.16,0.75,f"#sigma={hyz.GetStdDev():.3f} rad")
            s.DrawLatex(0.16,0.70,f"#theta_{{yz}}^{{max}}={hyz.GetXaxis().GetBinCenter(hyz.GetMaximumBin()):.3f} rad")
            #
            cnv.Update()
            cnv.SaveAs(f'{foupdfname.replace(".pdf","")}_angles_nocuts.pdf')
            del cnv
            ROOT.gStyle.SetErrorX(0.0)
        print("---------------6")



        ### the yz angles are drawn next to the xz ones on the merged page above
        print("---------------6.1")

        if(cfg["isMC"] and cfg["isFakeMC"]):
            cnv = ROOT.TCanvas("cnv_dipole_window","",1000,500)
            cnv.Divide(2,1)
            cnv.cd(1)
            ROOT.gPad.SetTicks(1,1)
            histos["hTheta_xz_response"].Draw("hist")
            ROOT.gPad.RedrawAxis()
            cnv.cd(2)
            ROOT.gPad.SetTicks(1,1)
            histos["hTheta_yz_response"].Draw("hist")
            ROOT.gPad.RedrawAxis()
            cnv.Update()
            cnv.SaveAs(f"{foupdfname}")
            del cnv

            ### the efficiency-vs-angle page is gone: the same behaviour is already visible
            ### from the reco-vs-truth overlay above. (it was also dividing hTheta_xz_tru by
            ### hTheta_xz_tru_all, which are booked over DIFFERENT x ranges, so the xz one was
            ### meaningless anyway.)

            cnv = ROOT.TCanvas("cnv_dipole_window","",1000,500)
            cnv.Divide(2,1)
            cnv.cd(1)
            ROOT.gPad.SetTicks(1,1)
            histos["hD_x_response"].Draw("hist")
            ROOT.gPad.RedrawAxis()
            cnv.cd(2)
            ROOT.gPad.SetTicks(1,1)
            histos["hD_y_response"].Draw("hist")
            ROOT.gPad.RedrawAxis()
            cnv.Update()
            cnv.SaveAs(f"{foupdfname}")
            del cnv

        cnv = ROOT.TCanvas("cnv_dipole_window","",500,500)
        cnv.SetTicks(1,1)
        histos["hdExit"].Draw("hist")
        cnv.RedrawAxis()
        cnv.Update()
        cnv.SaveAs(f"{foupdfname}")
        del cnv
        print("---------------7")



        # cnv = ROOT.TCanvas("cnv_dipole_window","",1000,500)
        # cnv.Divide(2,1)
        # cnv.cd(1)
        # ROOT.gPad.SetTicks(1,1)
        # histos["hdExit"].Draw("hist")
        # cnv.RedrawAxis()
        # cnv.cd(2)
        # ROOT.gPad.SetTicks(1,1)
        # histos["hThetad_yz"].Draw("hist")
        # cnv.RedrawAxis()
        # cnv.Update()
        # cnv.SaveAs(f"{foupdfname}")

        cnv = ROOT.TCanvas("cnv_dipole_window","",1000,500)
        # cnv = ROOT.TCanvas("cnv_dipole_window","",1500,500)
        cnv.Divide(2,1)
        # cnv.Divide(3,1)
        cnv.cd(1)
        ROOT.gPad.SetTicks(1,1)
        histos["hThetaf_yz"].Draw("hist")
        draw_truth_overlay(cfg,histos,"hThetaf_yz","hThetaf_yz_tru")
        ROOT.gPad.RedrawAxis()
        cnv.cd(2)
        # ROOT.gPad.SetTicks(1,1)
        # histos["hThetad_yz"].Draw("hist")
        # ROOT.gPad.RedrawAxis()
        # cnv.cd(3)
        ROOT.gPad.SetTicks(1,1)
        histos["hThetar_yz"].Draw("hist")
        draw_truth_overlay(cfg,histos,"hThetar_yz","hThetaf_yz_tru")
        ROOT.gPad.RedrawAxis()
        cnv.Update()
        cnv.SaveAs(f"{foupdfname}")
        del cnv
        print("---------------8")


        cnv = ROOT.TCanvas("cnv_dipole_window","",1000,500)
        # cnv = ROOT.TCanvas("cnv_dipole_window","",1500,500)
        cnv.Divide(2,1)
        # cnv.Divide(3,1)
        cnv.cd(1)
        ROOT.gPad.SetTicks(1,1)
        histos["hPf_small"].Draw("hist")
        draw_truth_overlay(cfg,histos,"hPf_small","hPf_small_tru")
        cnv.RedrawAxis()
        cnv.cd(2)
        # ROOT.gPad.SetTicks(1,1)
        # histos["hPd_small"].Draw("hist")
        # cnv.RedrawAxis()
        cnv.cd(3)
        ROOT.gPad.SetTicks(1,1)
        histos["hPr_small"].Draw("hist")
        draw_truth_overlay(cfg,histos,"hPr_small","hPf_small_tru")
        cnv.RedrawAxis()
        cnv.Update()
        cnv.SaveAs(f"{foupdfname}")
        del cnv
        print("---------------9")


        cnv = ROOT.TCanvas("cnv_dipole_window","",1000,500)
        # cnv = ROOT.TCanvas("cnv_dipole_window","",1500,500)
        cnv.Divide(2,1)
        # cnv.Divide(3,1)
        cnv.cd(1)
        ROOT.gPad.SetTicks(1,1)
        histos["hPf_zoom"].Draw("hist")
        draw_truth_overlay(cfg,histos,"hPf_zoom","hPf_zoom_tru")
        cnv.RedrawAxis()
        cnv.cd(2)
        # ROOT.gPad.SetTicks(1,1)
        # histos["hPd_zoom"].Draw("hist")
        # cnv.RedrawAxis()
        cnv.cd(3)
        ROOT.gPad.SetTicks(1,1)
        histos["hPr_zoom"].Draw("hist")
        draw_truth_overlay(cfg,histos,"hPr_zoom","hPf_zoom_tru")
        cnv.RedrawAxis()
        cnv.Update()
        cnv.SaveAs(f"{foupdfname}")
        del cnv
        print("---------------10")


        cnv = ROOT.TCanvas("cnv_dipole_window","",1000,500)
        # cnv = ROOT.TCanvas("cnv_dipole_window","",1500,500)
        cnv.Divide(2,1)
        # cnv.Divide(3,1)
        cnv.cd(1)
        ROOT.gPad.SetTicks(1,1)
        histos["hPf"].Draw("hist")
        draw_truth_overlay(cfg,histos,"hPf","hPf_tru")
        cnv.RedrawAxis()
        cnv.cd(2)
        # ROOT.gPad.SetTicks(1,1)
        # histos["hPd"].Draw("hist")
        # cnv.RedrawAxis()
        cnv.cd(3)
        ROOT.gPad.SetTicks(1,1)
        histos["hPr"].Draw("hist")
        draw_truth_overlay(cfg,histos,"hPr","hPf_tru")
        cnv.RedrawAxis()
        cnv.Update()
        cnv.SaveAs(f"{foupdfname}")
        del cnv

        cnv = ROOT.TCanvas("cnv_dipole_window","",500,500)
        cnv.SetTicks(1,1)
        histos["hPf"].Draw("hist")
        draw_truth_overlay(cfg,histos,"hPf","hPf_tru")
        cnv.RedrawAxis()
        cnv.Update()
        cnv.SaveAs(f"{foupdfname}")
        del cnv
        print("---------------11")


        # cnv = ROOT.TCanvas("cnv_dipole_window","",500,500)
        # cnv.SetTicks(1,1)
        # histos["hPd"].Draw("hist")
        # cnv.RedrawAxis()
        # cnv.Update()
        # cnv.SaveAs(f"{foupdfname}")

        cnv = ROOT.TCanvas("cnv_dipole_window","",500,500)
        cnv.SetTicks(1,1)
        histos["hPr"].Draw("hist")
        draw_truth_overlay(cfg,histos,"hPr","hPf_tru")
        cnv.RedrawAxis()
        cnv.Update()
        cnv.SaveAs(f"{foupdfname}")
        del cnv
        print("---------------12")


        # cnv = ROOT.TCanvas("cnv_dipole_window","",1000,500)
        # # cnv = ROOT.TCanvas("cnv_dipole_window","",1500,500)
        # cnv.Divide(2,1)
        # # cnv.Divide(3,1)
        # cnv.cd(1)
        # ROOT.gPad.SetTicks(1,1)
        # histos["hPf_vs_dExit"].Draw("colz")
        # ROOT.gPad.RedrawAxis()
        # cnv.cd(2)
        # # ROOT.gPad.SetTicks(1,1)
        # # histos["hPd_vs_dExit"].Draw("colz")
        # # ROOT.gPad.RedrawAxis()
        # # cnv.cd(3)
        # ROOT.gPad.SetTicks(1,1)
        # histos["hPr_vs_dExit"].Draw("colz")
        # ROOT.gPad.RedrawAxis()
        # cnv.Update()
        # cnv.SaveAs(f"{foupdfname}")

        cnv = ROOT.TCanvas("cnv_dipole_window","",1000,500)
        # cnv = ROOT.TCanvas("cnv_dipole_window","",1500,500)
        cnv.Divide(2,1)
        # cnv.Divide(3,1)
        cnv.cd(1)
        ROOT.gPad.SetTicks(1,1)
        histos["hPf_vs_thetaf"].Draw("colz")
        ROOT.gPad.RedrawAxis()
        cnv.cd(2)
        # ROOT.gPad.SetTicks(1,1)
        # histos["hPd_vs_thetad"].Draw("colz")
        # ROOT.gPad.RedrawAxis()
        # cnv.cd(3)
        ROOT.gPad.SetTicks(1,1)
        histos["hPr_vs_thetar"].Draw("colz")
        ROOT.gPad.RedrawAxis()
        cnv.Update()
        cnv.SaveAs(f"{foupdfname}")
        del cnv
        print("---------------13")

        # cnv = ROOT.TCanvas("cnv_dipole_window","",1500,500)
        # cnv.Divide(3,1)
        # cnv.cd(1)
        # # ROOT.gPad.SetLogy()
        # ROOT.gPad.SetTicks(1,1)
        # histos["hDexit_vs_thetaf"].Draw("colz")
        # ROOT.gPad.RedrawAxis()
        # cnv.cd(2)
        # # ROOT.gPad.SetLogy()
        # ROOT.gPad.SetTicks(1,1)
        # histos["hDexit_vs_thetad"].Draw("colz")
        # ROOT.gPad.RedrawAxis()
        # cnv.cd(3)
        # # ROOT.gPad.SetLogy()
        # ROOT.gPad.SetTicks(1,1)
        # histos["hDexit_vs_thetar"].Draw("colz")
        # ROOT.gPad.RedrawAxis()
        # cnv.Update()
        # cnv.SaveAs(f"{foupdfname}")

        cnv = ROOT.TCanvas("cnv_dipole_window","",500,500)
        # cnv = ROOT.TCanvas("cnv_dipole_window","",1000,500)
        # cnv.Divide(2,1)
        # cnv.cd(1)
        # ROOT.gPad.SetTicks(1,1)
        # histos["hThetad_vs_thetaf"].Draw("colz")
        # dipole.Draw()
        # ROOT.gPad.RedrawAxis()
        # cnv.cd(2)
        ROOT.gPad.SetTicks(1,1)
        histos["hThetar_vs_thetaf"].Draw("colz")
        dipole.Draw()
        ROOT.gPad.RedrawAxis()
        cnv.Update()
        cnv.SaveAs(f"{foupdfname}")
        del cnv
        print("---------------14")



    if(wall_page):
        cnv = ROOT.TCanvas("cnv_eli_wall","",500,500)
        ROOT.gPad.SetTicks(1,1)
        ROOT.gPad.SetGridy()
        ROOT.gPad.SetGridx()
        histos["hD_ELI_wall"].Draw("colz")
        ROOT.gPad.RedrawAxis()
        cnv.Update()
        cnv.SaveAs(f"{foupdfname}")
        del cnv

    ### track types: all reconstructed tracks (left) and the ones after the cuts (right)
    cnv = ROOT.TCanvas("cnv_trktypes","",1600,500)
    cnv.Divide(2,1)
    for ipad,name in enumerate(["hTrkTypes_all","hTrkTypes_sel"]):
        cnv.cd(ipad+1)
        ROOT.gPad.SetTicks(1,1)
        ROOT.gPad.SetRightMargin(0.05)
        h = histos[name]
        h.SetLineColor(ROOT.kBlack if(ipad==0) else ROOT.kRed)
        h.SetLineWidth(2)
        h.SetMarkerSize(1.8) ### the text size
        h.SetMinimum(0)
        h.SetMaximum(1.2*h.GetMaximum())
        h.GetXaxis().SetLabelSize(0.06)
        h.Draw("hist text0")
        ROOT.gPad.RedrawAxis()
    cnv.Update()
    cnv.SaveAs(f"{foupdfname}")
    del cnv


    cnv = ROOT.TCanvas("cnv_nintersections","",500,500)
    ROOT.gPad.SetTicks(1,1)
    histos["h_nIntersectionsPerTrack"].Draw("hist")
    ROOT.gPad.RedrawAxis()
    cnv.Update()
    cnv.SaveAs(f"{foupdfname}")
    del cnv


    leg = ROOT.TLegend(0.3,0.8,0.7,0.88)
    leg.SetFillStyle(4000) # will be transparent
    leg.SetFillColor(0)
    leg.SetTextFont(42)
    leg.SetTextSize(0.037)
    leg.SetBorderSize(0)
    leg.AddEntry(histos["hChi2DoF_full_alowshrcls"],"Baseline w/shared clusters","l")
    leg.AddEntry(histos["hChi2DoF_full_zeroshrcls"],"Baseline w/o shared clusters","l")

    cnv = ROOT.TCanvas("cnv_dipole_window","",500,500)
    cnv.SetTicks(1,1)
    hmax = h1h2max(histos["hChi2DoF_full_alowshrcls"],histos["hChi2DoF_full_zeroshrcls"])
    histos["hChi2DoF_full_alowshrcls"].SetMinimum(0)
    histos["hChi2DoF_full_zeroshrcls"].SetMinimum(0)
    histos["hChi2DoF_full_alowshrcls"].SetMaximum(1.1*hmax)
    histos["hChi2DoF_full_zeroshrcls"].SetMaximum(1.1*hmax)  
    histos["hChi2DoF_full_alowshrcls"].SetLineColor(ROOT.kBlack)
    histos["hChi2DoF_full_zeroshrcls"].SetLineColor(ROOT.kRed)
    histos["hChi2DoF_full_alowshrcls"].Draw("hist")
    histos["hChi2DoF_full_zeroshrcls"].Draw("hist same")
    leg.Draw("same")
    cnv.RedrawAxis()
    cnv.Update()
    cnv.SaveAs(f"{foupdfname}")
    del cnv
    print("---------------15")

    cnv = ROOT.TCanvas("cnv_dipole_window","",500,500)
    cnv.SetTicks(1,1)
    hmax = h1h2max(histos["hChi2DoF_lrg_alowshrcls"],histos["hChi2DoF_lrg_zeroshrcls"])
    histos["hChi2DoF_lrg_alowshrcls"].SetMinimum(0)
    histos["hChi2DoF_lrg_zeroshrcls"].SetMinimum(0)
    histos["hChi2DoF_lrg_alowshrcls"].SetMaximum(1.1*hmax)
    histos["hChi2DoF_lrg_zeroshrcls"].SetMaximum(1.1*hmax)  
    histos["hChi2DoF_lrg_alowshrcls"].SetLineColor(ROOT.kBlack)
    histos["hChi2DoF_lrg_zeroshrcls"].SetLineColor(ROOT.kRed)
    histos["hChi2DoF_lrg_alowshrcls"].Draw("hist")
    histos["hChi2DoF_lrg_zeroshrcls"].Draw("hist same")
    leg.Draw("same")
    cnv.RedrawAxis()
    cnv.Update()
    cnv.SaveAs(f"{foupdfname}")
    del cnv
    print("---------------15.1")

    ### truth-matching degree vs chi2/dof. MC only.
    if("hTrkMatch" in histos):
        npl = len(cfg["detectors"])
        cnv = ROOT.TCanvas("cnv_trkmatch","",1000,1000)
        cnv.Divide(2,2)
        cnv.cd(1); ROOT.gPad.SetTicks(1,1); ROOT.gPad.SetLogy()
        histos["hTrkMatch"].SetLineColor(ROOT.kBlack); histos["hTrkMatch"].Draw("hist text0")
        for i,nm in enumerate(["hTrkMatch_vs_chi2dof_zoom","hTrkMatch_vs_chi2dof_mid","hTrkMatch_vs_chi2dof_lrg"]):
            cnv.cd(i+2); ROOT.gPad.SetTicks(1,1); ROOT.gPad.SetLogz(); ROOT.gPad.SetRightMargin(0.14)
            histos[nm].Draw("colz")
        cnv.Update(); cnv.SaveAs(f"{foupdfname}"); del cnv
        print("---------------15.2")

        ### the chi2/dof of each matching degree on one plot - this is the discriminating view
        cnv = ROOT.TCanvas("cnv_trkmatch_split","",500,500)
        cnv.SetTicks(1,1); cnv.SetLogy()
        cols = [ROOT.kGray+1,ROOT.kViolet,ROOT.kBlue,ROOT.kGreen+2,ROOT.kOrange+1,ROOT.kRed]
        legm = ROOT.TLegend(0.60,0.60,0.88,0.88); legm.SetFillStyle(4000); legm.SetBorderSize(0)
        hmax = max([histos[f"hChi2DoF_lrg_match{m}"].GetMaximum() for m in range(npl+1)]+[1.])
        first = True
        for m in range(npl+1):
            h = histos[f"hChi2DoF_lrg_match{m}"]
            h.SetLineColor(cols[m%len(cols)]); h.SetLineWidth(2)
            h.SetTitle(";#chi^{2}/N_{DoF};Tracks")
            h.SetMaximum(2.*hmax); h.SetMinimum(0.5)
            h.Draw("hist" if(first) else "hist same"); first = False
            legm.AddEntry(h,f"{m}/{npl} matched ({h.GetEntries():.0f})","l")
        legm.Draw("same")
        cnv.RedrawAxis(); cnv.Update(); cnv.SaveAs(f"{foupdfname}"); del cnv
        print("---------------15.3")

    cnv = ROOT.TCanvas("cnv_dipole_window","",500,500)
    cnv.SetTicks(1,1)
    hmax = h1h2max(histos["hChi2DoF_mid_alowshrcls"],histos["hChi2DoF_mid_zeroshrcls"])
    histos["hChi2DoF_mid_alowshrcls"].SetMinimum(0)
    histos["hChi2DoF_mid_zeroshrcls"].SetMinimum(0)
    histos["hChi2DoF_mid_alowshrcls"].SetMaximum(1.1*hmax)
    histos["hChi2DoF_mid_zeroshrcls"].SetMaximum(1.1*hmax)  
    histos["hChi2DoF_mid_alowshrcls"].SetLineColor(ROOT.kBlack)
    histos["hChi2DoF_mid_zeroshrcls"].SetLineColor(ROOT.kRed)
    histos["hChi2DoF_mid_alowshrcls"].Draw("hist")
    histos["hChi2DoF_mid_zeroshrcls"].Draw("hist same")
    leg.Draw("same")
    cnv.RedrawAxis()
    cnv.Update()
    cnv.SaveAs(f"{foupdfname}")
    del cnv
    print("---------------16")


    cnv = ROOT.TCanvas("cnv_dipole_window","",500,500)
    cnv.SetTicks(1,1)
    hmax = h1h2max(histos["hChi2DoF_alowshrcls"],histos["hChi2DoF_zeroshrcls"])
    histos["hChi2DoF_alowshrcls"].SetMaximum(1.1*hmax)
    histos["hChi2DoF_zeroshrcls"].SetMaximum(1.1*hmax)
    histos["hChi2DoF_alowshrcls"].SetMinimum(0)
    histos["hChi2DoF_zeroshrcls"].SetMinimum(0)
    histos["hChi2DoF_alowshrcls"].SetLineColor(ROOT.kBlack)
    histos["hChi2DoF_zeroshrcls"].SetLineColor(ROOT.kRed)
    histos["hChi2DoF_alowshrcls"].Draw("hist")
    histos["hChi2DoF_zeroshrcls"].Draw("hist same")
    leg.Draw("same")
    cnv.RedrawAxis()
    cnv.Update()
    cnv.SaveAs(f"{foupdfname}")
    del cnv
    print("---------------17")


    cnv = ROOT.TCanvas("cnv_dipole_window","",500,500)
    cnv.SetTicks(1,1)
    hmax = h1h2max(histos["hChi2DoF_small_alowshrcls"],histos["hChi2DoF_small_zeroshrcls"])
    histos["hChi2DoF_small_alowshrcls"].SetMinimum(0)
    histos["hChi2DoF_small_zeroshrcls"].SetMinimum(0)
    histos["hChi2DoF_small_alowshrcls"].SetMaximum(1.1*hmax)
    histos["hChi2DoF_small_zeroshrcls"].SetMaximum(1.1*hmax)
    histos["hChi2DoF_small_alowshrcls"].SetLineColor(ROOT.kBlack)
    histos["hChi2DoF_small_zeroshrcls"].SetLineColor(ROOT.kRed)
    histos["hChi2DoF_small_alowshrcls"].Draw("hist")
    histos["hChi2DoF_small_zeroshrcls"].Draw("hist same")
    leg.Draw("same")
    cnv.RedrawAxis()
    cnv.Update()
    cnv.SaveAs(f"{foupdfname}")
    del cnv
    print("---------------18")


    cnv = ROOT.TCanvas("cnv_dipole_window","",500,500)
    cnv.SetTicks(1,1)
    hmax = h1h2max(histos["hChi2DoF_zoom_alowshrcls"],histos["hChi2DoF_zoom_zeroshrcls"])
    histos["hChi2DoF_zoom_alowshrcls"].SetMinimum(0)
    histos["hChi2DoF_zoom_zeroshrcls"].SetMinimum(0)
    histos["hChi2DoF_zoom_alowshrcls"].SetMaximum(1.1*hmax)
    histos["hChi2DoF_zoom_zeroshrcls"].SetMaximum(1.1*hmax)
    histos["hChi2DoF_zoom_alowshrcls"].SetLineColor(ROOT.kBlack)
    histos["hChi2DoF_zoom_zeroshrcls"].SetLineColor(ROOT.kRed)
    histos["hChi2DoF_zoom_alowshrcls"].Draw("hist")
    histos["hChi2DoF_zoom_zeroshrcls"].Draw("hist same")
    leg.Draw("same")
    cnv.RedrawAxis()
    cnv.Update()
    cnv.SaveAs(f"{foupdfname}")
    del cnv
    print("---------------19")



    if(not bynumber):
        cnv = ROOT.TCanvas("cnv_occupancy_raw_pixels","",1500,500)
        cnv.Divide(5,1)
        for idet,det in enumerate(cfg["detectors"]):
            cnv.cd(idet+1)
            ROOT.gPad.SetTicks(1,1)
            histos0[f"h_pix_occ_2D_labframe_{det}"].SetTitle(f"{det} Pixel occupancy;x [mm]; y [mm]")
            hmax = histos0[f"h_pix_occ_2D_labframe_{det}"].GetMaximum()
            if(hmax<3): histos0[f"h_pix_occ_2D_labframe_{det}"].SetMaximum( hmax + 3)
            histos0[f"h_pix_occ_2D_labframe_{det}"].Draw("colz")
            ROOT.gPad.RedrawAxis()
        cnv.Update()
        cnv.SaveAs(f"{foupdfname}")
        del cnv
        print("---------------19.0")
        if(cfg["runtype"]!="cosmics"):   ### the butterfly is a beam shape: no such page for cosmics
            cnv = ROOT.TCanvas("cnv_occupancy_raw_pixels_btrfly","",1500,500)
            cnv.Divide(5,1)
            for idet,det in enumerate(cfg["detectors"]):
                cnv.cd(idet+1)
                ROOT.gPad.SetTicks(1,1)
                histos0[f"h_pix_occ_2D_labframe_btrfly_{det}"].SetTitle(f"{det} Pixel occupancy in butterfly;x [mm]; y [mm]")
                hmax = histos0[f"h_pix_occ_2D_labframe_btrfly_{det}"].GetMaximum()
                if(hmax<3): histos0[f"h_pix_occ_2D_labframe_btrfly_{det}"].SetMaximum( hmax + 3)
                histos0[f"h_pix_occ_2D_labframe_btrfly_{det}"].Draw("colz")
                ROOT.gPad.RedrawAxis()
            cnv.Update()
            cnv.SaveAs(f"{foupdfname}")
            del cnv
        print("---------------19.01")
    if(bynumber):
        cnv = ROOT.TCanvas("cnv_occupancy_raw_pixels","",1500,1100)
        cnv.Divide(5,2)
        for idet,det in enumerate(cfg["detectors"]):
            cnv.cd(det_pad(idet,det))
            ROOT.gPad.SetTicks(1,1)
            histos0[f"h_pix_occ_2D_labframe_{det}"].SetTitle(f"{det} Pixel occupancy;x [mm]; y [mm]")
            hmax = histos0[f"h_pix_occ_2D_labframe_{det}"].GetMaximum()
            if(hmax<3): histos0[f"h_pix_occ_2D_labframe_{det}"].SetMaximum( hmax + 3)
            histos0[f"h_pix_occ_2D_labframe_{det}"].Draw("colz")
            ROOT.gPad.RedrawAxis()
        cnv.Update()
        cnv.SaveAs(f"{foupdfname}")
        del cnv
        print("---------------19.0")

    if(not bynumber):
        cnv = ROOT.TCanvas("cnv_occupancy_raw_clusters","",1500,500)
        cnv.Divide(5,1)
        for idet,det in enumerate(cfg["detectors"]):
            cnv.cd(det_pad(idet,det))
            ROOT.gPad.SetTicks(1,1)
            histos0[f"h_cls_occ_2D_labframe_{det}"].SetTitle(f"{det} Cluster occupancy;x [mm]; y [mm]")
            hmax = histos0[f"h_cls_occ_2D_labframe_{det}"].GetMaximum()
            if(hmax<3): histos0[f"h_cls_occ_2D_labframe_{det}"].SetMaximum( hmax + 3)
            histos0[f"h_cls_occ_2D_labframe_{det}"].Draw("colz")
            ROOT.gPad.RedrawAxis()
        cnv.Update()
        cnv.SaveAs(f"{foupdfname}")
        del cnv
        print("---------------19.02")
        if(cfg["runtype"]!="cosmics"):   ### the butterfly is a beam shape: no such page for cosmics
            cnv = ROOT.TCanvas("cnv_occupancy_raw_clusters_btrfly","",1500,500)
            cnv.Divide(5,1)
            for idet,det in enumerate(cfg["detectors"]):
                cnv.cd(det_pad(idet,det))
                ROOT.gPad.SetTicks(1,1)
                histos0[f"h_cls_occ_2D_labframe_btrfly_{det}"].SetTitle(f"{det} Cluster occupancy in butterfly;x [mm]; y [mm]")
                hmax = histos0[f"h_cls_occ_2D_labframe_btrfly_{det}"].GetMaximum()
                if(hmax<3): histos0[f"h_cls_occ_2D_labframe_btrfly_{det}"].SetMaximum( hmax + 3)
                histos0[f"h_cls_occ_2D_labframe_btrfly_{det}"].Draw("colz")
                ROOT.gPad.RedrawAxis()
            cnv.Update()
            cnv.SaveAs(f"{foupdfname}")
            del cnv
        print("---------------19.03")
    if(bynumber):
        cnv = ROOT.TCanvas("cnv_occupancy_raw_clusters","",1500,1100)
        cnv.Divide(5,2)
        for idet,det in enumerate(cfg["detectors"]):
            cnv.cd(det_pad(idet,det))
            ROOT.gPad.SetTicks(1,1)
            histos0[f"h_cls_occ_2D_labframe_{det}"].SetTitle(f"{det} Cluster occupancy;x [mm]; y [mm]")
            hmax = histos0[f"h_cls_occ_2D_labframe_{det}"].GetMaximum()
            if(hmax<3): histos0[f"h_cls_occ_2D_labframe_{det}"].SetMaximum( hmax + 3)
            histos0[f"h_cls_occ_2D_labframe_{det}"].Draw("colz")
            ROOT.gPad.RedrawAxis()
        cnv.Update()
        cnv.SaveAs(f"{foupdfname}")
        del cnv
        print("---------------19.02")




    if(not bynumber):
        cnv = ROOT.TCanvas("cnv_occupancy_clusters","",1500,500)
        cnv.Divide(5,1)
        for idet,det in enumerate(cfg["detectors"]):
            cnv.cd(det_pad(idet,det))
            ROOT.gPad.SetTicks(1,1)
            hmax = histos[f"h_cls_occ_2D_{det}"].GetMaximum()
            if(hmax<3): histos[f"h_cls_occ_2D_{det}"].SetMaximum( hmax + 3)
            histos[f"h_cls_occ_2D_{det}"].Draw("colz")
            ROOT.gPad.RedrawAxis()
        cnv.Update()
        cnv.SaveAs(f"{foupdfname}")
        del cnv
        print("---------------19.1")
        cnv = ROOT.TCanvas("cnv_occupancy_clusters_after","",1500,500)
        cnv.Divide(5,1)
        for idet,det in enumerate(cfg["detectors"]):
            cnv.cd(det_pad(idet,det))
            ROOT.gPad.SetTicks(1,1)
            hmax = histos[f"h_cls_occ_2D_{det}_after_cuts"].GetMaximum()
            if(hmax<3): histos[f"h_cls_occ_2D_{det}_after_cuts"].SetMaximum( hmax + 3)
            histos[f"h_cls_occ_2D_{det}_after_cuts"].Draw("colz")
            ROOT.gPad.RedrawAxis()
        cnv.Update()
        cnv.SaveAs(f"{foupdfname}")
        del cnv
        print("---------------19.11")
    if(bynumber):
        cnv = ROOT.TCanvas("cnv_occupancy_clusters","",1500,1100)
        cnv.Divide(5,2)
        for idet,det in enumerate(cfg["detectors"]):
            cnv.cd(det_pad(idet,det))
            ROOT.gPad.SetTicks(1,1)
            hmax = histos[f"h_cls_occ_2D_{det}"].GetMaximum()
            if(hmax<3): histos[f"h_cls_occ_2D_{det}"].SetMaximum( hmax + 3)
            histos[f"h_cls_occ_2D_{det}"].Draw("colz")
            ROOT.gPad.RedrawAxis()
        cnv.Update()
        cnv.SaveAs(f"{foupdfname}")
        del cnv
        print("---------------19.1")
        cnv = ROOT.TCanvas("cnv_occupancy_clusters_after","",1500,1100)
        cnv.Divide(5,2)
        for idet,det in enumerate(cfg["detectors"]):
            cnv.cd(det_pad(idet,det))
            ROOT.gPad.SetTicks(1,1)
            hmax = histos[f"h_cls_occ_2D_{det}_after_cuts"].GetMaximum()
            if(hmax<3): histos[f"h_cls_occ_2D_{det}_after_cuts"].SetMaximum( hmax + 3)
            histos[f"h_cls_occ_2D_{det}_after_cuts"].Draw("colz")
            ROOT.gPad.RedrawAxis()
        cnv.Update()
        cnv.SaveAs(f"{foupdfname}")
        del cnv
        print("---------------19.11")


    if(not bynumber):
        cnv = ROOT.TCanvas("cnv_occupancy_tracks","",1500,500)
        cnv.Divide(5,1)
        for idet,det in enumerate(cfg["detectors"]):
            cnv.cd(det_pad(idet,det))
            ROOT.gPad.SetTicks(1,1)
            hmax = histos[f"h_trk_occ_2D_{det}"].GetMaximum()
            if(hmax<3): histos[f"h_trk_occ_2D_{det}"].SetMaximum( hmax + 3)
            histos[f"h_trk_occ_2D_{det}"].Draw("colz")
            ROOT.gPad.RedrawAxis()
        cnv.Update()
        cnv.SaveAs(f"{foupdfname}")
        del cnv
        print("---------------19.2")
        cnv = ROOT.TCanvas("cnv_occupancy_tracks_after","",1500,500)
        cnv.Divide(5,1)
        for idet,det in enumerate(cfg["detectors"]):
            cnv.cd(det_pad(idet,det))
            ROOT.gPad.SetTicks(1,1)
            hmax = histos[f"h_trk_occ_2D_{det}_after_cuts"].GetMaximum()
            if(hmax<3): histos[f"h_trk_occ_2D_{det}_after_cuts"].SetMaximum( hmax + 3)
            histos[f"h_trk_occ_2D_{det}_after_cuts"].Draw("colz")
            ROOT.gPad.RedrawAxis()
        cnv.Update()
        cnv.SaveAs(f"{foupdfname}")
        del cnv
        print("---------------19.22")
    if(bynumber):
        cnv = ROOT.TCanvas("cnv_occupancy_tracks","",1500,1100)
        cnv.Divide(5,2)
        for idet,det in enumerate(cfg["detectors"]):
            cnv.cd(det_pad(idet,det))
            ROOT.gPad.SetTicks(1,1)
            hmax = histos[f"h_trk_occ_2D_{det}"].GetMaximum()
            if(hmax<3): histos[f"h_trk_occ_2D_{det}"].SetMaximum( hmax + 3)
            histos[f"h_trk_occ_2D_{det}"].Draw("colz")
            ROOT.gPad.RedrawAxis()
        cnv.Update()
        cnv.SaveAs(f"{foupdfname}")
        del cnv
        print("---------------19.2")

        cnv = ROOT.TCanvas("cnv_occupancy_tracks_after","",1500,1100)
        cnv.Divide(5,2)
        for idet,det in enumerate(cfg["detectors"]):
            cnv.cd(det_pad(idet,det))
            ROOT.gPad.SetTicks(1,1)
            hmax = histos[f"h_trk_occ_2D_{det}_after_cuts"].GetMaximum()
            if(hmax<3): histos[f"h_trk_occ_2D_{det}_after_cuts"].SetMaximum( hmax + 3)
            histos[f"h_trk_occ_2D_{det}_after_cuts"].Draw("colz")
            ROOT.gPad.RedrawAxis()
        cnv.Update()
        cnv.SaveAs(f"{foupdfname}")
        del cnv
        print("---------------19.22")





    cnv = ROOT.TCanvas("cnv_occupancy_clusters","",1000,500)
    cnv.Divide(2,1)
    cnv.cd(1)
    ROOT.gPad.SetTicks(1,1)
    ROOT.gPad.SetLogy()
    histos["h_cls_absdx"].Draw("hist")
    ROOT.gPad.RedrawAxis()
    cnv.cd(2)
    ROOT.gPad.SetTicks(1,1)
    ROOT.gPad.SetLogy()
    histos["h_cls_absdy"].Draw("hist")
    ROOT.gPad.RedrawAxis()
    cnv.Update()
    cnv.SaveAs(f"{foupdfname}")
    del cnv
    print("---------------19.3")

    if(beam_line):
        cnv = ROOT.TCanvas("cnv_theta2","",1100,500)
        cnv.Divide(2,1)
        cnv.cd(1)
        ROOT.gPad.SetTicks(2,1)
        ROOT.gPad.SetLogx()
        ROOT.gPad.SetLogy()
        histos["h_MLE_theta1_logx_before_cuts"].SetLineColor(ROOT.kBlack)
        histos["h_MLE_theta1_logx_before_cuts"].Draw("hist")
        histos["h_MLE_theta1_logx_after_cuts"].SetLineColor(ROOT.kRed)
        histos["h_MLE_theta1_logx_after_cuts"].Draw("hist same")
        ROOT.gPad.RedrawAxis()
        cnv.cd(2)
        ROOT.gPad.SetTicks(2,1)
        ROOT.gPad.SetLogx()
        ROOT.gPad.SetLogy()
        histos["h_MLE_theta2_logx_before_cuts"].SetLineColor(ROOT.kBlack)
        histos["h_MLE_theta2_logx_before_cuts"].Draw("hist")
        histos["h_MLE_theta2_logx_after_cuts"].SetLineColor(ROOT.kRed)
        histos["h_MLE_theta2_logx_after_cuts"].Draw("hist same")
        ROOT.gPad.RedrawAxis()
        cnv.Update()
        cnv.SaveAs(f"{foupdfname}")
        del cnv
        print("---------------19.4")

        cnv = ROOT.TCanvas("cnv_theta2_lin","",1100,500)
        cnv.Divide(2,1)
        cnv.cd(1)
        ROOT.gPad.SetTicks(2,1)
        # ROOT.gPad.SetLogx()
        # ROOT.gPad.SetLogy()
        histos["h_MLE_theta1_linx_before_cuts"].SetLineColor(ROOT.kBlack)
        histos["h_MLE_theta1_linx_before_cuts"].Draw("hist")
        histos["h_MLE_theta1_linx_after_cuts"].SetLineColor(ROOT.kRed)
        histos["h_MLE_theta1_linx_after_cuts"].Draw("hist same")
        ROOT.gPad.RedrawAxis()
        cnv.cd(2)
        ROOT.gPad.SetTicks(2,1)
        # ROOT.gPad.SetLogx()
        # ROOT.gPad.SetLogy()
        histos["h_MLE_theta2_linx_before_cuts"].SetLineColor(ROOT.kBlack)
        histos["h_MLE_theta2_linx_before_cuts"].Draw("hist")
        histos["h_MLE_theta2_linx_after_cuts"].SetLineColor(ROOT.kRed)
        histos["h_MLE_theta2_linx_after_cuts"].Draw("hist same")
        ROOT.gPad.RedrawAxis()
        cnv.Update()
        cnv.SaveAs(f"{foupdfname}")
        del cnv
        print("---------------19.5")




    cnv = det_canvas("cnv_dipole_window",3,2,1500,1000)
    for idet,det in enumerate(cfg["detectors"]):
        cnv.cd(det_pad(idet,det))
        ROOT.gPad.SetTicks(1,1)
        histos[f"h_residual_zeroshrcls_xy_{det}"].Draw("colz")
        ROOT.gPad.RedrawAxis()
    cnv.Update()
    cnv.SaveAs(f"{foupdfname}")
    del cnv
    print("---------------20")

    cnv = det_canvas("cnv_dipole_window",5,1,2500,500)
    for idet,det in enumerate(cfg["detectors"]):
        cnv.cd(det_pad(idet,det))
        ROOT.gPad.SetTicks(1,1)
        histos[f"h_residual_zeroshrcls_xy_{det}"].Draw("colz")
        ROOT.gPad.RedrawAxis()
    cnv.Update()
    cnv.SaveAs(f"{foupdfname}")
    del cnv
    print("---------------21")

    cnv = det_canvas("cnv_dipole_window",3,2,1500,1000)
    for idet,det in enumerate(cfg["detectors"]):
        cnv.cd(det_pad(idet,det))
        ROOT.gPad.SetTicks(1,1)
        histos[f"h_residual_zeroshrcls_xy_mid_{det}"].Draw("colz")
        ROOT.gPad.RedrawAxis()
    cnv.Update()
    cnv.SaveAs(f"{foupdfname}")
    del cnv
    print("---------------22")

    cnv = det_canvas("cnv_dipole_window",5,1,2500,500)
    for idet,det in enumerate(cfg["detectors"]):
        cnv.cd(det_pad(idet,det))
        ROOT.gPad.SetTicks(1,1)
        histos[f"h_residual_zeroshrcls_xy_mid_{det}"].Draw("colz")
        ROOT.gPad.RedrawAxis()
    cnv.Update()
    cnv.SaveAs(f"{foupdfname}")
    del cnv

    ### residual vs position, before and after the track selection
    for stage,slab in (("alowshrcls","all good tracks"),("zeroshrcls","after selection")):
        for res,pos in (("dx","y"),("dy","x"),("dx","x"),("dy","y")):
            cnv = det_canvas("cnv_resvspos",5,1,2500,500)
            for idet,det in enumerate(cfg["detectors"]):
                cnv.cd(det_pad(idet,det))
                ROOT.gPad.SetTicks(1,1)
                h = histos[f"h_{res}_vs_{pos}_{stage}_{det}"]
                h.SetTitle(f"{det}  {res} vs {pos}  ({slab})")
                h.Draw("colz")
                ### the profile makes a slope or an offset visible on top of the scatter
                pr = h.ProfileX(f"pr_{res}_{pos}_{stage}_{det}"); pr.SetLineColor(ROOT.kRed); pr.SetMarkerColor(ROOT.kRed); pr.Draw("same")
                ROOT.SetOwnership(pr,False)
                ROOT.gPad.RedrawAxis()
            cnv.Update()
            cnv.SaveAs(f"{foupdfname}")
            del cnv
    ### pages 30-37: residual vs the track slope, before and after the track selection. a plane's dz shows as
    ### a slope of dx vs m_x and dy vs m_y (profile slope ~ -dz)
    for stage,slab in (("alowshrcls","all good tracks"),("zeroshrcls","after selection")):
        for res,sl in (("dx","mx"),("dy","my"),("dx","my"),("dy","mx")):
            cnv = det_canvas("cnv_resvsslope",5,1,2500,500)
            for idet,det in enumerate(cfg["detectors"]):
                cnv.cd(det_pad(idet,det))
                ROOT.gPad.SetTicks(1,1)
                h = histos[f"h_{res}_vs_{sl}_{stage}_{det}"]
                h.SetTitle(f"{det}  {res} vs {sl}  ({slab})")
                h.Draw("colz")
                pr = h.ProfileX(f"pr_{res}_{sl}_{stage}_{det}"); pr.SetLineColor(ROOT.kRed); pr.SetMarkerColor(ROOT.kRed); pr.Draw("same")
                ROOT.SetOwnership(pr,False)
                ### least-squares line from the histogram moments (not a profile fit, see utils.th2_lsq_slope):
                ### its slope [um per unit track slope] is ~ -dz
                b,e,xm,ym = th2_lsq_slope(h)
                if(b is not None):
                    xa,xb = h.GetXaxis().GetXmin(),h.GetXaxis().GetXmax()
                    ln = ROOT.TLine(xa,ym+b*(xa-xm),xb,ym+b*(xb-xm)); ln.SetLineColor(ROOT.kBlue); ln.SetLineWidth(2); ln.Draw(); ROOT.SetOwnership(ln,False)
                    lt = ROOT.TLatex(); lt.SetNDC(); lt.SetTextSize(0.05); lt.SetTextColor(ROOT.kBlue)
                    lt.DrawLatex(0.17,0.85,f"slope {1e3*b:+.1f}#pm{1e3*e:.1f} #mum"); ROOT.SetOwnership(lt,False)
                ROOT.gPad.RedrawAxis()
            cnv.Update()
            cnv.SaveAs(f"{foupdfname}")
            del cnv
    print("---------------23")


    cnv = det_canvas("cnv_dipole_window",3,2,1500,1000)
    for idet,det in enumerate(cfg["detectors"]):
        cnv.cd(det_pad(idet,det))
        ROOT.gPad.SetTicks(1,1)
        #
        histos[f"h_residual_zeroshrcls_x_sml_{det}"].SetMinimum(0)
        histos[f"h_residual_zeroshrcls_x_sml_{det}"].SetMarkerStyle(24)
        histos[f"h_residual_zeroshrcls_x_sml_{det}"].SetMarkerColor(ROOT.kRed)
        histos[f"h_residual_zeroshrcls_x_sml_{det}"].SetLineColor(ROOT.kRed)
        histos[f"h_residual_zeroshrcls_x_sml_{det}"].Draw("e1p")
        xmin = histos[f"h_residual_zeroshrcls_x_sml_{det}"].GetXaxis().GetXmin()
        xmax = histos[f"h_residual_zeroshrcls_x_sml_{det}"].GetXaxis().GetXmax()
        mm2um = 1e3
        func = fit1(histos[f"h_residual_zeroshrcls_x_sml_{det}"],ROOT.kRed,xmin,xmax)
        s = ROOT.TLatex()
        s.SetNDC(1)
        s.SetTextAlign(13)
        s.SetTextColor(ROOT.kBlack)
        s.SetTextFont(22)
        s.SetTextSize(0.045)
        s.DrawLatex(0.17,0.85,ROOT.Form("Mean: %.2f #mum" % (mm2um*func.GetParameter(1))))
        s.DrawLatex(0.17,0.78,ROOT.Form("Sigma: %.2f #mum" % (mm2um*func.GetParameter(2))))
        if(func.GetNDF()>0): s.DrawLatex(0.2,0.71,ROOT.Form("#chi^{2}/N_{DOF}: %.2f" % (func.GetChisquare()/func.GetNDF())))
        #
        ROOT.gPad.RedrawAxis()
    cnv.Update()
    cnv.SaveAs(f"{foupdfname}")
    del cnv
    print("---------------24")


    cnv = det_canvas("cnv_dipole_window",5,1,2500,500)
    for idet,det in enumerate(cfg["detectors"]):
        cnv.cd(det_pad(idet,det))
        ROOT.gPad.SetTicks(1,1)
        #
        histos[f"h_residual_zeroshrcls_x_sml_{det}"].SetMinimum(0)
        histos[f"h_residual_zeroshrcls_x_sml_{det}"].SetMarkerStyle(24)
        histos[f"h_residual_zeroshrcls_x_sml_{det}"].SetMarkerColor(ROOT.kRed)
        histos[f"h_residual_zeroshrcls_x_sml_{det}"].SetLineColor(ROOT.kRed)
        histos[f"h_residual_zeroshrcls_x_sml_{det}"].Draw("e1p")
        xmin = histos[f"h_residual_zeroshrcls_x_sml_{det}"].GetXaxis().GetXmin()
        xmax = histos[f"h_residual_zeroshrcls_x_sml_{det}"].GetXaxis().GetXmax()
        mm2um = 1e3
        func = fit1(histos[f"h_residual_zeroshrcls_x_sml_{det}"],ROOT.kRed,xmin,xmax)
        s = ROOT.TLatex()
        s.SetNDC(1)
        s.SetTextAlign(13)
        s.SetTextColor(ROOT.kBlack)
        s.SetTextFont(22)
        s.SetTextSize(0.045)
        s.DrawLatex(0.17,0.85,ROOT.Form("Mean: %.2f #mum" % (mm2um*func.GetParameter(1))))
        s.DrawLatex(0.17,0.78,ROOT.Form("Sigma: %.2f #mum" % (mm2um*func.GetParameter(2))))
        if(func.GetNDF()>0): s.DrawLatex(0.2,0.71,ROOT.Form("#chi^{2}/N_{DOF}: %.2f" % (func.GetChisquare()/func.GetNDF())))
        #
        ROOT.gPad.RedrawAxis()
    cnv.Update()
    cnv.SaveAs(f"{foupdfname}")
    del cnv
    print("---------------25")


    cnv = det_canvas("cnv_dipole_window",3,2,1500,1000)
    for idet,det in enumerate(cfg["detectors"]):
        cnv.cd(det_pad(idet,det))
        ROOT.gPad.SetTicks(1,1)
        #
        histos[f"h_residual_alowshrcls_x_mid_{det}"].SetMinimum(0)
        histos[f"h_residual_zeroshrcls_x_mid_{det}"].SetMinimum(0)
        hbmax = histos[f"h_residual_alowshrcls_x_mid_{det}"].GetMaximum()
        hamax = histos[f"h_residual_zeroshrcls_x_mid_{det}"].GetMaximum()
        hmax = hbmax if(hbmax>hamax) else hamax
        hmax *= 1.2
        histos[f"h_residual_alowshrcls_x_mid_{det}"].SetMaximum(hmax)
        histos[f"h_residual_zeroshrcls_x_mid_{det}"].SetMaximum(hmax)

        histos[f"h_residual_alowshrcls_x_mid_{det}"].SetMarkerStyle(20)
        histos[f"h_residual_alowshrcls_x_mid_{det}"].SetMarkerColor(ROOT.kBlack)
        histos[f"h_residual_alowshrcls_x_mid_{det}"].SetLineColor(ROOT.kBlack)
        histos[f"h_residual_alowshrcls_x_mid_{det}"].Draw("ep")

        histos[f"h_residual_zeroshrcls_x_mid_{det}"].SetMarkerStyle(24)
        histos[f"h_residual_zeroshrcls_x_mid_{det}"].SetMarkerColor(ROOT.kRed)
        histos[f"h_residual_zeroshrcls_x_mid_{det}"].SetLineColor(ROOT.kRed)
        histos[f"h_residual_zeroshrcls_x_mid_{det}"].Draw("ep same")

        ROOT.gPad.RedrawAxis()
    cnv.Update()
    cnv.SaveAs(f"{foupdfname}")
    del cnv
    print("---------------26")


    cnv = det_canvas("cnv_dipole_window",3,2,1500,1000)
    for idet,det in enumerate(cfg["detectors"]):
        cnv.cd(det_pad(idet,det))
        ROOT.gPad.SetTicks(1,1)

        histos[f"h_residual_alowshrcls_x_ful_{det}"].SetMinimum(0)
        histos[f"h_residual_zeroshrcls_x_ful_{det}"].SetMinimum(0)
        hbmax = histos[f"h_residual_alowshrcls_x_ful_{det}"].GetMaximum()
        hamax = histos[f"h_residual_zeroshrcls_x_ful_{det}"].GetMaximum()
        hmax = hbmax if(hbmax>hamax) else hamax
        hmax *= 1.2
        histos[f"h_residual_alowshrcls_x_ful_{det}"].SetMaximum(hmax)
        histos[f"h_residual_zeroshrcls_x_ful_{det}"].SetMaximum(hmax)

        histos[f"h_residual_alowshrcls_x_ful_{det}"].SetMarkerStyle(20)
        histos[f"h_residual_alowshrcls_x_ful_{det}"].SetMarkerColor(ROOT.kBlack)
        histos[f"h_residual_alowshrcls_x_ful_{det}"].SetLineColor(ROOT.kBlack)
        histos[f"h_residual_alowshrcls_x_ful_{det}"].Draw("ep")

        histos[f"h_residual_zeroshrcls_x_ful_{det}"].SetMarkerStyle(24)
        histos[f"h_residual_zeroshrcls_x_ful_{det}"].SetMarkerColor(ROOT.kRed)
        histos[f"h_residual_zeroshrcls_x_ful_{det}"].SetLineColor(ROOT.kRed)
        histos[f"h_residual_zeroshrcls_x_ful_{det}"].Draw("ep same")

        ROOT.gPad.RedrawAxis()
    cnv.Update()
    cnv.SaveAs(f"{foupdfname}")
    del cnv
    print("---------------27")


    cnv = det_canvas("cnv_dipole_window",3,2,1500,1000)
    for idet,det in enumerate(cfg["detectors"]):
        cnv.cd(det_pad(idet,det))
        ROOT.gPad.SetTicks(1,1)

        histos[f"h_residual_zeroshrcls_y_sml_{det}"].SetMinimum(0)
        histos[f"h_residual_zeroshrcls_y_sml_{det}"].SetMarkerStyle(24)
        histos[f"h_residual_zeroshrcls_y_sml_{det}"].SetMarkerColor(ROOT.kRed)
        histos[f"h_residual_zeroshrcls_y_sml_{det}"].SetLineColor(ROOT.kRed)
        histos[f"h_residual_zeroshrcls_y_sml_{det}"].Draw("e1p")
        xmin = histos[f"h_residual_zeroshrcls_y_sml_{det}"].GetXaxis().GetXmin()
        xmax = histos[f"h_residual_zeroshrcls_y_sml_{det}"].GetXaxis().GetXmax()
        mm2um = 1e3
        func = fit1(histos[f"h_residual_zeroshrcls_y_sml_{det}"],ROOT.kRed,xmin,xmax)
        s = ROOT.TLatex()
        s.SetNDC(1)
        s.SetTextAlign(13)
        s.SetTextColor(ROOT.kBlack)
        s.SetTextFont(22)
        s.SetTextSize(0.045)
        s.DrawLatex(0.17,0.85,ROOT.Form("Mean: %.2f #mum" % (mm2um*func.GetParameter(1))))
        s.DrawLatex(0.17,0.78,ROOT.Form("Sigma: %.2f #mum" % (mm2um*func.GetParameter(2))))
        if(func.GetNDF()>0): s.DrawLatex(0.2,0.71,ROOT.Form("#chi^{2}/N_{DOF}: %.2f" % (func.GetChisquare()/func.GetNDF())))

        ROOT.gPad.RedrawAxis()
    cnv.Update()
    cnv.SaveAs(f"{foupdfname}")
    del cnv
    print("---------------28")


    cnv = det_canvas("cnv_dipole_window",5,1,2500,500)
    for idet,det in enumerate(cfg["detectors"]):
        cnv.cd(det_pad(idet,det))
        ROOT.gPad.SetTicks(1,1)

        histos[f"h_residual_zeroshrcls_y_sml_{det}"].SetMinimum(0)
        histos[f"h_residual_zeroshrcls_y_sml_{det}"].SetMarkerStyle(24)
        histos[f"h_residual_zeroshrcls_y_sml_{det}"].SetMarkerColor(ROOT.kRed)
        histos[f"h_residual_zeroshrcls_y_sml_{det}"].SetLineColor(ROOT.kRed)
        histos[f"h_residual_zeroshrcls_y_sml_{det}"].Draw("e1p")
        xmin = histos[f"h_residual_zeroshrcls_y_sml_{det}"].GetXaxis().GetXmin()
        xmax = histos[f"h_residual_zeroshrcls_y_sml_{det}"].GetXaxis().GetXmax()
        mm2um = 1e3
        func = fit1(histos[f"h_residual_zeroshrcls_y_sml_{det}"],ROOT.kRed,xmin,xmax)
        s = ROOT.TLatex()
        s.SetNDC(1)
        s.SetTextAlign(13)
        s.SetTextColor(ROOT.kBlack)
        s.SetTextFont(22)
        s.SetTextSize(0.045)
        s.DrawLatex(0.17,0.85,ROOT.Form("Mean: %.2f #mum" % (mm2um*func.GetParameter(1))))
        s.DrawLatex(0.17,0.78,ROOT.Form("Sigma: %.2f #mum" % (mm2um*func.GetParameter(2))))
        if(func.GetNDF()>0): s.DrawLatex(0.2,0.71,ROOT.Form("#chi^{2}/N_{DOF}: %.2f" % (func.GetChisquare()/func.GetNDF())))

        ROOT.gPad.RedrawAxis()
    cnv.Update()
    cnv.SaveAs(f"{foupdfname}")
    del cnv
    print("---------------29")


    cnv = det_canvas("cnv_dipole_window",3,2,1500,1000)
    for idet,det in enumerate(cfg["detectors"]):
        cnv.cd(det_pad(idet,det))
        ROOT.gPad.SetTicks(1,1)

        histos[f"h_residual_alowshrcls_y_mid_{det}"].SetMinimum(0)
        histos[f"h_residual_zeroshrcls_y_mid_{det}"].SetMinimum(0)
        hbmax = histos[f"h_residual_alowshrcls_y_mid_{det}"].GetMaximum()
        hamax = histos[f"h_residual_zeroshrcls_y_mid_{det}"].GetMaximum()
        hmax = hbmax if(hbmax>hamax) else hamax
        hmax *= 1.2
        histos[f"h_residual_alowshrcls_y_mid_{det}"].SetMaximum(hmax)
        histos[f"h_residual_zeroshrcls_y_mid_{det}"].SetMaximum(hmax)

        histos[f"h_residual_alowshrcls_y_mid_{det}"].SetMarkerStyle(20)
        histos[f"h_residual_alowshrcls_y_mid_{det}"].SetMarkerColor(ROOT.kBlack)
        histos[f"h_residual_alowshrcls_y_mid_{det}"].SetLineColor(ROOT.kBlack)
        histos[f"h_residual_alowshrcls_y_mid_{det}"].Draw("ep")

        histos[f"h_residual_zeroshrcls_y_mid_{det}"].SetMarkerStyle(24)
        histos[f"h_residual_zeroshrcls_y_mid_{det}"].SetMarkerColor(ROOT.kRed)
        histos[f"h_residual_zeroshrcls_y_mid_{det}"].SetLineColor(ROOT.kRed)
        histos[f"h_residual_zeroshrcls_y_mid_{det}"].Draw("ep same")

        ROOT.gPad.RedrawAxis()
    cnv.Update()
    cnv.SaveAs(f"{foupdfname}")
    del cnv
    print("---------------30")


    cnv = det_canvas("cnv_dipole_window",3,2,1500,1000)
    for idet,det in enumerate(cfg["detectors"]):
        cnv.cd(det_pad(idet,det))
        ROOT.gPad.SetTicks(1,1)

        histos[f"h_residual_alowshrcls_y_ful_{det}"].SetMinimum(0)
        histos[f"h_residual_zeroshrcls_y_ful_{det}"].SetMinimum(0)
        hbmax = histos[f"h_residual_alowshrcls_y_ful_{det}"].GetMaximum()
        hamax = histos[f"h_residual_zeroshrcls_y_ful_{det}"].GetMaximum()
        hmax = hbmax if(hbmax>hamax) else hamax
        hmax *= 1.2
        histos[f"h_residual_alowshrcls_y_ful_{det}"].SetMaximum(hmax)
        histos[f"h_residual_zeroshrcls_y_ful_{det}"].SetMaximum(hmax)

        histos[f"h_residual_alowshrcls_y_ful_{det}"].SetMarkerStyle(20)
        histos[f"h_residual_alowshrcls_y_ful_{det}"].SetMarkerColor(ROOT.kBlack)
        histos[f"h_residual_alowshrcls_y_ful_{det}"].SetLineColor(ROOT.kBlack)
        histos[f"h_residual_alowshrcls_y_ful_{det}"].Draw("ep")

        histos[f"h_residual_zeroshrcls_y_ful_{det}"].SetMarkerStyle(24)
        histos[f"h_residual_zeroshrcls_y_ful_{det}"].SetMarkerColor(ROOT.kRed)
        histos[f"h_residual_zeroshrcls_y_ful_{det}"].SetLineColor(ROOT.kRed)
        histos[f"h_residual_zeroshrcls_y_ful_{det}"].Draw("ep same")

        ROOT.gPad.RedrawAxis()
    cnv.Update()
    cnv.SaveAs(f"{foupdfname}")
    del cnv
    print("---------------31")


    cnv = det_canvas("cnv_dipole_window",3,2,1500,1000)
    for idet,det in enumerate(cfg["detectors"]):
        cnv.cd(det_pad(idet,det))
        ROOT.gPad.SetTicks(1,1)

        histos[f"h_response_zeroshrcls_x_sml_{det}"].SetMinimum(0)
        histos[f"h_response_zeroshrcls_x_sml_{det}"].SetMarkerStyle(24)
        histos[f"h_response_zeroshrcls_x_sml_{det}"].SetMarkerColor(ROOT.kRed)
        histos[f"h_response_zeroshrcls_x_sml_{det}"].SetLineColor(ROOT.kRed)
        histos[f"h_response_zeroshrcls_x_sml_{det}"].Draw("e1p")

        xmin = histos[f"h_response_zeroshrcls_x_sml_{det}"].GetXaxis().GetXmin()
        xmax = histos[f"h_response_zeroshrcls_x_sml_{det}"].GetXaxis().GetXmax()
        func = fit1(histos[f"h_response_zeroshrcls_x_sml_{det}"],ROOT.kRed,xmin,xmax)
        s = ROOT.TLatex()
        s.SetNDC(1)
        s.SetTextAlign(13)
        s.SetTextColor(ROOT.kBlack)
        s.SetTextFont(22)
        s.SetTextSize(0.045)
        s.DrawLatex(0.17,0.85,ROOT.Form("Mean: %.2f" % (func.GetParameter(1))))
        s.DrawLatex(0.17,0.78,ROOT.Form("Sigma: %.2f" % (func.GetParameter(2))))
        if(func.GetNDF()>0): s.DrawLatex(0.2,0.71,ROOT.Form("#chi^{2}/N_{DOF}: %.2f" % (func.GetChisquare()/func.GetNDF())))

        ROOT.gPad.RedrawAxis()
    cnv.Update()
    cnv.SaveAs(f"{foupdfname}")
    del cnv
    print("---------------32")


    cnv = det_canvas("cnv_dipole_window",5,1,2500,500)
    for idet,det in enumerate(cfg["detectors"]):
        cnv.cd(det_pad(idet,det))
        ROOT.gPad.SetTicks(1,1)

        histos[f"h_response_zeroshrcls_x_sml_{det}"].SetMinimum(0)
        histos[f"h_response_zeroshrcls_x_sml_{det}"].SetMarkerStyle(24)
        histos[f"h_response_zeroshrcls_x_sml_{det}"].SetMarkerColor(ROOT.kRed)
        histos[f"h_response_zeroshrcls_x_sml_{det}"].SetLineColor(ROOT.kRed)
        histos[f"h_response_zeroshrcls_x_sml_{det}"].Draw("e1p")

        xmin = histos[f"h_response_zeroshrcls_x_sml_{det}"].GetXaxis().GetXmin()
        xmax = histos[f"h_response_zeroshrcls_x_sml_{det}"].GetXaxis().GetXmax()
        func = fit1(histos[f"h_response_zeroshrcls_x_sml_{det}"],ROOT.kRed,xmin,xmax)
        s = ROOT.TLatex()
        s.SetNDC(1)
        s.SetTextAlign(13)
        s.SetTextColor(ROOT.kBlack)
        s.SetTextFont(22)
        s.SetTextSize(0.045)
        s.DrawLatex(0.17,0.85,ROOT.Form("Mean: %.2f" % (func.GetParameter(1))))
        s.DrawLatex(0.17,0.78,ROOT.Form("Sigma: %.2f" % (func.GetParameter(2))))
        if(func.GetNDF()>0): s.DrawLatex(0.2,0.71,ROOT.Form("#chi^{2}/N_{DOF}: %.2f" % (func.GetChisquare()/func.GetNDF())))

        ROOT.gPad.RedrawAxis()
    cnv.Update()
    cnv.SaveAs(f"{foupdfname}")
    del cnv
    print("---------------33")


    cnv = det_canvas("cnv_dipole_window",3,2,1500,1000)
    for idet,det in enumerate(cfg["detectors"]):
        cnv.cd(det_pad(idet,det))
        ROOT.gPad.SetTicks(1,1)

        histos[f"h_response_alowshrcls_x_ful_{det}"].SetMinimum(0)
        histos[f"h_response_zeroshrcls_x_ful_{det}"].SetMinimum(0)
        hbmax = histos[f"h_response_alowshrcls_x_ful_{det}"].GetMaximum()
        hamax = histos[f"h_response_zeroshrcls_x_ful_{det}"].GetMaximum()
        hmax = hbmax if(hbmax>hamax) else hamax
        hmax *= 1.2
        histos[f"h_response_alowshrcls_x_ful_{det}"].SetMaximum(hmax)
        histos[f"h_response_zeroshrcls_x_ful_{det}"].SetMaximum(hmax)

        histos[f"h_response_alowshrcls_x_ful_{det}"].SetMarkerStyle(20)
        histos[f"h_response_alowshrcls_x_ful_{det}"].SetMarkerColor(ROOT.kBlack)
        histos[f"h_response_alowshrcls_x_ful_{det}"].SetLineColor(ROOT.kBlack)
        histos[f"h_response_alowshrcls_x_ful_{det}"].Draw("ep")

        histos[f"h_response_zeroshrcls_x_ful_{det}"].SetMarkerStyle(24)
        histos[f"h_response_zeroshrcls_x_ful_{det}"].SetMarkerColor(ROOT.kRed)
        histos[f"h_response_zeroshrcls_x_ful_{det}"].SetLineColor(ROOT.kRed)
        histos[f"h_response_zeroshrcls_x_ful_{det}"].Draw("ep same")

        ROOT.gPad.RedrawAxis()
    cnv.Update()
    cnv.SaveAs(f"{foupdfname}")
    del cnv
    print("---------------34")


    cnv = det_canvas("cnv_dipole_window",3,2,1500,1000)
    for idet,det in enumerate(cfg["detectors"]):
        cnv.cd(det_pad(idet,det))
        ROOT.gPad.SetTicks(1,1)

        histos[f"h_response_zeroshrcls_y_sml_{det}"].SetMinimum(0)
        histos[f"h_response_zeroshrcls_y_sml_{det}"].SetMarkerStyle(24)
        histos[f"h_response_zeroshrcls_y_sml_{det}"].SetMarkerColor(ROOT.kRed)
        histos[f"h_response_zeroshrcls_y_sml_{det}"].SetLineColor(ROOT.kRed)
        histos[f"h_response_zeroshrcls_y_sml_{det}"].Draw("e1p")

        xmin = histos[f"h_response_zeroshrcls_y_sml_{det}"].GetXaxis().GetXmin()
        xmax = histos[f"h_response_zeroshrcls_y_sml_{det}"].GetXaxis().GetXmax()
        func = fit1(histos[f"h_response_zeroshrcls_y_sml_{det}"],ROOT.kRed,xmin,xmax)
        s = ROOT.TLatex()
        s.SetNDC(1)
        s.SetTextAlign(13)
        s.SetTextColor(ROOT.kBlack)
        s.SetTextFont(22)
        s.SetTextSize(0.045)
        s.DrawLatex(0.17,0.85,ROOT.Form("Mean: %.2f" % (func.GetParameter(1))))
        s.DrawLatex(0.17,0.78,ROOT.Form("Sigma: %.2f" % (func.GetParameter(2))))
        if(func.GetNDF()>0): s.DrawLatex(0.2,0.71,ROOT.Form("#chi^{2}/N_{DOF}: %.2f" % (func.GetChisquare()/func.GetNDF())))

        ROOT.gPad.RedrawAxis()
    cnv.Update()
    cnv.SaveAs(f"{foupdfname}")
    del cnv
    print("---------------35")


    cnv = det_canvas("cnv_dipole_window",5,1,2500,500)
    for idet,det in enumerate(cfg["detectors"]):
        cnv.cd(det_pad(idet,det))
        ROOT.gPad.SetTicks(1,1)

        histos[f"h_response_zeroshrcls_y_sml_{det}"].SetMinimum(0)
        histos[f"h_response_zeroshrcls_y_sml_{det}"].SetMarkerStyle(24)
        histos[f"h_response_zeroshrcls_y_sml_{det}"].SetMarkerColor(ROOT.kRed)
        histos[f"h_response_zeroshrcls_y_sml_{det}"].SetLineColor(ROOT.kRed)
        histos[f"h_response_zeroshrcls_y_sml_{det}"].Draw("e1p")

        xmin = histos[f"h_response_zeroshrcls_y_sml_{det}"].GetXaxis().GetXmin()
        xmax = histos[f"h_response_zeroshrcls_y_sml_{det}"].GetXaxis().GetXmax()
        func = fit1(histos[f"h_response_zeroshrcls_y_sml_{det}"],ROOT.kRed,xmin,xmax)
        s = ROOT.TLatex()
        s.SetNDC(1)
        s.SetTextAlign(13)
        s.SetTextColor(ROOT.kBlack)
        s.SetTextFont(22)
        s.SetTextSize(0.045)
        s.DrawLatex(0.17,0.85,ROOT.Form("Mean: %.2f" % (func.GetParameter(1))))
        s.DrawLatex(0.17,0.78,ROOT.Form("Sigma: %.2f" % (func.GetParameter(2))))
        if(func.GetNDF()>0): s.DrawLatex(0.2,0.71,ROOT.Form("#chi^{2}/N_{DOF}: %.2f" % (func.GetChisquare()/func.GetNDF())))

        ROOT.gPad.RedrawAxis()
    cnv.Update()
    cnv.SaveAs(f"{foupdfname}")
    del cnv
    print("---------------36")


    cnv = det_canvas("cnv_dipole_window",3,2,1500,1000)
    for idet,det in enumerate(cfg["detectors"]):
        cnv.cd(det_pad(idet,det))
        ROOT.gPad.SetTicks(1,1)

        histos[f"h_response_alowshrcls_y_ful_{det}"].SetMinimum(0)
        histos[f"h_response_zeroshrcls_y_ful_{det}"].SetMinimum(0)
        hbmax = histos[f"h_response_alowshrcls_y_ful_{det}"].GetMaximum()
        hamax = histos[f"h_response_zeroshrcls_y_ful_{det}"].GetMaximum()
        hmax = hbmax if(hbmax>hamax) else hamax
        hmax *= 1.2
        histos[f"h_response_alowshrcls_y_ful_{det}"].SetMaximum(hmax)
        histos[f"h_response_zeroshrcls_y_ful_{det}"].SetMaximum(hmax)

        histos[f"h_response_alowshrcls_y_ful_{det}"].SetMarkerStyle(20)
        histos[f"h_response_alowshrcls_y_ful_{det}"].SetMarkerColor(ROOT.kBlack)
        histos[f"h_response_alowshrcls_y_ful_{det}"].SetLineColor(ROOT.kBlack)
        histos[f"h_response_alowshrcls_y_ful_{det}"].Draw("ep")

        histos[f"h_response_zeroshrcls_y_ful_{det}"].SetMarkerStyle(24)
        histos[f"h_response_zeroshrcls_y_ful_{det}"].SetMarkerColor(ROOT.kRed)
        histos[f"h_response_zeroshrcls_y_ful_{det}"].SetLineColor(ROOT.kRed)
        histos[f"h_response_zeroshrcls_y_ful_{det}"].Draw("ep same")

        ROOT.gPad.RedrawAxis()
    cnv.Update()
    cnv.SaveAs(f"{foupdfname}")
    del cnv
    print("---------------37")



    thetamin_x = cfg["seed_thetax_range_mid"][0]
    thetamax_x = cfg["seed_thetax_range_mid"][1]
    thetamin_y = cfg["seed_thetay_range_mid"][0]
    thetamax_y = cfg["seed_thetay_range_mid"][1]
    rhomin_x = cfg["seed_rhox_range_mid"][0]
    rhomax_x = cfg["seed_rhox_range_mid"][1]
    rhomin_y = cfg["seed_rhoy_range_mid"][0]
    rhomax_y = cfg["seed_rhoy_range_mid"][1]

    trxwin = ROOT.TPolyLine()
    trxwin.SetNextPoint(thetamin_x,rhomin_x)
    trxwin.SetNextPoint(thetamin_x,rhomax_x)
    trxwin.SetNextPoint(thetamax_x,rhomax_x)
    trxwin.SetNextPoint(thetamax_x,rhomin_x)
    trxwin.SetNextPoint(thetamin_x,rhomin_x)
    trxwin.SetLineColor(ROOT.kBlue)
    trxwin.SetLineWidth(1)

    trywin = ROOT.TPolyLine()
    trywin.SetNextPoint(thetamin_y,rhomin_y)
    trywin.SetNextPoint(thetamin_y,rhomax_y)
    trywin.SetNextPoint(thetamax_y,rhomax_y)
    trywin.SetNextPoint(thetamax_y,rhomin_y)
    trywin.SetNextPoint(thetamin_y,rhomin_y)
    trywin.SetLineColor(ROOT.kBlue)
    trywin.SetLineWidth(1)

    cnv = ROOT.TCanvas("cnv_dipole_window","",1000,1000)
    cnv.Divide(2,2)
    cnv.cd(1)
    ROOT.gPad.SetLogz()
    ROOT.gPad.SetTicks(1,1)
    histos["hWaves_zx"].Draw("colz")
    trxwin.Draw()
    ROOT.gPad.RedrawAxis()
    cnv.cd(2)
    ROOT.gPad.SetLogz()
    ROOT.gPad.SetTicks(1,1)
    histos["hWaves_zy"].Draw("colz")
    trywin.Draw()
    ROOT.gPad.RedrawAxis()
    cnv.cd(3)
    ROOT.gPad.SetLogz()
    ROOT.gPad.SetTicks(1,1)
    histos["hWaves_zx_intersections"].Draw("colz")
    trxwin.Draw()
    ROOT.gPad.RedrawAxis()
    cnv.cd(4)
    ROOT.gPad.SetLogz()
    ROOT.gPad.SetTicks(1,1)
    histos["hWaves_zy_intersections"].Draw("colz")
    trywin.Draw()
    ROOT.gPad.RedrawAxis()
    cnv.Update()
    cnv.SaveAs(f"{foupdfname}")
    del cnv
    print("---------------38")




    leg = ROOT.TLegend(0.2,0.7,0.55,0.8)
    leg.SetFillStyle(4000) # will be transparent
    leg.SetFillColor(0)
    leg.SetTextFont(42)
    leg.SetTextSize(0.037)
    leg.SetBorderSize(0)
    cnv = det_canvas("cnv_dipole_window",3,2,1500,1000)
    for idet,det in enumerate(cfg["detectors"]):
        cnv.cd(det_pad(idet,det))
        ROOT.gPad.SetTicks(1,1)
        histos[f"h_tunnel_width_x_{det}"].SetMinimum(0)
        histos[f"h_tunnel_width_y_{det}"].SetMinimum(0)
        hbmax = histos[f"h_tunnel_width_x_{det}"].GetMaximum()
        hamax = histos[f"h_tunnel_width_y_{det}"].GetMaximum()
        hmax = hbmax if(hbmax>hamax) else hamax
        hmax *= 1.2
        histos[f"h_tunnel_width_x_{det}"].SetMaximum(hmax)
        histos[f"h_tunnel_width_y_{det}"].SetMaximum(hmax)
        histos[f"h_tunnel_width_x_{det}"].SetLineColor(ROOT.kBlack)
        histos[f"h_tunnel_width_x_{det}"].Draw("hist")
        histos[f"h_tunnel_width_y_{det}"].SetLineColor(ROOT.kRed)
        histos[f"h_tunnel_width_y_{det}"].Draw("hist same")
        if(idet==0):
            leg.AddEntry(histos[f"h_tunnel_width_x_{det}"],"k=x","l")
            leg.AddEntry(histos[f"h_tunnel_width_y_{det}"],"k=y","l")
        leg.Draw("same")

        ROOT.gPad.RedrawAxis()
    cnv.Update()
    cnv.SaveAs(f"{foupdfname})")
    del cnv
    print("---------------39")

    return grxz, gryz, grpz
