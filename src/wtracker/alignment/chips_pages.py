# WTracker - written by Noam Tal Hod (noam.hod@weizmann.ac.il)
"""The PDF pages of the chip alignment, <name>_aligment_scan_inputs_..._<sample>.pdf (port of the drawing part of
scripts/alignment_fitter_multirun.py). Drawn before the fit, from the selected tracks with the constants of the job."""
from ..io.rootenv import import_root
from ..analysis import hough_plots
from ..plotting import det_canvas, det_pad, draw_profile, draw_slope_fit
from .chips_fit import fit1


def no_fit_text(h):
    """The page text of a histogram whose Gaussian fit failed: how many of its entries are inside the axis."""
    return f"no fit: {h.Integral():.0f} of {h.GetEntries():.0f} entries inside the axis"

ROOT = import_root()


def draw_pages(a):
    cfg, histos, beam_line = a.cfg, a.histos, a.beam_line
    dipole, flange, window = a.shapes
    fpdfnameout = str(a.pdf_path)
    ### x-y in chips
    cnv = det_canvas(cfg,"cnv",5,1,1500,500)
    for idet,det in enumerate(cfg["detectors"]):
        cnv.cd(det_pad(cfg,idet,det))
        ROOT.gPad.SetTicks(1,1)
        histos[f"h_y_vs_x_{det}"].Draw("col")
        ROOT.gPad.RedrawAxis()
    cnv.Update()
    cnv.SaveAs(f"{fpdfnameout}(")
    del cnv

    ### x-y dipole etc: E320 beamline elements. ELI has no dipole, so it gets the wall plane instead
    if(beam_line and dipole is not None):
        cnv = ROOT.TCanvas("cnv","",1500,500)
        cnv.Divide(3,1)
        cnv.cd(1)
        ROOT.gPad.SetTicks(1,1)
        histos["hDipole"].Draw("col")
        dipole.Draw()
        ROOT.gPad.RedrawAxis()
        cnv.cd(2)
        ROOT.gPad.SetTicks(1,1)
        histos["hFlange"].Draw("col")
        flange.Draw()
        ROOT.gPad.RedrawAxis()
        cnv.cd(3)
        ROOT.gPad.SetTicks(1,1)
        histos["hWindow"].Draw("col")
        if(window is not None): window.Draw()
        ROOT.gPad.RedrawAxis()
        cnv.Update()
        cnv.SaveAs(f"{fpdfnameout}(")
        del cnv
    else:
        cnv = ROOT.TCanvas("cnv","",500,500)
        ROOT.gPad.SetTicks(1,1)
        ROOT.gPad.SetGridx()
        ROOT.gPad.SetGridy()
        histos["hD_ELI_wall"].Draw("colz")
        ROOT.gPad.RedrawAxis()
        cnv.Update()
        cnv.SaveAs(f"{fpdfnameout}(")
        del cnv

    ### track types: all tracks in the pickles (left) and the selected ones (right)
    cnv = ROOT.TCanvas("cnv","",1600,500)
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
    cnv.SaveAs(f"{fpdfnameout}(")
    del cnv

    ### right after the first three pages (the user, 25 Dec 2026): the multiplicities, the layer-pair intersections
    ### per track and the cluster sizes
    ### the multiplicities per event, from the runs' analysis histograms (combine and the inputs of `align chips`)
    if hasattr(a, "multiplicity_page"):
        a.multiplicity_page(fpdfnameout)
    ### the layer-pair intersections in the track's Hough cell (the analysis page of the same histogram)
    cnv = ROOT.TCanvas("cnv","",500,500)
    cnv.SetTicks(1,1)
    histos["h_nIntersectionsPerTrack"].Draw("hist")
    cnv.RedrawAxis()
    cnv.Update()
    cnv.SaveAs(f"{fpdfnameout}")
    del cnv
    cnv = det_canvas(cfg,"cnv",5,1,2500,500)
    for idet,det in enumerate(cfg["detectors"]):
        cnv.cd(det_pad(cfg,idet,det))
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
    cnv = det_canvas(cfg,"cnv",5,1,2500,500)
    for idet,det in enumerate(cfg["detectors"]):
        cnv.cd(det_pad(cfg,idet,det))
        ROOT.gPad.SetTicks(1,1)
        histos[f"h_residual_zeroshrcls_xy_{det}"].Draw("colz")
        ROOT.gPad.RedrawAxis()
    cnv.Update()
    cnv.SaveAs(f"{fpdfnameout}")
    del cnv
    cnv = det_canvas(cfg,"cnv",5,1,2500,500)
    for idet,det in enumerate(cfg["detectors"]):
        cnv.cd(det_pad(cfg,idet,det))
        ROOT.gPad.SetTicks(1,1)
        histos[f"h_residual_zeroshrcls_xy_mid_{det}"].Draw("colz")
        ROOT.gPad.RedrawAxis()
    cnv.Update()
    cnv.SaveAs(f"{fpdfnameout}")
    del cnv


    #######
    cnv = det_canvas(cfg,"cnv",5,1,1500,500)
    for idet,det in enumerate(cfg["detectors"]):
        cnv.cd(det_pad(cfg,idet,det))
        ROOT.gPad.SetTicks(1,1)
        histos[f"h_dx_vs_x_{det}"].Draw("col")
        draw_profile(histos[f"h_dx_vs_x_{det}"])
        ROOT.gPad.RedrawAxis()
    cnv.Update()
    cnv.SaveAs(f"{fpdfnameout}")
    del cnv
    cnv = det_canvas(cfg,"cnv",5,1,1500,500)
    for idet,det in enumerate(cfg["detectors"]):
        cnv.cd(det_pad(cfg,idet,det))
        ROOT.gPad.SetTicks(1,1)
        histos[f"h_dx_vs_x_zoom_{det}"].Draw("col")
        draw_profile(histos[f"h_dx_vs_x_zoom_{det}"])
        ROOT.gPad.RedrawAxis()
    cnv.Update()
    cnv.SaveAs(f"{fpdfnameout}")
    del cnv
    cnv = det_canvas(cfg,"cnv",5,1,1500,500)
    for idet,det in enumerate(cfg["detectors"]):
        cnv.cd(det_pad(cfg,idet,det))
        ROOT.gPad.SetTicks(1,1)
        histos[f"h_dx_vs_y_{det}"].Draw("col")
        draw_profile(histos[f"h_dx_vs_y_{det}"])
        ROOT.gPad.RedrawAxis()
    cnv.Update()
    cnv.SaveAs(f"{fpdfnameout}")
    del cnv

    cnv = det_canvas(cfg,"cnv",5,1,1500,500)
    for idet,det in enumerate(cfg["detectors"]):
        cnv.cd(det_pad(cfg,idet,det))
        ROOT.gPad.SetTicks(1,1)
        histos[f"h_dx_vs_y_zoom_{det}"].Draw("col")
        draw_profile(histos[f"h_dx_vs_y_zoom_{det}"])
        ROOT.gPad.RedrawAxis()
    cnv.Update()
    cnv.SaveAs(f"{fpdfnameout}")
    del cnv
    cnv = det_canvas(cfg,"cnv",5,1,1500,500)
    for idet,det in enumerate(cfg["detectors"]):
        cnv.cd(det_pad(cfg,idet,det))
        ROOT.gPad.SetTicks(1,1)
        histos[f"h_dy_vs_x_{det}"].Draw("col")
        draw_profile(histos[f"h_dy_vs_x_{det}"])
        ROOT.gPad.RedrawAxis()
    cnv.Update()
    cnv.SaveAs(f"{fpdfnameout}")
    del cnv
    cnv = det_canvas(cfg,"cnv",5,1,1500,500)
    for idet,det in enumerate(cfg["detectors"]):
        cnv.cd(det_pad(cfg,idet,det))
        ROOT.gPad.SetTicks(1,1)
        histos[f"h_dy_vs_x_zoom_{det}"].Draw("col")
        draw_profile(histos[f"h_dy_vs_x_zoom_{det}"])
        ROOT.gPad.RedrawAxis()
    cnv.Update()
    cnv.SaveAs(f"{fpdfnameout}")
    del cnv
    cnv = det_canvas(cfg,"cnv",5,1,1500,500)
    for idet,det in enumerate(cfg["detectors"]):
        cnv.cd(det_pad(cfg,idet,det))
        ROOT.gPad.SetTicks(1,1)
        histos[f"h_dy_vs_y_{det}"].Draw("col")
        draw_profile(histos[f"h_dy_vs_y_{det}"])
        ROOT.gPad.RedrawAxis()
    cnv.Update()
    cnv.SaveAs(f"{fpdfnameout}")
    del cnv
    cnv = det_canvas(cfg,"cnv",5,1,1500,500)
    for idet,det in enumerate(cfg["detectors"]):
        cnv.cd(det_pad(cfg,idet,det))
        ROOT.gPad.SetTicks(1,1)
        histos[f"h_dy_vs_y_zoom_{det}"].Draw("col")
        draw_profile(histos[f"h_dy_vs_y_zoom_{det}"])
        ROOT.gPad.RedrawAxis()
    cnv.Update()
    cnv.SaveAs(f"{fpdfnameout}")
    del cnv
    ### 8 pages: the residuals vs the track slopes, same layout. a plane's dz shows as a slope of
    ### dx vs m_x and dy vs m_y (profile slope ~ -dz), a tilt as a slope that changes across the chip
    for res,sl in (("dx","mx"),("dx","my"),("dy","mx"),("dy","my")):
        for zm in ("","_zoom"):
            cnv = det_canvas(cfg,"cnv",5,1,1500,500)
            for idet,det in enumerate(cfg["detectors"]):
                cnv.cd(det_pad(cfg,idet,det))
                ROOT.gPad.SetTicks(1,1)
                histos[f"h_{res}_vs_{sl}{zm}_{det}"].Draw("col")
                draw_profile(histos[f"h_{res}_vs_{sl}{zm}_{det}"])
                ### zoomed pages: straight line through the profile; its slope [um per unit track slope] is ~ -dz
                if(zm=="_zoom"): draw_slope_fit(histos[f"h_{res}_vs_{sl}{zm}_{det}"])
                ROOT.gPad.RedrawAxis()
            cnv.Update()
            cnv.SaveAs(f"{fpdfnameout}")
            del cnv
    #######
    cnv = ROOT.TCanvas("cnv","",500,500)
    cnv.SetTicks(1,1)
    histos["hChi2DoF"].Draw("hist")
    cnv.SetLogy()
    cnv.RedrawAxis()
    cnv.Update()
    cnv.SaveAs(f"{fpdfnameout}")
    del cnv
    cnv = ROOT.TCanvas("cnv","",500,500)
    cnv.SetTicks(1,1)
    histos["hChi2DoF_full"].Draw("hist")
    cnv.SetLogy()
    cnv.RedrawAxis()
    cnv.Update()
    cnv.SaveAs(f"{fpdfnameout}")
    del cnv
    cnv = ROOT.TCanvas("cnv","",500,500)
    cnv.SetTicks(1,1)
    histos["hChi2DoF_mid"].Draw("hist")
    cnv.SetLogy()
    cnv.RedrawAxis()
    cnv.Update()
    cnv.SaveAs(f"{fpdfnameout}")
    del cnv
    cnv = ROOT.TCanvas("cnv","",500,500)
    cnv.SetTicks(1,1)
    histos["hChi2DoF_small"].Draw("hist")
    cnv.RedrawAxis()
    cnv.Update()
    cnv.SaveAs(f"{fpdfnameout}")
    del cnv
    cnv = ROOT.TCanvas("cnv","",500,500)
    cnv.SetTicks(1,1)
    histos["hChi2DoF_zoom"].Draw("hist")
    cnv.RedrawAxis()
    cnv.Update()
    cnv.SaveAs(f"{fpdfnameout}")
    del cnv
    cnv = ROOT.TCanvas("cnv","",500,500)
    cnv.SetTicks(1,1)
    histos["hChi2DoF_tiny"].Draw("hist")
    cnv.RedrawAxis()
    cnv.Update()
    cnv.SaveAs(f"{fpdfnameout}")
    del cnv



    cnv = det_canvas(cfg,"cnv",5,1,2500,500)
    for idet,det in enumerate(cfg["detectors"]):
        cnv.cd(det_pad(cfg,idet,det))
        ROOT.gPad.SetTicks(1,1)
        histos[f"h_residual_x_ful_{det}"].Draw("col")
        ROOT.gPad.RedrawAxis()
    cnv.Update()
    cnv.SaveAs(f"{fpdfnameout}")
    del cnv
    cnv = det_canvas(cfg,"cnv",5,1,2500,500)
    for idet,det in enumerate(cfg["detectors"]):
        cnv.cd(det_pad(cfg,idet,det))
        ROOT.gPad.SetTicks(1,1)
        histos[f"h_residual_y_ful_{det}"].Draw("col")
        ROOT.gPad.RedrawAxis()
    cnv.Update()
    cnv.SaveAs(f"{fpdfnameout}")
    del cnv


    cnv = det_canvas(cfg,"cnv",5,1,2500,500)
    for idet,det in enumerate(cfg["detectors"]):
        cnv.cd(det_pad(cfg,idet,det))
        ROOT.gPad.SetTicks(1,1)
        histos[f"h_response_x_ful_{det}"].Draw("col")
        ROOT.gPad.RedrawAxis()
    cnv.Update()
    cnv.SaveAs(f"{fpdfnameout}")
    del cnv
    cnv = det_canvas(cfg,"cnv",5,1,2500,500)
    for idet,det in enumerate(cfg["detectors"]):
        cnv.cd(det_pad(cfg,idet,det))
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
    func,h_band_resx,fitok = fit1(histos["h_residual_x_ful_inc"],ROOT.kBlue,xmin,xmax)
    h_band_resx_src = histos["h_residual_x_ful_inc"]
    # h_band_resx.Draw("e4 same")
    # h.Draw("e1p same")
    # func.Draw("same")
    s = ROOT.TLatex()
    s.SetNDC(1)
    s.SetTextAlign(13)
    s.SetTextColor(ROOT.kBlack)
    s.SetTextFont(22)
    s.SetTextSize(0.06)
    if(fitok):
        s.DrawLatex(0.2,0.85,ROOT.Form("#mu = %.2f#pm%.2f #mum" % (mm2um*func.GetParameter(1),mm2um*func.GetParError(1))))
        s.DrawLatex(0.2,0.78,ROOT.Form("#sigma = %.2f#pm%.2f #mum" % (mm2um*func.GetParameter(2),mm2um*func.GetParError(2))))
    else:
        s.DrawLatex(0.2,0.85,no_fit_text(h_band_resx_src))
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
    func,h_band_resx,fitok = fit1(histos["h_residual_y_ful_inc"],ROOT.kBlue,xmin,xmax)
    h_band_resx_src = histos["h_residual_y_ful_inc"]
    # h_band_resx.Draw("e4 same")
    # h.Draw("e1p same")
    # func.Draw("same")
    s = ROOT.TLatex()
    s.SetNDC(1)
    s.SetTextAlign(13)
    s.SetTextColor(ROOT.kBlack)
    s.SetTextFont(22)
    s.SetTextSize(0.06)
    if(fitok):
        s.DrawLatex(0.2,0.85,ROOT.Form("#mu = %.2f#pm%.2f #mum" % (mm2um*func.GetParameter(1),mm2um*func.GetParError(1))))
        s.DrawLatex(0.2,0.78,ROOT.Form("#sigma = %.2f#pm%.2f #mum" % (mm2um*func.GetParameter(2),mm2um*func.GetParError(2))))
    else:
        s.DrawLatex(0.2,0.85,no_fit_text(h_band_resx_src))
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
    func,h_band_resx,fitok = fit1(histos["h_response_x_ful_inc"],ROOT.kBlue,xmin,xmax)
    h_band_resx_src = histos["h_response_x_ful_inc"]
    # h_band_resx.Draw("e4 same")
    # h.Draw("e1p same")
    # func.Draw("same")
    s = ROOT.TLatex()
    s.SetNDC(1)
    s.SetTextAlign(13)
    s.SetTextColor(ROOT.kBlack)
    s.SetTextFont(22)
    s.SetTextSize(0.06)
    if(fitok):
        s.DrawLatex(0.2,0.85,ROOT.Form("#mu = %.2f#pm%.2f" % (func.GetParameter(1),func.GetParError(1))))
        s.DrawLatex(0.2,0.78,ROOT.Form("#sigma = %.2f#pm%.2f" % (func.GetParameter(2),func.GetParError(2))))
    else:
        s.DrawLatex(0.2,0.85,no_fit_text(h_band_resx_src))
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
    func,h_band_resx,fitok = fit1(histos["h_response_y_ful_inc"],ROOT.kBlue,xmin,xmax)
    h_band_resx_src = histos["h_response_y_ful_inc"]
    # h_band_resx.Draw("e4 same")
    # h.Draw("e1p same")
    # func.Draw("same")
    s = ROOT.TLatex()
    s.SetNDC(1)
    s.SetTextAlign(13)
    s.SetTextColor(ROOT.kBlack)
    s.SetTextFont(22)
    s.SetTextSize(0.06)
    if(fitok):
        s.DrawLatex(0.2,0.85,ROOT.Form("#mu = %.2f#pm%.2f" % (func.GetParameter(1),func.GetParError(1))))
        s.DrawLatex(0.2,0.78,ROOT.Form("#sigma = %.2f#pm%.2f" % (func.GetParameter(2),func.GetParError(2))))
    else:
        s.DrawLatex(0.2,0.85,no_fit_text(h_band_resx_src))
    ###
    cnv.RedrawAxis()
    cnv.Update()
    cnv.SaveAs(f"{fpdfnameout}")
    del cnv


    ### the last 2 pages: the same gaussian fit (fit1) per chip, for the residuals and then the pulls.
    ### x (blue) and y (red) in the same pad, each with its own fit. clones are fitted, the stored histograms stay as they are.
    ### a chip with fewer than 10 entries is drawn without a fit
    def fit_det_page(hname,scale,unit,xtitle,pdfname):
        cnv = det_canvas(cfg,"cnv",5,1,2500,500)
        keep = []
        for idet,det in enumerate(cfg["detectors"]):
            cnv.cd(det_pad(cfg,idet,det))
            ROOT.gPad.SetTicks(1,1)
            hs = [histos[hname.format(ax=ax,det=det)].Clone(f"{hname.format(ax=ax,det=det)}_fitpage") for ax in ("x","y")]
            hmax = 2.0*max(hs[0].GetMaximum(),hs[1].GetMaximum(),1.) ### room for the 4 text lines above the peak
            for k,(h,col,ax) in enumerate(zip(hs,(ROOT.kBlue,ROOT.kRed),("x","y"))):
                h.SetTitle(f"{det};{xtitle};Tracks")
                h.SetMinimum(0)
                h.SetMaximum(hmax)
                h.SetMarkerSize(0.8)
                h.SetMarkerStyle(20)
                h.SetMarkerColor(col)
                h.SetLineColor(col)
                h.Draw("e1p" if(k==0) else "e1p same")
                s = ROOT.TLatex()
                s.SetNDC(1)
                s.SetTextAlign(13)
                s.SetTextColor(col)
                s.SetTextFont(22)
                s.SetTextSize(0.045)
                ys = 0.88-k*0.12 ### x on the first two lines, y on the next two
                if(h.GetEntries()>=10):
                    func,h_band,fitok = fit1(h,col,h.GetXaxis().GetXmin(),h.GetXaxis().GetXmax())
                if(h.GetEntries()>=10 and not fitok):
                    s.DrawLatex(0.17,ys,f"{ax}: "+no_fit_text(h))
                elif(h.GetEntries()>=10):
                    s.DrawLatex(0.17,ys,     ROOT.Form("#mu_{%s} = %.2f#pm%.2f%s" % (ax,scale*func.GetParameter(1),scale*func.GetParError(1),unit)))
                    s.DrawLatex(0.17,ys-0.06,ROOT.Form("#sigma_{%s} = %.2f#pm%.2f%s" % (ax,scale*func.GetParameter(2),scale*func.GetParError(2),unit)))
                    keep.append(h_band)
                else:
                    s.DrawLatex(0.17,ys,f"{ax}: {int(h.GetEntries())} entries, no fit")
                keep += [h,s]
            ROOT.gPad.RedrawAxis()
        cnv.Update()
        cnv.SaveAs(pdfname)
        del cnv
    fit_det_page("h_residual_{ax}_ful_{det}",1e3," #mum","#Deltax_{LOO} (blue), #Deltay_{LOO} (red) [mm]",f"{fpdfnameout}")
    fit_det_page("h_response_{ax}_ful_{det}",1.,"","#Deltax_{LOO}/#sigma_{LOO} (blue), #Deltay_{LOO}/#sigma_{LOO} (red)",f"{fpdfnameout}")
    ### the Hough plots of the combined tracks (waves and intersections, tunnel widths): the last two pages
    hough_plots.draw_pages(histos, cfg, fpdfnameout, last=True)
