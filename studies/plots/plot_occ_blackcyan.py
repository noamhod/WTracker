import ROOT
import math
import array
import numpy as np
import pickle
import ctypes

# ROOT.gROOT.SetBatch(1)
# ROOT.gStyle.SetOptFit(0)
# ROOT.gStyle.SetOptStat(0)
# # Turn off all axis titles, labels, and tick marks globally
# ROOT.gStyle.SetAxisColor(0, "XYZ")  # Set axis lines to white/invisible
# ROOT.gStyle.SetLabelColor(0, "XYZ") # Set axis text labels to white/invisible
# ROOT.gStyle.SetTickLength(0, "XYZ") # Set tick lengths to 0
#
# # Strip the outer bounding boxes from canvases and pads globally
# ROOT.gStyle.SetCanvasBorderMode(0)
# ROOT.gStyle.SetCanvasBorderSize(0)
# ROOT.gStyle.SetPadBorderMode(0)
# ROOT.gStyle.SetPadBorderSize(0)
# ROOT.gStyle.SetFrameBorderMode(0)
# ROOT.gStyle.SetFrameBorderSize(0)
# ROOT.gStyle.SetFrameLineWidth(0) # Strips the default vector outline thickness

ROOT.gROOT.SetBatch(1)
ROOT.gStyle.SetOptFit(0)
ROOT.gStyle.SetOptStat(0)

# Force all backgrounds to black (Color 1 = kBlack)
ROOT.gStyle.SetCanvasColor(1)
ROOT.gStyle.SetPadColor(1)
ROOT.gStyle.SetFrameFillColor(1)

# Strip all bounding frame boxes globally
ROOT.gStyle.SetCanvasBorderMode(0)
ROOT.gStyle.SetCanvasBorderSize(0)
ROOT.gStyle.SetPadBorderMode(0)
ROOT.gStyle.SetPadBorderSize(0)
ROOT.gStyle.SetFrameBorderMode(0)
ROOT.gStyle.SetFrameBorderSize(0)
ROOT.gStyle.SetFrameLineWidth(0)

# Turn off all axis titles, labels, and tick marks globally
ROOT.gStyle.SetAxisColor(0, "XYZ")  
ROOT.gStyle.SetLabelColor(0, "XYZ") 
ROOT.gStyle.SetTickLength(0, "XYZ") 


def SetBlackCyanPalette():
    # Define the anchoring points along the palette (0.0 = start, 1.0 = end)
    stops = array.array('d', [0.0, 1.0])    
    # Define RGB components for Black (0,0,0) and Cyan (0,1,1)
    red   = array.array('d', [0.0, 0.0])
    green = array.array('d', [0.0, 1.0])
    blue  = array.array('d', [0.0, 1.0])
    # Total number of color steps in the final gradient
    num_colors = 255
    # Generate the gradient table and set it globally
    ROOT.TColor.CreateGradientColorTable(len(stops), stops, red, green, blue, num_colors)
    ROOT.gStyle.SetNumberContours(num_colors)

# Apply the custom palette
SetBlackCyanPalette()


if __name__ == "__main__":        
    fInName = "tree_11_03_2024_Run405_multiprocess_histograms.root"
    # fInName = "data/e320_prototype_beam_Jun242026_noalignment/runs/run_0001207/beam_quality/tree_Run1207_trigger_analysis.root"
    fOutName = fInName.replace(".root","_replot_blackcyan.pdf")
    fIn = ROOT.TFile(fInName,"READ")

    detectors = ["ALPIDE_0","ALPIDE_1","ALPIDE_2","ALPIDE_3"]
    detectorids = [8,6,4,2]
    if("2024" not in fInName):
        detectors.append("ALPIDE_4")
        detectorids.append(0)


    ### get the histos
    histos = {}
    for det in detectors:
        name = f"h_pix_occ_2D_{det}"
        if("multiprocess_histograms" in fInName): histos.update( { name : fIn.Get(f"{det}/{name}").Clone(f"{name}_clone") } )
        else:                                     histos.update( { name : fIn.Get(f"{name}").Clone(f"{name}_clone") } )
        histos[name].SetDirectory(0)

        name_roi = f"h_pix_occ_2D_{det}_roi"
        if("multiprocess_histograms" in fInName): histos.update( { name_roi : fIn.Get(f"{det}/{name}").Clone(f"{name}_clone_roi") } )
        else:                                     histos.update( { name_roi : fIn.Get(f"{name}").Clone(f"{name}_clone_roi") } )
        histos[name_roi].SetDirectory(0)
    
    NTRG = -1
    if("multiprocess_histograms" in fInName): NTRG = fIn.Get("h_cutflow").GetBinContent(2) ## BeamQC
    else:                                     NTRG = fIn.Get("h_ntrgs").GetBinContent(1)
    print(f"NTRG={NTRG}")
    
    
    for hname,hist in histos.items():
        hist.GetXaxis().SetLabelSize(0)
        hist.GetXaxis().SetTickLength(0)
        # hist.GetXaxis().SetAxisColor(0)
        hist.GetYaxis().SetLabelSize(0)
        hist.GetYaxis().SetTickLength(0)
        # hist.GetYaxis().SetAxisColor(0)
        
        # Strip properties from the Z axis (the color bar palette)
        palette = hist.GetListOfFunctions().FindObject("palette")
        if palette:
            palette.SetLabelSize(0)
            palette.SetTickLength(0)
        hist.SetTitle("")
        hist.GetXaxis().SetTitle("")
        hist.GetYaxis().SetTitle("")
    
    
    ### used to generate high def png images
    ROOT.gStyle.SetImageScaling(3.)
    
    
    ### plot
    cnv = ROOT.TCanvas("cnv1","",800,2200)
    cnv.Divide(1,5)
    for idet,det in enumerate(detectors):        
        cnv.cd(idet+1)
        ROOT.gPad.SetLeftMargin(0.0)
        ROOT.gPad.SetRightMargin(0.0)
        ROOT.gPad.SetTopMargin(0.0)
        ROOT.gPad.SetBottomMargin(0.0)
        ROOT.gPad.SetBorderMode(0)
        ROOT.gPad.SetBorderSize(0)
        histos[f"h_pix_occ_2D_{det}"].Scale(1./NTRG)
        histos[f"h_pix_occ_2D_{det}"].Draw("col")
        # MUST BE AFTER DRAW: Fetch the newly generated frame and zero it out
        frame = ROOT.gPad.GetFrame()
        if frame:
            frame.SetLineWidth(0)
            frame.SetLineColor(0) 
            frame.SetBorderMode(0)
            frame.SetBorderSize(0)
    cnv.Update()
    cnv.SaveAs(f'{fOutName.replace(".pdf",".png")}')
    cnv.SaveAs(f"{fOutName}")
    
    ### used to generate high def png images
    ROOT.gStyle.SetImageScaling(9.)
    
    ### plot
    cnv0 = ROOT.TCanvas("cnv0","",800,400)
    cnv0.cd()
    cnv0.SetLeftMargin(0.0)
    cnv0.SetRightMargin(0.0)
    cnv0.SetTopMargin(0.0)
    cnv0.SetBottomMargin(0.0)
    cnv0.SetBorderMode(0)
    cnv0.SetBorderSize(0)
    histos[f"h_pix_occ_2D_ALPIDE_0"].Scale(1./NTRG)
    histos[f"h_pix_occ_2D_ALPIDE_0"].Draw("col")
    # MUST BE AFTER DRAW: Fetch the newly generated frame and zero it out
    frame = cnv0.GetFrame()
    if frame:
        frame.SetLineWidth(0)
        frame.SetLineColor(0) 
        frame.SetBorderMode(0)
        frame.SetBorderSize(0)
    cnv0.Update()
    cnv0.SaveAs(f'{fOutName.replace(".pdf","_ALPIDE_0.png")}')
    cnv0.SaveAs(f'{fOutName.replace(".pdf","_ALPIDE_0.pdf")}')