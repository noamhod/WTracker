#!/usr/bin/env python
### event mixing: rebuild every event from clusters that came from DIFFERENT triggers and then
### run exactly the same seeding, fitting and selection as multiproc_analyzer.py. a track found
### in a mixed event cannot be a real particle, so whatever comes out is the combinatorial
### background at the SAME occupancy as the data - which is what run940 cannot give us, since
### its occupancy is ~5x lower and the fake rate goes like the occupancy to the Nlayers power.
### the output histograms carry the same names as the multiproc ones so the two files overlay.
import os
import sys
import time
import pickle
import math
import random
import argparse
import numpy as np
import multiprocessing as mp
from collections import deque

import ROOT
### Stop ROOT from taking ownership of histograms automatically
ROOT.TH1.AddDirectory(ROOT.kFALSE)
ROOT.gROOT.SetBatch(1)

parser = argparse.ArgumentParser(description='mixed_event_analyzer.py...')
parser.add_argument('-conf',  metavar='config file',       required=True,  help='full path to config file')
parser.add_argument('-depth', metavar='mixing buffer',     required=False, help='how many past events to draw the donors from (default 50)')
parser.add_argument('-match', metavar='donor matching',    required=False, help='2=match occupancy AND beam position (default), 1=occupancy only, 0=random')
parser.add_argument('-seed',  metavar='rng seed',          required=False, help='rng seed, for reproducibility (default 12345)')
argus = parser.parse_args()
configfile = argus.conf
mixdepth   = int(argus.depth) if(argus.depth is not None) else 100
mixmatch   = int(argus.match) if(argus.match is not None) else 2
rngseed    = int(argus.seed)  if(argus.seed  is not None) else 12345

sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), '..')))

from tracker_lib import config
from tracker_lib import objects, candidate, selections, hists, utils, svd_fit, chi2_fit, mle_fit
from tracker_lib import Pixels, Clusters, errors, noise, hough_seeder

### defined below as global
allhistos = None


def GetTree(tfilename):
    tfile = ROOT.TFile(tfilename,"READ")
    ttree = tfile.Get("MyTree")
    nevents = ttree.GetEntries()
    return tfile,ttree,nevents


### one donor event per chip, all of them different, so no two chips keep their original pairing.
###   match=0 : a random donor
###   match=1 : the donor whose cluster count on that chip is the closest to the target's
###   match=2 : the same, plus the beam position (default)
### both matter, and for different reasons. the fake rate goes like the product of the chips'
### occupancies, so a mixed sample that does not reproduce the occupancy reproduces nothing.
### the beam position matters even more: it moves from shot to shot by ~0.2mm in x and ~0.6mm
### in y, i.e. by more than a Hough cell, and it moves on ALL the chips together. taking chip i
### from one trigger and chip j from another therefore offsets the two hit distributions by more
### than a tunnel width and kills the collinearity that the fakes are made of - the mixed sample
### then comes out with the right SHAPE but a few times too few tracks. matching the donors on
### the beam position is what makes the rate mean something.
def pick_donors(buf,counts,bpos,dets,rng,match,cellx,celly):
    if(len(buf)<len(dets)): return None
    used   = set()
    donors = {}
    for det in dets:
        ibest = -1
        dbest = None
        for i,ent in enumerate(buf):
            if(i in used): continue
            if(match==0):
                d = rng.random()
            else:
                ### each term in its own natural unit, otherwise one of them does nothing:
                ### the occupancy in Poisson sigmas, the beam position in Hough cells
                n = counts[det] if(counts[det]>0) else 1
                d = ((len(ent["cls"][det])-counts[det])/math.sqrt(n))**2
                if(match>1):
                    d += ((ent["bx"]-bpos[0])/cellx)**2 + ((ent["by"]-bpos[1])/celly)**2
            if(dbest is None or d<dbest):
                dbest = d
                ibest = i
        if(ibest<0): return None
        used.add(ibest)
        donors[det] = buf[ibest]["cls"][det]
    return donors


### the seeder picks its Hough binning by the cluster multiplicity of the event, so the cell
### the beam movement is measured in changes from event to event. mirror that choice exactly -
### with the aligned configs the active band is _mid (1500 or 2500 bins), not _low.
def hough_cell(cfg,nclusters):
    if(nclusters<=cfg["cls_mult_low"]):   sfx = "low"
    elif(nclusters<=cfg["cls_mult_mid"]): sfx = "mid"
    elif(nclusters<=cfg["cls_mult_hgh"]): sfx = "hgh"
    else:                                 sfx = "inf"
    rx = cfg["seed_rhox_range_"+sfx]; nx = cfg["seed_nbins_rhox_"+sfx]
    ry = cfg["seed_rhoy_range_"+sfx]; ny = cfg["seed_nbins_rhoy_"+sfx]
    return (rx[1]-rx[0])/nx, (ry[1]-ry[0])/ny


def analyze(configfile,tfilenamein,irange,evt_range,masked,badtrigs,depth,match,seed):
    lock = mp.Lock()
    lock.acquire()

    ### initialize the Config singleton locally in the worker process
    cfg_obj = config.Config(configfile, doprint=False)
    cfg = cfg_obj.map

    ### important
    ispreproc = utils.is_preprocessed()

    ### every worker mixes inside its own range, which is a contiguous slice of the run, so the
    ### donors come from nearby triggers and the slow drifts of the beam are preserved
    rng = random.Random(seed+irange)
    dets = cfg["detectors"]
    buf  = deque(maxlen=depth)

    ### the metadata:
    tfmeta = ROOT.TFile(tfilenamein,"READ")
    tmeta = tfmeta.Get("MyTreeMeta")
    runnumber = -1
    starttime = -1
    endtime   = -1
    duration  = -1
    if(tmeta is not None):
        try:
            nmeta = tmeta.GetEntries()
            tmeta.GetEntry(0)
            runnumber = tmeta.run_meta_data.run_number
            ts_start  = tmeta.run_meta_data.run_start
            starttime = utils.get_human_timestamp(ts_start)
            if(nmeta>1): tmeta.GetEntry(nmeta-1)
            ts_end    = tmeta.run_meta_data.run_end
            endtime   = utils.get_human_timestamp(ts_end)
            duration  = utils.get_run_length(ts_start,ts_end)
        except:
            print("Problem with Meta tree.")
            runnumber = utils.get_run_from_file(tfilenamein)
    meta = objects.Meta(runnumber,starttime,endtime,duration)

    ### histos - the same booking as multiproc, so the files overlay
    histos = hists.book_histos()

    ### get the tree
    tfile,ttree,neventsall = GetTree(tfilenamein)

    ### needed below
    hPixMatix = hists.GetPixMatrix()

    ### the counters this script is actually about
    n_mixed_events = 0
    n_mixed_tracks = 0

    ### start the event loop
    ievt_start = evt_range[0]
    ievt_end   = evt_range[-1]
    for ievt in range(ievt_start,ievt_end+1):
        ### get the event
        ttree.GetEntry(ievt)

        ### get the trigger number and time stamps
        trigger         = ttree.event.trg_n
        timestamp_begin = ttree.event.ts_begin
        timestamp_end   = ttree.event.ts_end

        ### the epics business, only needed here for the parity/shutter histogram switches
        epics_pulseid = -1
        epics_realpid = -1
        epics_parity  = -1
        epics_shutter = -1
        if("E320" in cfg["inputfile"] or "e320" in cfg["inputfile"]):
            if(cfg["detevtlib"]!="20250223"):
                try:
                    epics_pulseid = int(float(str(ttree.event.ev_epics_frame.pv_map['PATT:SYS1:1:PULSEID'].value)))
                    epics_realpid = round(((epics_pulseid-10)/36))
                    epics_parity  = (epics_realpid%2)
                    epics_shutter = (epics_realpid%20)
                except:
                    pass

        ### the cutflow describes the input event stream. h_events is moved down to the mixing
        ### point on purpose - it counts MIXED events and is the denominator of every rate.
        histos["h_cutflow"].Fill( cfg["cuts"].index("All") )

        ### skip bad triggers...
        if((cfg["runtype"]=="beam" and cfg["checkbadtriggers"])):
            if(int(trigger) in badtrigs): continue
        histos["h_cutflow"].Fill( cfg["cuts"].index("BeamQC") )

        ### check event errors
        if(not cfg["isMC"] and not ispreproc):
            nerrs,errs = errors.check_errors(ttree)
            if(nerrs>0): continue
        histos["h_cutflow"].Fill( cfg["cuts"].index("0Err") )

        ### get the pixels
        n_active_tandem_layers, n_active_staves, n_active_chips, pixels = Pixels.get_all_pixels(ttree,hPixMatix,pix_matrix_max_frac=1)
        if(cfg["skipclustering"]): continue

        ### non-empty events
        if(n_active_chips==0): continue  ### CUT!!!
        histos["h_cutflow"].Fill( cfg["cuts"].index("Non-empty") )

        ### all layers are active
        if(n_active_tandem_layers<cfg["layers"]): continue  ### CUT!!!
        histos["h_cutflow"].Fill( cfg["cuts"].index("N_{hits/lyr}>0") )
        histos["h_cutflow"].Fill( cfg["cuts"].index("N_{hits/lyr}^{ROI}>0") )

        ### drop the noisy pixels exactly as in multiproc
        if(not cfg["skipmasking"]):
            for det in dets:
                pixels[det] = noise.getGoodPixels(det,pixels[det],masked[det],hPixMatix[det])

        ### run clustering
        clusters = {}
        for det in dets:
            clusters.update( {det:Clusters.BFS_GetAllClusters(pixels[det],det)} )
        n_active_tandem_layers = utils.count_active_tandem_layers(clusters)
        ### at least one cluster per layer
        if(n_active_tandem_layers<cfg["layers"]): continue ### CUT!!!
        histos["h_cutflow"].Fill( cfg["cuts"].index("N_{cls/lyr}>0") )

        #####################################
        if(cfg["skiptracking"]): continue ###
        #####################################

        ### THE MIXING. the real clusters of this event are only used as the occupancy template
        ### and are then pushed to the buffer for the next events to draw from. everything that
        ### gets seeded and fitted below comes from OTHER triggers.
        counts = {det:len(clusters[det]) for det in dets}
        ### the beam position of this shot: the mean cluster position over all the chips
        allx = [c.xTmm for det in dets for c in clusters[det]]
        ally = [c.yTmm for det in dets for c in clusters[det]]
        bpos = (float(np.mean(allx)),float(np.mean(ally))) if(len(allx)>0) else (0.,0.)
        cellx,celly = hough_cell(cfg,int(sum(len(clusters[d]) for d in dets)/cfg["layers"]))
        mixed  = pick_donors(buf,counts,bpos,dets,rng,match,cellx,celly)
        buf.append({"cls":clusters,"bx":bpos[0],"by":bpos[1]})
        if(mixed is None): continue ### the buffer is not full yet

        ### the mixed event has to pass the same pre-seeding requirement
        if(utils.count_active_tandem_layers(mixed)<cfg["layers"]): continue

        ### from here on it is multiproc_analyzer, with "mixed" in place of "clusters"
        clusters = mixed
        n_mixed_events += 1
        histos["h_events"].Fill(0.5)
        for det in dets:
            if(epics_shutter!=0):
                if(epics_parity==0): histos["h_nClusters_even_"+det].Fill(len(clusters[det]))
                else:                histos["h_nClusters_odd_"+det].Fill(len(clusters[det]))

        ### run the seeding
        seeder = hough_seeder.HoughSeeder(clusters,ievt)
        nTunnels = seeder.ntunnels
        nSeeds   = seeder.nseeds
        for npairs,ncells in enumerate(seeder.npairs_all):
            if(ncells>0): histos["h_npairs_in_cell_all"].Fill(npairs,ncells)
        for npairs,ncells in enumerate(seeder.npairs_pivot):
            if(ncells>0): histos["h_npairs_in_cell_pivot"].Fill(npairs,ncells)
        histos["h_nTunnels"].Fill(nTunnels)
        histos["h_nTunnels_log"].Fill(nTunnels if(nTunnels>0) else 0.11)
        histos["h_nTunnels_full"].Fill(nTunnels)
        histos["h_nTunnels_mid"].Fill(nTunnels)
        histos["h_nTunnels_zoom"].Fill(nTunnels)
        histos["h_nSeeds"].Fill(nSeeds)
        histos["h_nSeeds_log"].Fill(nSeeds if(nSeeds>0) else 0.11)
        histos["h_nSeeds_full"].Fill(nSeeds)
        histos["h_nSeeds_mid"].Fill(nSeeds)
        histos["h_nSeeds_zoom"].Fill(nSeeds)
        if(nSeeds<1):
            del seeder
            continue ### CUT!!!
        histos["h_cutflow"].Fill( cfg["cuts"].index("N_{seeds}>0") )

        ### prepare the clusters for the fit
        seeds = []
        for iseed,seed in enumerate(seeder.seeds):
            tunnelid     = seeder.tnlid[iseed]
            hough_coords = seeder.coord[iseed]
            nintersects  = seeder.npair[iseed]
            seeds.append( objects.TrackSeed(seed,tunnelid,hough_coords,clusters,nintersects) )
        del seeder

        ### get the event tracks
        vtx  = [cfg["xVtx"],cfg["yVtx"],cfg["zVtx"]]    if(cfg["doVtx"]) else []
        evtx = [cfg["exVtx"],cfg["eyVtx"],cfg["ezVtx"]] if(cfg["doVtx"]) else []
        tracks = []
        n_tracks            = 0
        n_goodchi2_tracks   = 0
        n_selected_tracks   = 0
        n_btterfly_tracks   = 0
        for iseed,seed in enumerate(seeds):
            ### a constant error for every cluster, if asked for
            if(cfg["use_const_clserr_for_algnmnt"]>0):
                xclserr = {det:cfg["use_const_clserr_for_algnmnt"] for det in seed.dx}
                yclserr = {det:cfg["use_const_clserr_for_algnmnt"] for det in seed.dy}
            else:
                xclserr = seed.xsize if(cfg["use_large_clserr_for_algnmnt"]) else seed.dx
                yclserr = seed.ysize if(cfg["use_large_clserr_for_algnmnt"]) else seed.dy

            chisq = ndof = nll = theta2 = None
            direction = centroid = params = paramerr = paramcov = success = None
            cand_points = cand_errors = None
            if(cfg["fit_method"]=="SVD"):
                points,pnterrs  = candidate.SVD_candidate(seed.detectors,seed.x,seed.y,seed.z,xclserr,yclserr,vtx,evtx)
                chisq,ndof,direction,centroid = svd_fit.fit_3d_SVD(points,pnterrs)
                params = utils.get_pars_from_centroid_and_direction(centroid,direction)
                success = True
                cand_points = points
                cand_errors = pnterrs
            if(cfg["fit_method"]=="CHI2"):
                points,pnterrs = candidate.Chi2_candidate(seed.detectors,seed.x,seed.y,seed.z,xclserr,yclserr,vtx,evtx)
                chisq,ndof,direction,centroid,params,paramerr,paramcov,success = chi2_fit.fit_3d_chi2err(points,pnterrs,None)
                cand_points,cand_errors = candidate.Candidate_Chi2toSVD(points,pnterrs)
            if(cfg["fit_method"]=="MLE"):
                points,pnterrs = candidate.Chi2_candidate(seed.detectors,seed.x,seed.y,seed.z,xclserr,yclserr,vtx,evtx)
                ### the material each point's plane has where it is hit (chip-frame row), for the scattering term
                xX0 = mle_fit.clusters_xX0([clusters[det][seed.clsids[det]] for det in seed.detectors],nvtx=len(points[0])-len(seed.detectors))
                theta2,nll,chisq,ndof,direction,centroid,params,paramerr,paramcov,success = mle_fit.fit_3d_mle(points,pnterrs,xX0)
                cand_points,cand_errors = candidate.Candidate_Chi2toSVD(points,pnterrs)

            ### prepare the track clusters
            trkcls = {}
            for det,icls in seed.clsids.items(): trkcls.update({det:clusters[det][icls]})
            ### set the track
            track = objects.Track(seed.tunnelid,seed.detectors,trkcls,cand_points,cand_errors,chisq,ndof,nll,theta2,direction,centroid,params,paramerr,paramcov,success,seed.hough_coords,seed.nintersections)
            tracks.append(track)
            n_tracks += 1
            n_mixed_tracks += 1

            histos["h_MLE_theta2"].Fill(theta2 if(theta2 is not None) else 0)
            histos["h_npairs_in_cell_trk"].Fill(track.nintersections)

            chi2ndof = chisq/ndof if(ndof>0) else 99999
            pass_fit       = (success and chi2ndof>=cfg["cut_chi2dof_min"] and chi2ndof<=cfg["cut_chi2dof_max"])
            pass_selection = (pass_fit and selections.pass_geoacc_selection(track,ismultiproc=True))
            pass_butterfly = (pass_selection and selections.tilted_butterfly_RoI_cut(track)) if(cfg["cut_RoI_btrfly"]) else pass_selection
            if(pass_fit):       n_goodchi2_tracks += 1
            if(pass_selection): n_selected_tracks += 1
            if(pass_butterfly): n_btterfly_tracks += 1

            histos["h_3Dchi2err"].Fill(chi2ndof)
            histos["h_3Dchi2err_all"].Fill(chi2ndof)
            histos["h_3Dchi2err_full"].Fill(chi2ndof)
            histos["h_3Dchi2err_zoom"].Fill(chi2ndof)
            histos["h_3Dchi2err_0to1"].Fill(chi2ndof)
            histos["h_Chi2_phi"].Fill(track.phi)
            histos["h_Chi2_theta"].Fill(track.theta)
            if(abs(np.sin(track.theta))>1e-10): histos["h_Chi2_theta_weighted"].Fill( track.theta,abs(1/(2*np.pi*np.sin(track.theta))) )

            hists.fill_trk2cls_residuals(seed.detectors,cand_points,direction,centroid,chi2ndof,"h_Chi2fit_res_trk2cls",histos)
            hists.fill_trk2cls_residuals(seed.detectors,cand_points,direction,centroid,chi2ndof,"h_Chi2fit_res_trk2cls_pass",histos,chi2threshold=cfg["cut_chi2dof_max"])
            nxs = []
            nys = []
            for det,clstr in trkcls.items():
                nxs.append(clstr.nx)
                nys.append(clstr.ny)
            hists.fill_trk2cls_response(seed.detectors,cand_points,cand_errors,direction,centroid,nxs,nys,chi2ndof,"h_response",histos,chi2threshold=cfg["cut_chi2dof_max"])
            if(pass_selection): hists.fillFitOcc(seed.detectors,params,"h_trk_occ_2D", "h_trk_3D",histos)

        histos["h_nTracks"].Fill( n_tracks )
        histos["h_nTracks_log"].Fill( n_tracks if(n_tracks>0) else 0.11 )
        histos["h_nTracks_mid"].Fill( n_tracks )
        histos["h_nTracks_full"].Fill( n_tracks )
        histos["h_nTracks_zoom"].Fill( n_tracks )
        histos["h_nTracks_goodchi2"].Fill( n_goodchi2_tracks )
        histos["h_nTracks_goodchi2_log"].Fill( n_goodchi2_tracks if(n_goodchi2_tracks>0) else 0.11 )
        histos["h_nTracks_goodchi2_full"].Fill( n_goodchi2_tracks )
        histos["h_nTracks_goodchi2_mid"].Fill( n_goodchi2_tracks )
        histos["h_nTracks_goodchi2_zoom"].Fill( n_goodchi2_tracks )

        if(n_tracks<1): continue ### CUT!!!
        histos["h_cutflow"].Fill( cfg["cuts"].index("Fitted") )
        if(n_goodchi2_tracks<1): continue ### CUT!!!
        histos["h_cutflow"].Fill( cfg["cuts"].index("#chi^{2}/N_{DoF}#leqX") )
        if(n_selected_tracks<1): continue ### CUT!!!
        histos["h_cutflow"].Fill( cfg["cuts"].index("Geo") )
        if(n_btterfly_tracks<1): continue ### CUT!!!
        histos["h_cutflow"].Fill( cfg["cuts"].index("Btrfly") )

    print(f"   range[{irange}]: mixed {n_mixed_events} events --> {n_mixed_tracks} fake tracks ({n_mixed_tracks/max(n_mixed_events,1):.3f} per mixed event)")
    lock.release()
    return histos


def collect_errors(error):
    print(f'Error: {error}', flush=True)


def collect_histos(histos):
    global allhistos
    for name,h in histos.items(): allhistos[name].Add(h)


if __name__ == "__main__":
    st = time.time()

    #############################################
    ### Initialize Config in the main process ###
    config.init_config(configfile, False)
    cfg = config.Config().map
    #############################################

    allhistos = hists.book_histos()

    ### see https://root.cern/manual/python
    print("---- start loading libs")
    if(os.uname()[1]=="wisett"):
        ROOT.gInterpreter.AddIncludePath('../eudaq/user/stave/module/inc/')
        ROOT.gInterpreter.AddIncludePath('../eudaq/user/stave/hardware/inc/')
        ROOT.gSystem.Load('libeudaq_det_event_dict.so')
    else:
        detevtlib = cfg["detevtlib"]
        print(f"export LD_LIBRARY_PATH=$PWD/DetectorEvent/{detevtlib}:$LD_LIBRARY_PATH")
        ROOT.gInterpreter.AddIncludePath(f"DetectorEvent/{detevtlib}/")
        ROOT.gSystem.Load('libtrk_event_dict.dylib')
    print("---- finish loading libs")

    ispreproc = utils.is_preprocessed()
    if(cfg["isMC"] or ispreproc):
        if(cfg["isMC"]): ROOT.gROOT.ProcessLine("struct pixel  { Int_t ix; Int_t iy; Float_t xOrig; Float_t yOrig; Float_t xFake; Float_t yFake; Float_t Azx; Float_t Bzx; Float_t Azy; Float_t Bzy; Float_t Vx; Float_t Vy; Float_t Vz; };" )
        else:            ROOT.gROOT.ProcessLine("struct pixel  { Int_t ix; Int_t iy; };" )
        ROOT.gROOT.ProcessLine("struct chip   { Int_t chip_id; std::vector<pixel> hits; };" )
        ROOT.gROOT.ProcessLine("struct stave  { Int_t stave_id; std::vector<chip> ch_ev_buffer; };" )
        ROOT.gROOT.ProcessLine("struct event  { Int_t trg_n; Double_t ts_begin; Double_t ts_end; std::vector<stave> st_ev_buffer; };" )
        ROOT.gROOT.ProcessLine("struct run_meta_data  { Int_t run_number; Double_t run_start; Double_t run_end; };" )

    ### the run dirs already exist from the multiproc pass, this just resolves the path
    tfilenamein = utils.make_run_dirs(cfg["inputfile"])
    fpkltrgname = tfilenamein.replace("tree_","beam_quality/tree_").replace(".root","_BadTriggers.pkl") if(not cfg["isMC"] and cfg["runtype"]=="beam") else None

    ### load bad triggers from pickle
    badtriggers = []
    if(cfg["runtype"]=="beam" and cfg["checkbadtriggers"]):
        fpkltrigger = open(fpkltrgname,'rb')
        badtriggers = pickle.load(fpkltrigger)
        fpkltrigger.close()
        print(f"Found {len(badtriggers)} bad triggers")

    ### masking business
    masked = noise.GetNoiseMaskEmpty() if(cfg["skipmasking"]) else noise.GetNoiseMask(tfilenamein.replace(".root","_noise.root"))

    #############################
    ### configure the workers ###
    #############################
    nCPUs = mp.cpu_count()
    if(cfg["nCPU"]<1):
        print("nCPU config cannot be <1, quitting")
        quit()
    elif(cfg["nCPU"]>=1 and cfg["nCPU"]<=nCPUs):
        nCPUs = cfg["nCPU"]
    else:
        print(f"nCPU config cannot be greater than {nCPUs}, quitting")
        quit()
    mp.set_start_method('fork', force=True)
    pool = mp.Pool(nCPUs, maxtasksperchild=1)

    ####################################
    ### configure the processes loop ###
    ####################################
    print(f"\nMixing events of {tfilenamein}   (depth={mixdepth}, matching={['random','occupancy','occupancy+beam position'][min(mixmatch,2)]}, seed={rngseed})")
    tfile0,ttree0,nevents0 = GetTree(tfilenamein)
    firstevent  = cfg["first2process"]
    max2process = cfg["nmax2process"]
    nevents = nevents0-firstevent
    if(max2process>0 and max2process<=nevents): nevents = max2process
    print(f"Events in tree: {nevents0}, starting at {firstevent}, processing {nevents}")
    bundle = nCPUs
    fullrange = range(firstevent,firstevent+nevents)
    ranges = np.array_split(fullrange,bundle) if(nevents>=bundle) else [range(firstevent,firstevent+nevents)]
    ### the first depth events of every range only fill the buffer, so they cost us that many
    print(f"The first {mixdepth} events of each of the {len(ranges)} ranges only fill the mixing buffer")

    ############################
    ### submit the processes ###
    ############################
    for irng,rng in enumerate(ranges):
        pool.apply_async(analyze, args=(configfile,tfilenamein,irng,rng,masked,badtriggers,mixdepth,mixmatch,rngseed), callback=collect_histos, error_callback=collect_errors)
    pool.close()
    pool.join()

    #########################
    ### the output histos ###
    #########################
    tfilenameout = tfilenamein.replace(".root",'_mixedevents_histograms.root')
    tfo = ROOT.TFile(tfilenameout,"RECREATE")
    tfo.cd()
    for det in cfg["detectors"]:
        tfo.mkdir(det)
        tfo.cd()
    tfo.cd()
    for name,h in allhistos.items():
        isdet  = False
        detdir = ""
        for det in cfg["detectors"]:
            if(det in name):
                isdet  = True
                detdir = det
        if(isdet):
            tfo.cd(detdir)
            h.Write()
            tfo.cd()
        else:
            tfo.cd()
            h.Write()
    tfo.Close()

    ### the summary this is all about
    hall = allhistos["h_3Dchi2err_all"]
    nmix = allhistos["h_events"].GetEntries()
    ntrk = hall.GetEntries()
    print("\n--------------------------------------------------")
    print(f"  mixed events   : {nmix:.0f}")
    print(f"  fake tracks    : {ntrk:.0f}   ({ntrk/max(nmix,1):.4f} per mixed event)")
    ### h_3Dchi2err_all is 8 wide per bin, so print the edges that were really used
    print("  fake tracks per mixed event, by chi2/dof:")
    edges = [0,40,80,140,200,300,340,450,560,700,1000,4000]
    for lo,hi in zip(edges[:-1],edges[1:]):
        b1 = hall.FindBin(lo)
        b2 = hall.FindBin(hi)-1
        n  = hall.Integral(b1,b2)
        if(n>0): print(f"     {hall.GetBinLowEdge(b1):>6.0f} - {hall.GetBinLowEdge(b2)+hall.GetBinWidth(b2):<6.0f}: {n:9.0f}   {n/max(nmix,1):8.4f} /event")
    ovf = hall.GetBinContent(hall.GetNbinsX()+1)
    if(ovf>0): print(f"     overflow (>{hall.GetXaxis().GetXmax():.0f}) : {ovf:9.0f}   {ovf/max(nmix,1):8.4f} /event")
    print("--------------------------------------------------")

    et = time.time()
    print('Execution time:', et-st, 'seconds')
    print(f"Wrote {tfilenameout}")
