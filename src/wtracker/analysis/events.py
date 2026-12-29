# WTracker - written by Noam Tal Hod (noam.hod@weizmann.ac.il)
"""The analysis of the stored events of one run, event by event (port of the event loop of
scripts/pickle_analyzer.py): the trigger and track counts, the track selection (successful fit, max cluster size,
chi2/dof window, acceptance, one track per tunnel, shared clusters, butterfly), the residuals and pulls, the dipole-exit
and angle distributions, the per-track records of the alltrks file, the EUDAQ output and the offline displays."""
import collections
import math
import pickle

import numpy as np

from .. import geometry as G
from ..io.rootenv import import_root
from ..io.runs import human_timestamp_ns
from ..objects import truth_match_degree
from ..reco.histograms import fill_mctruth_production
from ..reco.selections import keep_best_chi2_track_per_tunnel, resolve_shared_clusters
from .kalman import fill as kalman_fill
from .helpers import (axis_edges, axis_findbin, fill_pair, fill_track_type, get_edges_from_theta_rho_corners,
                      get_pz_from_fit, mm2m, wave_thetas, zELIwall)

ROOT = import_root()


class EventLoop:
    """Mixed into EventAnalysis: process(pkl_event, ievt) handles one stored event."""

    def process(self, pkl_event, ievt):
        cfg, geo, cerr, sel, fitter = self.cfg, self.geo, self.cerr, self.sel, self.fitter
        histos, counters = self.histos, self.counters
        badtriggers, trkpertrg, tracks_triggers_dict = self.badtriggers, self.trkpertrg, self.tracks_triggers_dict
        arr_theta_xz, arr_theta_yz, arr_theta_yz_pass = self.arr_theta_xz, self.arr_theta_yz, self.arr_theta_yz_pass
        fpkltrks, runnum, ispreproc, Ndet = self.fpkltrks, self.runnum, self.ispreproc, self.Ndet
        B, LB, hasdipole = self.B, self.LB, self.hasdipole
        iswavehst, weudaqout, eudaq_event, tEUDAQout = self.iswavehst, self.weudaqout, self.eudaq_event, self.tEUDAQout
        if(weudaqout):
            for s in range(eudaq_event.st_ev_buffer.size()):
                eudaq_event.st_ev_buffer[s].ch_ev_buffer.clear()
            eudaq_event.st_ev_buffer.clear()
            eudaq_event.trg_n    = pkl_event.trigger
            eudaq_event.ts_begin = -1.
            eudaq_event.ts_end   = -1.
            ### initialize stave buffer
            for i in range(len(cfg["staves"])):
                eudaq_event.st_ev_buffer.push_back( ROOT.stave() )
        ########################################


        ### check if the first part should be ignored:
        if(pkl_event.trigger<cfg["first2process"]): return
        if(cfg["nmax2process"]>0 and self.nevents>cfg["nmax2process"]):
            self.stop = True
            return


        ### check parity
        iseven = (int(pkl_event.trigger)%2==0)


        ### calculate the average occupancies
        avgnpix = 0
        avgncls = 0
        for det in cfg["detectors"]:
            if(det in pkl_event.npixels):   avgnpix += pkl_event.npixels[det]
            if(det in pkl_event.nclusters): avgncls += pkl_event.nclusters[det]
        avgnpix /= len(cfg["tandemlyrs"])
        avgncls /= len(cfg["tandemlyrs"])
        # if( len(pkl_event.npixels)==len(cfg["detectors"]) and len(pkl_event.nclusters)==len(cfg["detectors"])):
        #     for det in cfg["detectors"]:
        #         avgnpix += pkl_event.npixels[det]
        #         avgncls += pkl_event.nclusters[det]
        #     avgnpix /= len(cfg["tandemlyrs"])
        #     avgncls /= len(cfg["tandemlyrs"])
        # else:
        #     continue ### empty event
        #     print("---------------------------------------------------------------------------------------")
        #     print(f"Problem with length of pixels array {len(pkl_event.npixels)} or clusters array {len(pkl_event.nclusters)}")
        #     print("---------------------------------------------------------------------------------------")
        if(cfg["runtype"]!="cosmics"):
            print(f"Run {runnum}: reading event #{ievt}, trigger #{pkl_event.trigger}, ts:[{human_timestamp_ns(pkl_event.timestamp_bgn)}, {human_timestamp_ns(pkl_event.timestamp_end)}]")


        ### the MC truth at production, once per distinct true particle. here the only
        ### clusters we have are the ones on reconstructed tracks, so this is the
        ### produced spectrum of the particles that made it onto a track.
        if(cfg["isMC"] and cfg["isFakeMC"]):
            seen = {}
            for trk in pkl_event.tracks:
                for det,c in trk.trkcls.items():
                    tr = getattr(c,"truth",None)
                    if(tr is not None and tr["pid"]>=0 and tr["pid"] not in seen): seen[tr["pid"]] = tr
            for tr in seen.values():
                fill_mctruth_production(histos,tr)
                histos["hTheta_xz_tru_all"].Fill(tr["thx"])
                histos["hTheta_yz_tru_all"].Fill(tr["thy"])

        ### fill some basic histos
        if(pkl_event.epics_shutter!=0):
            if(len(pkl_event.npixels)==len(cfg["detectors"])):
                if(pkl_event.epics_parity==0):
                    histos["h_nPixels_even"].Fill(avgnpix)
                    histos["h_nPixels_full_even"].Fill(avgnpix)
                else:
                    histos["h_nPixels_odd"].Fill(avgnpix)
                    histos["h_nPixels_full_odd"].Fill(avgnpix)
            if(len(pkl_event.nclusters)==len(cfg["detectors"])):
                if(pkl_event.epics_parity==0):
                    histos["h_nClusters_full_even"].Fill(avgncls)
                else:
                    histos["h_nClusters_full_odd"].Fill(avgncls)
        else:
            if(len(pkl_event.npixels)==len(cfg["detectors"])):
                histos["h_nPixels_shuttered"].Fill(avgnpix)
                histos["h_nPixels_full_shuttered"].Fill(avgnpix)
            if(len(pkl_event.nclusters)==len(cfg["detectors"])):
                histos["h_nClusters_full_shuttered"].Fill(avgncls)


        ### some counters
        tracks_triggers_dict["all"]["trgs"]["all"] += 1
        tracks_triggers_dict["all"]["pix"]["all"]  += avgnpix
        tracks_triggers_dict["all"]["cls"]["all"]  += avgncls
        if(iseven):
            tracks_triggers_dict["even"]["trgs"]["all"] += 1
            tracks_triggers_dict["even"]["pix"]["all"]  += avgnpix
            tracks_triggers_dict["even"]["cls"]["all"]  += avgncls
        else:
            tracks_triggers_dict["odd"]["trgs"]["all"] += 1
            tracks_triggers_dict["odd"]["pix"]["all"]  += avgnpix
            tracks_triggers_dict["odd"]["cls"]["all"]  += avgncls
        self.ntrigs_actual += 1
        self.nevents += 1
        histos["hTriggers"].Fill(0.5)
        histos["hTriggersParity"].Fill(0.5)


        ### counters
        counters.counters_x_trg.append( pkl_event.trigger )
        counters.append_global_counters()
        icounter = len(counters.counters_x_trg)-1


        ### skip bad triggers...
        if((cfg["runtype"]=="beam" and cfg["checkbadtriggers"]) and (int(pkl_event.trigger) in badtriggers)):
            self.nbadtrigs_actual += 1
            print(f"Skipping bad trigger: {int(pkl_event.trigger)}")
            return
        histos["hTriggers"].Fill(1.5)
        histos["hTriggersParity"].Fill(1.5) ### good
        if(pkl_event.epics_shutter!=0):
            histos["hTriggersParity"].Fill(2.5) ## non-shuttered
            if(pkl_event.epics_parity==0): histos["hTriggersParity"].Fill(3.5) ## non-shuttered even
            else:                          histos["hTriggersParity"].Fill(4.5) ## non-shuttered odd

        ### count tracks per actual triggers
        trkpertrg["Good"].append(0)
        trkpertrg["Acceptance"].append(0)
        trkpertrg["Selected"].append(0)
        trkpertrg["Butterfly"].append(0)
        itrgcount = len(trkpertrg["Good"])-1


        tracks_triggers_dict["all"]["trgs"]["good"] += 1
        tracks_triggers_dict["all"]["pix"]["good"]  += avgnpix
        tracks_triggers_dict["all"]["cls"]["good"]  += avgncls
        if(iseven):
            tracks_triggers_dict["even"]["trgs"]["good"] += 1
            tracks_triggers_dict["even"]["pix"]["good"]  += avgnpix
            tracks_triggers_dict["even"]["cls"]["good"]  += avgncls
        else:
            tracks_triggers_dict["odd"]["trgs"]["good"] += 1
            tracks_triggers_dict["odd"]["pix"]["good"]  += avgnpix
            tracks_triggers_dict["odd"]["cls"]["good"]  += avgncls


        ### check errors
        if(not cfg["isMC"] and not ispreproc):
            if(len(pkl_event.errors)!=len(cfg["detectors"])): return
            nErrors = 0
            for det in cfg["detectors"]: nErrors += len(pkl_event.errors[det])
            if(nErrors>0): return


        ### check pixels
        n_pixels = 0
        nactivelayers = np.zeros(cfg["layers"], dtype=int)
        for det in cfg["detectors"]:
            if(det not in pkl_event.npixels):
                if(cfg["runtype"]!="cosmics"):
                    print(f"problem in trigger {pkl_event.trigger} --> {det} not found in pkl_event.npixels. Skipping.")
                break
            npix = pkl_event.npixels[det]
            tdm = cfg["det2tdm"][det]
            ### a tandem layer holds more than one chip, so mark it active if ANY of
            ### them fired. a plain assignment lets the last chip unmark the layer.
            if(npix>0): nactivelayers[tdm] = 1
            n_pixels += npix
        pass_pixels = (sum(nactivelayers)==cfg["layers"])
        counters.set_global_counter("Pixels/layer",icounter,n_pixels/Ndet)
        if(not pass_pixels): return


        ### check clusters
        n_clusters = 0
        nactivelayers = np.zeros(cfg["layers"], dtype=int)
        for det in cfg["detectors"]:
            ncls = pkl_event.nclusters[det]
            tdm = cfg["det2tdm"][det]
            ### same here: any chip of the tandem layer is enough
            if(ncls>0): nactivelayers[tdm] = 1
            n_clusters += ncls
        pass_clusters = (sum(nactivelayers)==cfg["layers"])
        counters.set_global_counter("Clusters/layer",icounter,n_clusters/Ndet)
        if(not pass_clusters): return


        histos["h_nTunnels"     ].Fill(pkl_event.ntunnels)
        histos["h_nTunnels_log" ].Fill(pkl_event.ntunnels)
        histos["h_nTunnels_full"].Fill(pkl_event.ntunnels)
        histos["h_nTunnels_mid" ].Fill(pkl_event.ntunnels)
        histos["h_nTunnels_zoom"].Fill(pkl_event.ntunnels)


        ### check seeds
        n_seeds = len(pkl_event.seeds)
        counters.set_global_counter("Track Seeds",icounter,n_seeds)
        histos["h_nSeeds"     ].Fill(n_seeds)
        histos["h_nSeeds_log" ].Fill(n_seeds)
        histos["h_nSeeds_full"].Fill(n_seeds)
        histos["h_nSeeds_mid" ].Fill(n_seeds)
        histos["h_nSeeds_zoom"].Fill(n_seeds)
        if(n_seeds==0): return


        ### check tracks
        n_tracks = len(pkl_event.tracks)
        if(n_tracks==0): return


        good_tracks = []
        acceptance_tracks = []
        for track in pkl_event.tracks:
            cerr.check_track(track) ### the stored chi2/dof must come from the hit errors of this config (utils.clserr_x/y), as the pulls below
            fill_track_type(cfg,histos["hTrkTypes_all"],track) ### every reconstructed track, before the cuts
            # #############
            # ### test ####
            # print(f"eventid={ievt}: trigger={pkl_event.trigger}")
            # print(f"   track:")
            # for det in track.detectors:
            #     print(f"      {det}: clsid={track.trkcls[det].CID}: x={track.trkcls[det].xTmm:.3f}, y={track.trkcls[det].yTmm:.3f}, z={track.trkcls[det].zTmm:.3f}")
            # #############


            #####################################
            ### first require successful fit ####
            #####################################
            if(not track.success): continue


            ##################################
            ### first require max cluster ####
            ##################################
            if(track.maxcls>cfg["cut_maxcls"]): continue


            # #####################
            # ### pixel ROI cut ###
            # #####################
            # inROI = True
            # for det in cfg["detectors"]:
            #     for pix in track.trkcls[det].pixels:
            #         # print(f"{det}: pix={pix.x,pix.y}")
            #         if(pix.x<cfg["cut_ROI_xmin"] or pix.x>cfg["cut_ROI_xmax"]): inROI = False
            #         if(pix.y<cfg["cut_ROI_ymin"] or pix.y>cfg["cut_ROI_ymax"]): inROI = False
            #         if(not inROI): break
            #     if(not inROI): break
            # if(not inROI): continue


            histos["h_MLE_theta1_logx_before_cuts"].Fill(math.sqrt(track.theta2))
            histos["h_MLE_theta2_logx_before_cuts"].Fill(track.theta2)
            histos["h_MLE_theta1_linx_before_cuts"].Fill(math.sqrt(track.theta2))
            histos["h_MLE_theta2_linx_before_cuts"].Fill(track.theta2)


            ### fill some quantities
            if(track.chi2ndof<=cfg["cut_chi2dof_max"] and track.chi2ndof>=cfg["cut_chi2dof_min"] and sel.geoacc(track)): ##TODO: missing the shared hits cut here...
                histos["h_MLE_theta1_logx_after_cuts"].Fill(math.sqrt(track.theta2))
                histos["h_MLE_theta2_logx_after_cuts"].Fill(track.theta2)
                histos["h_MLE_theta1_linx_after_cuts"].Fill(math.sqrt(track.theta2))
                histos["h_MLE_theta2_linx_after_cuts"].Fill(track.theta2)

                histos["hChi2DoF_alowshrcls"].Fill(track.chi2ndof)
                histos["hChi2DoF_full_alowshrcls"].Fill(track.chi2ndof)
                histos["hChi2DoF_lrg_alowshrcls"].Fill(track.chi2ndof)
                histos["hChi2DoF_mid_alowshrcls"].Fill(track.chi2ndof)
                histos["hChi2DoF_zoom_alowshrcls"].Fill(track.chi2ndof)
                histos["hChi2DoF_small_alowshrcls"].Fill(track.chi2ndof)

                histos["hChi2_alowshrcls"].Fill(track.chisq)
                histos["hChi2_full_alowshrcls"].Fill(track.chisq)
                histos["hChi2_mid_alowshrcls"].Fill(track.chisq)
                histos["hChi2_zoom_alowshrcls"].Fill(track.chisq)
                histos["hChi2_small_alowshrcls"].Fill(track.chisq)

                ### the chips the track actually used, ordered along z. a tandem layer
                ### gives one of its chips, so ALPIDE_0..4 are not necessarily the ones.
                trkdets = sorted(track.detectors, key=lambda d: track.trkcls[d].zTnoGmm)
                for i in range(len(trkdets)-1):
                    d0,d1 = trkdets[i],trkdets[i+1]
                    histos["h_cls_absdx"].Fill(abs(track.trkcls[d1].xTnoGmm-track.trkcls[d0].xTnoGmm))
                    histos["h_cls_absdy"].Fill(abs(track.trkcls[d1].yTnoGmm-track.trkcls[d0].yTnoGmm))

                loo = fitter.loo_track(track) ### leave-one-out residuals of all hits (variance lvx,lvy of the prediction), once per track
                for det in cfg["detectors"]:
                    if(det not in track.detectors): continue

                    histos[f"h_cls_occ_2D_{det}"].Fill(track.trkcls[det].xTnoGmm,track.trkcls[det].yTnoGmm)
                    xTnoG,yTnoG,zTnoG = geo.track_at_det_noG(det,track.params)
                    histos[f"h_trk_occ_2D_{det}"].Fill(xTnoG,yTnoG)

                    dx,dy,lvx,lvy = loo[det] ### leave-one-out: the track predicted from the OTHER planes minus the cluster (mle_fit.loo_track)
                    histos["h_residual_alowshrcls_x_sml_inc"].Fill(dx)
                    histos["h_residual_alowshrcls_x_mid_inc"].Fill(dx)
                    histos["h_residual_alowshrcls_x_ful_inc"].Fill(dx)
                    histos["h_residual_alowshrcls_y_sml_inc"].Fill(dy)
                    histos["h_residual_alowshrcls_y_mid_inc"].Fill(dy)
                    histos["h_residual_alowshrcls_y_ful_inc"].Fill(dy)
                    histos["h_response_alowshrcls_x_sml_inc"].Fill(dx/np.sqrt(cerr.x(track.trkcls[det])**2+lvx))
                    histos["h_response_alowshrcls_x_ful_inc"].Fill(dx/np.sqrt(cerr.x(track.trkcls[det])**2+lvx))
                    histos["h_response_alowshrcls_y_sml_inc"].Fill(dy/np.sqrt(cerr.y(track.trkcls[det])**2+lvy))
                    histos["h_response_alowshrcls_y_ful_inc"].Fill(dy/np.sqrt(cerr.y(track.trkcls[det])**2+lvy))
                    histos[f"h_dx_vs_x_alowshrcls_{det}"].Fill(xTnoG,dx); histos[f"h_dx_vs_y_alowshrcls_{det}"].Fill(yTnoG,dx)
                    histos[f"h_dy_vs_x_alowshrcls_{det}"].Fill(xTnoG,dy); histos[f"h_dy_vs_y_alowshrcls_{det}"].Fill(yTnoG,dy)
                    histos[f"h_dx_vs_mx_alowshrcls_{det}"].Fill(track.params[1],dx); histos[f"h_dx_vs_my_alowshrcls_{det}"].Fill(track.params[3],dx)
                    histos[f"h_dy_vs_mx_alowshrcls_{det}"].Fill(track.params[1],dy); histos[f"h_dy_vs_my_alowshrcls_{det}"].Fill(track.params[3],dy)

                    histos[f"h_residual_alowshrcls_x_sml_{det}"].Fill(dx)
                    histos[f"h_residual_alowshrcls_x_mid_{det}"].Fill(dx)
                    histos[f"h_residual_alowshrcls_x_ful_{det}"].Fill(dx)
                    histos[f"h_residual_alowshrcls_y_sml_{det}"].Fill(dy)
                    histos[f"h_residual_alowshrcls_y_mid_{det}"].Fill(dy)
                    histos[f"h_residual_alowshrcls_y_ful_{det}"].Fill(dy)
                    histos[f"h_response_alowshrcls_x_sml_{det}"].Fill(dx/np.sqrt(cerr.x(track.trkcls[det])**2+lvx))
                    histos[f"h_response_alowshrcls_x_ful_{det}"].Fill(dx/np.sqrt(cerr.x(track.trkcls[det])**2+lvx))
                    histos[f"h_response_alowshrcls_y_sml_{det}"].Fill(dy/np.sqrt(cerr.y(track.trkcls[det])**2+lvy))
                    histos[f"h_response_alowshrcls_y_ful_{det}"].Fill(dy/np.sqrt(cerr.y(track.trkcls[det])**2+lvy))

                    histos[f"h_residual_zeroshrcls_dx_vs_x_{det}"].Fill(xTnoG,dx)
                    histos[f"h_residual_zeroshrcls_dx_vs_y_{det}"].Fill(yTnoG,dx)
                    histos[f"h_residual_zeroshrcls_dy_vs_x_{det}"].Fill(xTnoG,dy)
                    histos[f"h_residual_zeroshrcls_dy_vs_y_{det}"].Fill(yTnoG,dy)

            # #################################################
            # ### refit the track if necessary
            # if(not isAlignedAtProd and isNon0Mislaignment):
            #     print(f"Note I'm doing a refit!!")
            #     track = refit(track)
            # ### will be the same if misalignment is 0
            # #################################################

            # dxarr = [abs(track.trkcls["ALPIDE_1"].xTnoGmm-track.trkcls["ALPIDE_0"].xTnoGmm),
            #          abs(track.trkcls["ALPIDE_2"].xTnoGmm-track.trkcls["ALPIDE_1"].xTnoGmm),
            #          abs(track.trkcls["ALPIDE_3"].xTnoGmm-track.trkcls["ALPIDE_2"].xTnoGmm),
            #          abs(track.trkcls["ALPIDE_4"].xTnoGmm-track.trkcls["ALPIDE_3"].xTnoGmm)
            #         ]
            # if(max(dxarr)>0.15): continue


            #########################
            ### then require chi2 ###
            #########################
            if(track.chi2ndof>cfg["cut_chi2dof_max"]): continue ### the chi2/dof window
            if(track.chi2ndof<cfg["cut_chi2dof_min"]): continue

            # if(weudaqout):
            #     if(track.chi2ndof<cfg["chi2dofalgn_min"]): continue
            #     if(track.chi2ndof>cfg["chi2dofalgn_max"]): continue
            good_tracks.append(track)
            self.ngodtrk += 1

            ### get the coordinates at extreme points in real space and after tilting the detector
            r0,rN,rW,rF,rD = geo.track_at_extremes(track.params)

            ### the y distance from y=0 in the dipole exit plane
            dExit = rD[1] if(rD is not None) else None   ### no dipole (the [DIPOLE] keys left out): no dipole-exit plane

            ### calculate the fit angles
            ### params = [p0x,p1x,p0y,p1y]
            newdir,newcnt = geo.global_alignment_to_line(track.direction,track.centroid)
            newpars = G.pars_from_centroid_and_direction(newcnt,newdir)
            # tan_theta_xz = track.params[1] ### the slope in xz
            # tan_theta_yz = track.params[3] ### the slope in yz
            tan_theta_xz = newpars[1] ### the slope in xz
            tan_theta_yz = newpars[3] ### the slope in yz
            thetaf_xz = math.atan(tan_theta_xz)
            thetaf_yz = math.atan(tan_theta_yz)

            thetaf_yz_labframe = math.atan( (rN[1]-r0[1])/(rN[2]-r0[2]) )
            thetaf_xz_labframe = math.atan( (rN[0]-r0[0])/(rN[2]-r0[2]) )

            ### MC truth comparison. these histograms were booked and drawn long ago but
            ### nothing ever filled them, because the fake-MC truth never reached the
            ### clusters. it does now, so fill them here: the reconstructed angles are
            ### right above, and the truth production point sits ON the dipole exit
            ### plane, so rD is directly comparable with the truth vertex.
            ### the truth-matching degree of THIS track, needed further down to split the
            ### dipole exit plots. -1 when there is no truth at all (data).
            nmatch = -1
            smatch = ""
            if(cfg["isMC"] and cfg["isFakeMC"]):
                nmatch,_ = truth_match_degree(track,len(cfg["detectors"]))
                smatch = "match5" if(nmatch==len(cfg["detectors"])) else "matchlo"
            if(cfg["isMC"] and cfg["isFakeMC"]):
                trs = [getattr(c,"truth",None) for c in track.trkcls.values()]
                trs = [t for t in trs if(t is not None and t["pid"]>=0)]
                if(len(trs)>0):
                    pidbest = collections.Counter(t["pid"] for t in trs).most_common(1)[0][0]
                    trk_tru = next(t for t in trs if(t["pid"]==pidbest))
                    if(trk_tru["thx"]!=0): histos["hTheta_xz_response"].Fill((thetaf_xz-trk_tru["thx"])/trk_tru["thx"])
                    if(trk_tru["thy"]!=0): histos["hTheta_yz_response"].Fill((thetaf_yz-trk_tru["thy"])/trk_tru["thy"])
                    if(rD is not None and trk_tru["vx"]!=0):  histos["hD_x_response"].Fill((rD[0]-trk_tru["vx"])/trk_tru["vx"])
                    if(rD is not None and trk_tru["vy"]!=0):  histos["hD_y_response"].Fill((rD[1]-trk_tru["vy"])/trk_tru["vy"])
                    ### the absolute residual, which is the one to read for x
                    if(rD is not None): histos[f"hD_x_resid_{smatch}"].Fill(rD[0]-trk_tru["vx"])
                    if(rD is not None): histos[f"hD_y_resid_{smatch}"].Fill(rD[1]-trk_tru["vy"])
                    if(rD is not None and trk_tru["vy"]!=0): histos[f"hD_y_response_{smatch}"].Fill((rD[1]-trk_tru["vy"])/trk_tru["vy"])
                    ### the truth angles of the particles that WERE reconstructed; the
                    ### "_all" versions are filled once per true particle further up, so
                    ### the ratio of the two is the tracking efficiency vs angle
                    histos["hTheta_xz_tru"].Fill(trk_tru["thx"])
                    histos["hTheta_yz_tru"].Fill(trk_tru["thy"])
                    ### and the ones overlaid on the angle/momentum pages
                    histos["hThetaf_yz_tru"].Fill(trk_tru["thy"])
                    histos["hPf_tru"].Fill(trk_tru["E"])
                    histos["hPf_small_tru"].Fill(trk_tru["E"])
                    histos["hPf_zoom_tru"].Fill(trk_tru["E"])


            ### fill histos before cuts
            if(rF is not None): histos["hF_before_cuts"].Fill(rF[0],rF[1])
            if(rD is not None): histos["hD_before_cuts"].Fill(rD[0],rD[1])
            if(rD is not None): histos["hD_before_cuts_coarse"].Fill(rD[0],rD[1])
            if(smatch and rD is not None): histos[f"hD_before_cuts_{smatch}"].Fill(rD[0],rD[1])
            histos["h_trk_x0_before_cuts"].Fill(r0[0])
            histos["h_trk_x0_vs_y0_before_cuts"].Fill(r0[0],r0[1])
            if(pkl_event.epics_shutter!=0 and rD is not None):
                if(pkl_event.epics_parity==0): histos["hD_before_cuts_even"].Fill(rD[0],rD[1])
                else:                          histos["hD_before_cuts_odd"].Fill(rD[0],rD[1])
            if(rD is not None): histos["hD_zoomin_before_cuts"].Fill(rD[0],rD[1])
            if(rD is not None): histos["hD_zoomout_before_cuts"].Fill(rD[0],rD[1])
            if(rW is not None): histos["hW_before_cuts"].Fill(rW[0],rW[1])   ### no window (WORLD.world_*Window*): nothing
            histos["hTheta_xz_before_cuts"].Fill(thetaf_xz)
            histos["hTheta_yz_before_cuts"].Fill(thetaf_yz)

            arr_theta_xz.append(thetaf_xz)
            arr_theta_yz.append(thetaf_yz)

            histos["hTheta_xz_labframe_before_cuts"].Fill(thetaf_xz_labframe)
            histos["hTheta_yz_labframe_before_cuts"].Fill(thetaf_yz_labframe)

            self.nalltrk += 1

            ########################################
            ### require pointing cuts and others ###
            ### as defined in the [CUTS] section ###
            ### of the config file #################
            ########################################
            if(not sel.geoacc(track)): continue

            ### the angle in y-z calculated from d_exit
            thetad_yz = 2.*math.atan(dExit*mm2m/LB)              if(hasdipole) else 0
            ### the angle in y-z calculated from the tilted detector extremes
            thetar_yz = math.atan( (rN[1]-r0[1])/(rN[2]-r0[2]) ) if(cfg["runtype"]!="cosmics") else 0

            ### the momentum magnitudes
            pf = get_pz_from_fit(thetaf_yz,B,LB)           if(hasdipole) else 0
            pd = (0.3 * B * LB)/math.sin( thetad_yz ) if(hasdipole) else 0
            pr = (0.3 * B * LB)/math.sin( thetar_yz ) if(hasdipole) else 0

            ### theta_yz passing:
            arr_theta_yz_pass.append(thetaf_yz)

            histos["hThetad_vs_thetaf"].Fill(thetaf_yz,thetad_yz)
            histos["hThetar_vs_thetaf"].Fill(thetaf_yz,thetar_yz)

            if(dExit is not None): histos["hPf_vs_dExit"].Fill(dExit,pf)
            if(dExit is not None): histos["hPd_vs_dExit"].Fill(dExit,pd)
            if(dExit is not None): histos["hPr_vs_dExit"].Fill(dExit,pr)

            histos["hPf_vs_thetaf"].Fill(thetaf_yz,pf)
            histos["hPd_vs_thetad"].Fill(thetad_yz,pd)
            histos["hPr_vs_thetar"].Fill(thetar_yz,pr)

            if(dExit is not None): histos["hDexit_vs_thetaf"].Fill(thetaf_yz,dExit)
            if(dExit is not None): histos["hDexit_vs_thetad"].Fill(thetad_yz,dExit)
            if(dExit is not None): histos["hDexit_vs_thetar"].Fill(thetar_yz,dExit)

            if(rF is not None): histos["hF_after_cuts"].Fill(rF[0],rF[1])
            if(rD is not None): histos["hD_after_cuts"].Fill(rD[0],rD[1])
            if(rD is not None): histos["hD_after_cuts_coarse"].Fill(rD[0],rD[1])
            if(smatch and rD is not None): histos[f"hD_after_cuts_{smatch}"].Fill(rD[0],rD[1])
            if(rD is not None): histos["hD_zoomin_after_cuts"].Fill(rD[0],rD[1])
            rWall = geo.global_alignment_to_point( list(G.line(zELIwall,track.params)) )
            histos["hD_ELI_wall"].Fill(rWall[0],rWall[1])
            if(rD is not None): histos["hD_zoomout_after_cuts"].Fill(rD[0],rD[1])
            if(rW is not None): histos["hW_after_cuts"].Fill(rW[0],rW[1])

            histos["hThetaf_yz"].Fill(thetaf_yz)
            histos["hThetad_yz"].Fill(thetad_yz)
            histos["hThetar_yz"].Fill(thetar_yz)

            histos["hTheta_xz_after_cuts"].Fill(thetaf_xz)
            histos["hTheta_yz_after_cuts"].Fill(thetaf_yz)

            histos["hTheta_xz_labframe_after_cuts"].Fill(thetaf_xz_labframe)
            histos["hTheta_yz_labframe_after_cuts"].Fill(thetaf_yz_labframe)

            if(dExit is not None): histos["hdExit"].Fill(dExit)

            if(pkl_event.epics_shutter!=0):
                if(pkl_event.epics_parity==0): histos["h_MLE_theta1_logx_after_cuts_even"].Fill(math.sqrt(track.theta2))
                else:                          histos["h_MLE_theta1_logx_after_cuts_odd"].Fill(math.sqrt(track.theta2))
                if(pkl_event.epics_parity==0): histos["h_MLE_theta2_logx_after_cuts_even"].Fill(track.theta2)
                else:                          histos["h_MLE_theta2_logx_after_cuts_odd"].Fill(track.theta2)

            if(pf>0):
                histos["hPf"].Fill(pf)
                histos["hPf_small"].Fill(pf)
                histos["hPf_zoom"].Fill(pf)
            if(pd>0):
                histos["hPd"].Fill(pd)
                histos["hPd_small"].Fill(pd)
                histos["hPd_zoom"].Fill(pd)
            if(pr>0):
                histos["hPr"].Fill(pr)
                histos["hPr_small"].Fill(pr)
                histos["hPr_zoom"].Fill(pr)

            acceptance_tracks.append(track)
            self.nacctrk += 1

            # TODO: FOR PRINTING THE CLUSTERS FOR THE HOUGH-TRANSFORM ILLUSTRATIVE PLOT
            # for det in track.detectors:
            #     print(f'"{det}": ({track.trkcls[det].xTnoGmm},{track.trkcls[det].yTnoGmm},{track.trkcls[det].zTnoGmm}),')

        ###################
        ### end of loop ###
        ###################


        ### the graph of the good tracks
        counters.set_global_counter("Good Tracks",icounter,len(good_tracks))

        ### first resolve inside each tunnel, then between tunnels:
        ### a tunnel that held >1 cluster on some layer gives several seeds of the same road,
        ### so keep just its best chi2 track before looking at clusters shared across tunnels
        tunnel_tracks = acceptance_tracks if(cfg["cut_allow_multiple_trks_per_tunnel"]) else keep_best_chi2_track_per_tunnel(acceptance_tracks)
        ### check for overlaps
        selected_tracks = resolve_shared_clusters(tunnel_tracks,cfg)
        # if(len(selected_tracks)!=len(acceptance_tracks)): print(f"nacc:{len(acceptance_tracks)} --> nsel={len(selected_tracks)}")
        self.nseltrk += len(selected_tracks)

        histos["h_nTracks"     ].Fill(len(selected_tracks))
        histos["h_nTracks_log" ].Fill(len(selected_tracks))
        histos["h_nTracks_full"].Fill(len(selected_tracks))
        histos["h_nTracks_mid" ].Fill(len(selected_tracks))
        histos["h_nTracks_zoom"].Fill(len(selected_tracks))
        nselected = len(selected_tracks)

        ### the dark-current BDT (CUTS.cut_bdt): the selected tracks with a score at most the working point's threshold
        bdt_score = {}
        if(self.bdt is not None):
            for trk,score in zip(selected_tracks,self.bdt.scores(selected_tracks,pkl_event.trigger,geo)): bdt_score[id(trk)] = score
            selected_tracks = [trk for trk in selected_tracks if bdt_score[id(trk)]<=self.bdt.threshold]
            self.nbdttrk += len(selected_tracks)


        ### split here to tracks in/out the butterfly cut
        butterfly_tracks_mask = []
        n_butterfly_tracks = 0
        for track in selected_tracks:
            pass_butterfly = True
            if(cfg["cut_RoI_btrfly"]): pass_butterfly = sel.butterfly(track)
            butterfly_tracks_mask.append( pass_butterfly )
            n_butterfly_tracks += pass_butterfly
            ### fill the track occupancies after the cuts
            if(pass_butterfly):
                if(pkl_event.epics_shutter!=0 and geo.has_dipole):
                    _,_,_,_,rD = geo.track_at_extremes(track.params)
                    if(pkl_event.epics_parity==0): histos["hD_after_cuts_even"].Fill(rD[0],rD[1])
                    else:                          histos["hD_after_cuts_odd"].Fill(rD[0],rD[1])
                loo = fitter.loo_track(track) ### leave-one-out residuals of all hits (variance lvx,lvy of the prediction), once per track
                for det in cfg["detectors"]:
                    if(det not in track.detectors): continue
                    histos[f"h_cls_occ_2D_{det}_after_cuts"].Fill(track.trkcls[det].xTnoGmm,track.trkcls[det].yTnoGmm)
                    xTnoG,yTnoG,zTnoG = geo.track_at_det_noG(det,track.params)
                    histos[f"h_trk_occ_2D_{det}_after_cuts"].Fill(xTnoG,yTnoG)
                    dx,dy,lvx,lvy = loo[det] ### leave-one-out: the track predicted from the OTHER planes minus the cluster (mle_fit.loo_track)
                    histos[f"h_dx_vs_x_zeroshrcls_{det}"].Fill(xTnoG,dx); histos[f"h_dx_vs_y_zeroshrcls_{det}"].Fill(yTnoG,dx)
                    histos[f"h_dy_vs_x_zeroshrcls_{det}"].Fill(xTnoG,dy); histos[f"h_dy_vs_y_zeroshrcls_{det}"].Fill(yTnoG,dy)
                    histos[f"h_dx_vs_mx_zeroshrcls_{det}"].Fill(track.params[1],dx); histos[f"h_dx_vs_my_zeroshrcls_{det}"].Fill(track.params[3],dx)
                    histos[f"h_dy_vs_mx_zeroshrcls_{det}"].Fill(track.params[1],dy); histos[f"h_dy_vs_my_zeroshrcls_{det}"].Fill(track.params[3],dy)
                histos["h_nIntersectionsPerTrack"].Fill(track.nintersections if(hasattr(track,"nintersections")) else -1)


        ##############################################################################
        ### fill the last counter ####################################################
        counters.set_global_counter("Selected Tracks",icounter,n_butterfly_tracks) ###
        ##############################################################################
        histos["h_nTracks_btrfly"     ].Fill(n_butterfly_tracks)
        histos["h_nTracks_btrfly_log" ].Fill(n_butterfly_tracks)
        histos["h_nTracks_btrfly_full"].Fill(n_butterfly_tracks)
        histos["h_nTracks_btrfly_mid" ].Fill(n_butterfly_tracks)
        histos["h_nTracks_btrfly_zoom"].Fill(n_butterfly_tracks)

        if(n_butterfly_tracks>0):
            if(pkl_event.epics_shutter!=0):
                if(pkl_event.epics_parity==0): histos["h_nTracks_btrfly_even"].Fill(n_butterfly_tracks)
                else:                          histos["h_nTracks_btrfly_odd"].Fill(n_butterfly_tracks)
            else:
                histos["h_nTracks_btrfly_shuttered"].Fill(n_butterfly_tracks)


        self.nbtrtrk += n_butterfly_tracks


        for itrk,trk in enumerate(selected_tracks):
            trk_in_btrfly = 1 if(butterfly_tracks_mask[itrk]) else 0
            epics_shutter = 1 if(pkl_event.epics_shutter==0)  else 0

            ### calculate the fit angles, params = [p0x,p1x,p0y,p1y]
            r0,rN,rW,rF,rD = geo.track_at_extremes(trk.params)
            histos["h_trk_x0_after_cuts"].Fill(r0[0])
            newdir,newcnt = geo.global_alignment_to_line(trk.direction,trk.centroid)
            newpars = G.pars_from_centroid_and_direction(newcnt,newdir)
            tan_theta_xz = newpars[1] ### the slope in xz
            tan_theta_yz = newpars[3] ### the slope in yz
            thetaf_xz = math.atan(tan_theta_xz)
            thetaf_yz = math.atan(tan_theta_yz)
            ###
            trk_x0 = r0[0]
            trk_y0 = r0[1]
            trk_x5 = rN[0]
            trk_y5 = rN[1]
            trk_xD = rD[0] if(rD is not None) else float("nan")
            trk_yD = rD[1] if(rD is not None) else float("nan")
            ###
            ### same here: index the layers by z along the track, not by chip name
            trkdets = sorted(trk.detectors, key=lambda d: trk.trkcls[d].zTnoGmm)
            trk_clspos = {}
            for i,d in enumerate(trkdets):
                trk_clspos[f"trk_xClsLyr{i}"] = trk.trkcls[d].x
                trk_clspos[f"trk_yClsLyr{i}"] = trk.trkcls[d].y
            ### no SLAC accelerator feed means acceleratordata is None
            accel = pkl_event.acceleratordata if(cfg["detevtlib"]!="20250223") else None
            trk_data = {
                "eudaq_run_num":runnum,
                "eudaq_trigger":pkl_event.trigger,
                "eudaq_ts_begin":pkl_event.timestamp_bgn,
                "eudaq_ts_end":pkl_event.timestamp_end,
                "track":trk,
                "track_index":itrk,
                "trk_in_btrfly":trk_in_btrfly,
                "trk_chi2ndof":trk.chi2ndof,
                **trk_clspos,
                "trk_xLayer0":trk_x0,
                "trk_yLayer0":trk_y0,
                "trk_xLayer5":trk_x5,
                "trk_yLayer5":trk_y5,
                "trk_xDipole":trk_xD,
                "trk_yDipole":trk_yD,
                "trk_theta_xz":thetaf_xz,
                "trk_theta_yz":thetaf_yz,
                "bpm_3156_x":accel.bpm_pb_3156_x if(accel is not None) else -1,
                "bpm_3156_y":accel.bpm_pb_3156_y if(accel is not None) else -1,
                "bpm_3156":accel.bpm_pb_3156     if(accel is not None) else -1,
                "bpm_3218_x":accel.bpm_q0_3218_x if(accel is not None) else -1,
                "bpm_3218_y":accel.bpm_q0_3218_y if(accel is not None) else -1,
                "bpm_3218":accel.bpm_q0_3218     if(accel is not None) else -1,
                "bpm_3265_x":accel.bpm_q1_3265_x if(accel is not None) else -1,
                "bpm_3265_y":accel.bpm_q1_3265_y if(accel is not None) else -1,
                "bpm_3265":accel.bpm_q1_3265     if(accel is not None) else -1,
                "bpm_3315_x":accel.bpm_q2_3315_x if(accel is not None) else -1,
                "bpm_3315_y":accel.bpm_q2_3315_y if(accel is not None) else -1,
                "bpm_3315":accel.bpm_q2_3315     if(accel is not None) else -1,
                "epics_pulseid":pkl_event.epics_pulseid              if(cfg["detevtlib"]!="20250223") else -1,
                "epics_realpid":pkl_event.epics_realpid              if(cfg["detevtlib"]!="20250223") else -1,
                "epics_parity":pkl_event.epics_parity                if(cfg["detevtlib"]!="20250223") else -1,
                "epics_shutter":epics_shutter                        if(cfg["detevtlib"]!="20250223") else -1,
                "epics_time_s":int(pkl_event.epics_time_s)           if(cfg["detevtlib"]!="20250223") else -1,
                "epics_time_ns":int(pkl_event.epics_time_ns)         if(cfg["detevtlib"]!="20250223") else -1,
                "epics_run_num":pkl_event.epics_run_num              if(cfg["detevtlib"]!="20250223") else -1
            }
            if(self.bdt is not None): trk_data["trk_bdt_score"] = bdt_score[id(trk)]
            pickle.dump(trk_data,fpkltrks,protocol=pickle.HIGHEST_PROTOCOL)
            fill_track_type(cfg,histos["hTrkTypes_sel"],trk) ### the tracks after the cuts, as written to the alltrks pickle


        ### event displays
        if(cfg["plot_offline_evtdisp"] and len(good_tracks)>0):
            fevtdisplayname = str(self.paths.display_page(pkl_event.trigger, "offline"))
            ### the window and the beampipe are E320 hardware, so only draw them for E320 data (and when the config has them),
            ### and not for cosmics (the user, 25 Dec 2026)
            beamline = cfg["beam_line"] and cfg["runtype"]!="cosmics"
            showwin, showpip = beamline and geo.has_window, beamline and geo.has_pipe
            shot_type = ""
            if(pkl_event.epics_shutter!=0):
                if(pkl_event.epics_parity==0): shot_type = "EVEN PULSEID"
                else:                          shot_type = "ODD PULSEID"
            else: shot_type = "SHUTTERED"
            ### the clusters on no drawn track in gray, if asked for and if the reco kept them (saveprimitive_clusters)
            allcls = (cfg["plot_evtdisp_allcls"] and len(pkl_event.clusters)>0)
            if(cfg["plot_evtdisp_allcls"] and not allcls and not self.warned_allcls):
                print("WARNING: plot_evtdisp_allcls=1 but the event files hold only the track clusters: rerun `wtracker reco` with RUN.saveprimitive_clusters = true to draw the others.")
                self.warned_allcls = True
            ### the interactive html page (the event's own cluster counts go in, for the list's filters)
            self.display.plot_event_3d(pkl_event.meta.run,pkl_event.meta.start,pkl_event.meta.dur,pkl_event.trigger,fevtdisplayname,pkl_event.clusters,pkl_event.tracks,chi2threshold=cfg["cut_chi2dof_max"],showtrkcls=True,showallcls=allcls,showwindow=showwin,showpipe=showpip,ismultiproc=False,shot_type=shot_type,jsmode=cfg["plot_offline_evtdisp_directoryORinline"],nclusters=pkl_event.nclusters)


        ### the Hough space (for the tunnel widths). the axes are uniform, so keep just
        ### (nbins,min,max) per axis and do the binning arithmetically. these used to be two
        ### TH2D made and freed for every event, which is 2MB each at 500 bins but 50MB at 2500.
        hs = pkl_event.hough_space
        ax_thetax = (hs["zx_xbins"],hs["zx_xmin"],hs["zx_xmax"])
        ax_rhox   = (hs["zx_ybins"],hs["zx_ymin"],hs["zx_ymax"])
        ax_thetay = (hs["zy_xbins"],hs["zy_xmin"],hs["zy_xmax"])
        ax_rhoy   = (hs["zy_ybins"],hs["zy_ymin"],hs["zy_ymax"])

        ### count selected tracks
        tracks_triggers_dict["all"]["trks"]              += len(selected_tracks)
        if(iseven): tracks_triggers_dict["even"]["trks"] += len(selected_tracks)
        else:       tracks_triggers_dict["odd"]["trks"]  += len(selected_tracks)

        ### count butterfly tracks
        tracks_triggers_dict["all"]["btrfly"]              += n_butterfly_tracks
        if(iseven): tracks_triggers_dict["even"]["btrfly"] += n_butterfly_tracks
        else:       tracks_triggers_dict["odd"]["btrfly"]  += n_butterfly_tracks



        #################################
        ### plot some selected tracks ###
        #################################
        for itrk,track in enumerate(selected_tracks):
            ##################################################
            ### keep only the tracks passing the butterfly ###
            if(not butterfly_tracks_mask[itrk]): continue ####
            ##################################################

            ###########################
            ### fill the eudaq tree ###
            ###########################
            if(weudaqout):
                self.nweudaqtrks += 1
                # print(f"Trigger[{pkl_event.trigger}]: trk[{itrk}] chi2={track.chi2ndof}")
                for det in track.detectors:
                    stvid = cfg["det2stvchp"][det][0]
                    chpid = cfg["det2stvchp"][det][1]
                    eudaq_event.st_ev_buffer[stvid].ch_ev_buffer.push_back( ROOT.chip() )
                    ichip = eudaq_event.st_ev_buffer[stvid].ch_ev_buffer.size()-1
                    eudaq_event.st_ev_buffer[stvid].ch_ev_buffer[ichip].chip_id = int(chpid)
                    trkpixels = []
                    for pixel in track.trkcls[det].pixels:
                        eudaq_event.st_ev_buffer[stvid].ch_ev_buffer[ichip].hits.push_back( ROOT.pixel() )
                        ihit = eudaq_event.st_ev_buffer[stvid].ch_ev_buffer[ichip].hits.size()-1
                        eudaq_event.st_ev_buffer[stvid].ch_ev_buffer[ichip].hits[ihit].ix = pixel.x
                        eudaq_event.st_ev_buffer[stvid].ch_ev_buffer[ichip].hits[ihit].iy = pixel.y
                        trkpixels.append([pixel.x,pixel.y])
                    # print(f"itrk[{itrk}]: chpid={chpid} --> trkpixels={trkpixels}")
            ###########################

            ### check relative parameter errors
            for i in range(len(track.params)):
                parrelerr = abs(track.paramerr[i]/track.params[i])*100
                # print(f"[{i}] {parrelerr:.1f}")
                # if(parrelerr>100): parrelerr = 100
                histos[f"hParRelErr_{i}"].Fill(parrelerr)


            if(pkl_event.epics_shutter!=0):
                if(pkl_event.epics_parity==0):
                    histos["hChi2DoF_zeroshrcls_even"].Fill(track.chi2ndof)
                    histos["hChi2DoF_small_zeroshrcls_even"].Fill(track.chi2ndof)
                else:
                    histos["hChi2DoF_zeroshrcls_odd"].Fill(track.chi2ndof)
                    histos["hChi2DoF_small_zeroshrcls_odd"].Fill(track.chi2ndof)
            else:
                histos["hChi2DoF_zeroshrcls_shuttered"].Fill(track.chi2ndof)
                histos["hChi2DoF_small_zeroshrcls_shuttered"].Fill(track.chi2ndof)


            histos["hChi2DoF_zeroshrcls"].Fill(track.chi2ndof)
            histos["hChi2DoF_full_zeroshrcls"].Fill(track.chi2ndof)
            histos["hChi2DoF_lrg_zeroshrcls"].Fill(track.chi2ndof)
            histos["hChi2DoF_mid_zeroshrcls"].Fill(track.chi2ndof)
            histos["hChi2DoF_zoom_zeroshrcls"].Fill(track.chi2ndof)
            histos["hChi2DoF_small_zeroshrcls"].Fill(track.chi2ndof)

            ### truth-matching degree, filled on the SAME tracks as the chi2/dof above so
            ### the two peaks can be compared track by track
            if(cfg["isMC"] and cfg["isFakeMC"] and "hTrkMatch" in histos):
                nmatch,_ = truth_match_degree(track,len(cfg["detectors"]))
                histos["hTrkMatch"].Fill(nmatch)
                histos["hTrkMatch_vs_chi2dof_lrg" ].Fill(track.chi2ndof,nmatch)
                histos["hTrkMatch_vs_chi2dof_mid" ].Fill(track.chi2ndof,nmatch)
                histos["hTrkMatch_vs_chi2dof_zoom"].Fill(track.chi2ndof,nmatch)
                histos[f"hChi2DoF_lrg_match{nmatch}"].Fill(track.chi2ndof)

            histos["hChi2_zeroshrcls"].Fill(track.chisq)
            histos["hChi2_full_zeroshrcls"].Fill(track.chisq)
            histos["hChi2_mid_zeroshrcls"].Fill(track.chisq)
            histos["hChi2_zoom_zeroshrcls"].Fill(track.chisq)
            histos["hChi2_small_zeroshrcls"].Fill(track.chisq)

            if(cfg["fit_kalman"]): ### the Kalman refit (stored by the reconstruction, or done here)
                kalman_fill(histos,cfg,track,getattr(track,"kalman",None) or fitter.kalman_track(track))
            loo = fitter.loo_track(track) ### leave-one-out residuals of all hits (variance lvx,lvy of the prediction), once per track
            for det in track.detectors:
                dx,dy,lvx,lvy = loo[det] ### leave-one-out: the track predicted from the OTHER planes minus the cluster (mle_fit.loo_track)

                histos["h_residual_zeroshrcls_x_sml_inc"].Fill(dx)
                histos["h_residual_zeroshrcls_x_mid_inc"].Fill(dx)
                histos["h_residual_zeroshrcls_x_ful_inc"].Fill(dx)
                histos["h_residual_zeroshrcls_y_sml_inc"].Fill(dy)
                histos["h_residual_zeroshrcls_y_mid_inc"].Fill(dy)
                histos["h_residual_zeroshrcls_y_ful_inc"].Fill(dy)
                histos["h_response_zeroshrcls_x_sml_inc"].Fill(dx/np.sqrt(cerr.x(track.trkcls[det])**2+lvx))
                histos["h_response_zeroshrcls_x_ful_inc"].Fill(dx/np.sqrt(cerr.x(track.trkcls[det])**2+lvx))
                histos["h_response_zeroshrcls_y_sml_inc"].Fill(dy/np.sqrt(cerr.y(track.trkcls[det])**2+lvy))
                histos["h_response_zeroshrcls_y_ful_inc"].Fill(dy/np.sqrt(cerr.y(track.trkcls[det])**2+lvy))

                histos[f"h_residual_zeroshrcls_x_sml_{det}"].Fill(dx)
                histos[f"h_residual_zeroshrcls_x_mid_{det}"].Fill(dx)
                histos[f"h_residual_zeroshrcls_x_ful_{det}"].Fill(dx)
                histos[f"h_residual_zeroshrcls_y_sml_{det}"].Fill(dy)
                histos[f"h_residual_zeroshrcls_y_mid_{det}"].Fill(dy)
                histos[f"h_residual_zeroshrcls_y_ful_{det}"].Fill(dy)
                histos[f"h_response_zeroshrcls_x_sml_{det}"].Fill(dx/np.sqrt(cerr.x(track.trkcls[det])**2+lvx))
                histos[f"h_response_zeroshrcls_x_ful_{det}"].Fill(dx/np.sqrt(cerr.x(track.trkcls[det])**2+lvx))
                histos[f"h_response_zeroshrcls_y_sml_{det}"].Fill(dy/np.sqrt(cerr.y(track.trkcls[det])**2+lvy))
                histos[f"h_response_zeroshrcls_y_ful_{det}"].Fill(dy/np.sqrt(cerr.y(track.trkcls[det])**2+lvy))

                histos[f"h_residual_zeroshrcls_xy_{det}"].Fill(dx,dy)
                histos[f"h_residual_zeroshrcls_xy_mid_{det}"].Fill(dx,dy)

                ### draw all waves
                rChip = [track.trkcls[det].xTnoGmm,track.trkcls[det].yTnoGmm,track.trkcls[det].zTnoGmm]

                if(iswavehst):
                    thx = wave_thetas(histos["hWaves_zx"]); thy = wave_thetas(histos["hWaves_zy"])
                    rhox = rChip[0]*np.sin(thx) + rChip[2]*np.cos(thx)
                    rhoy = rChip[1]*np.sin(thy) + rChip[2]*np.cos(thy)
                    ones = np.ones(len(thx))
                    histos["hWaves_zx"].FillN(len(thx),thx,rhox,ones)
                    histos["hWaves_zy"].FillN(len(thy),thy,rhoy,ones)

            if(iswavehst):
                ### draw only wave intersections, for all pairs of the chips the track
                ### actually used. with two staves they are not ALPIDE_<pivot>..<pivot+4>.
                trkdets = sorted(track.detectors, key=lambda d: track.trkcls[d].zTnoGmm)
                for i in range(len(trkdets)):
                    for j in range(i+1,len(trkdets)):
                        fill_pair( trkdets[i], trkdets[j], track, histos["hWaves_zx_intersections"], histos["hWaves_zy_intersections"] )
                ### find the tunnel widths
                thetax = track.hough_coords[0]
                rhox   = track.hough_coords[1]
                thetay = track.hough_coords[2]
                rhoy   = track.hough_coords[3]
                ### theta is on the x axis and rho on the y axis of these histos
                bthetax = axis_findbin( thetax, *ax_thetax )
                brhox   = axis_findbin( rhox,   *ax_rhox   )
                bthetay = axis_findbin( thetay, *ax_thetay )
                brhoy   = axis_findbin( rhoy,   *ax_rhoy   )
                arr_thetax = list(axis_edges(bthetax,*ax_thetax))
                arr_rhox   = list(axis_edges(brhox,  *ax_rhox  ))
                arr_thetay = list(axis_edges(bthetay,*ax_thetay))
                arr_rhoy   = list(axis_edges(brhoy,  *ax_rhoy  ))
                for det in cfg["detectors"]:
                    xmin,xmax,ymin,ymax = get_edges_from_theta_rho_corners(cfg,det,arr_thetax,arr_rhox,arr_thetay,arr_rhoy)
                    histos[f"h_tunnel_width_x_{det}"].Fill(xmax-xmin)
                    histos[f"h_tunnel_width_y_{det}"].Fill(ymax-ymin)


        ### at the end of the pkl_event, clean the Hough space histos

        ###########################
        ### fill the eudaq tree ###
        if(weudaqout): tEUDAQout.Fill()
        ###########################

        trkpertrg["Good"][itrgcount]       = len(good_tracks)
        trkpertrg["Acceptance"][itrgcount] = len(acceptance_tracks)
        trkpertrg["Selected"][itrgcount]   = nselected  ### before the BDT cut
        trkpertrg["Butterfly"][itrgcount]  = n_butterfly_tracks

        print(f"Event[{self.nevents-1}], Trigger[{pkl_event.trigger}] --> Good tracks: {len(good_tracks)}, Acceptance tracks: {len(acceptance_tracks)}, Selected tracks: {len(selected_tracks)}, Butterfly tracks: {n_butterfly_tracks}")
