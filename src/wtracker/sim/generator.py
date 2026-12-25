# WTracker - written by Noam Tal Hod (noam.hod@weizmann.ac.il)
"""The fast tracker MC: `wtracker mc` (was scripts/mc_generator.py; the generation is unchanged).

a fast, configurable tracker MC.

it throws straight particles from a configurable origin with a configurable energy and
angle, walks them plane by plane through the REAL geometry taken from the tracker config
(offsets, rotations and misalignment included), scatters them at every plane with Highland,
smears the impact point by a per-plane resolution and digitizes it into pixels whose cluster
size is sampled from the measured data.

the output is the SAME raw tree the DAQ writes - detector_event / stave_event / chip_event
with (ix,iy) hit pairs - so multiproc_analyzer.py reads it with no special casing. the truth
rides along in extra flat branches on the same tree, one entry per fired pixel, keyed by
(detector,ix,iy). Pixels.py picks it up when isMC=1 and isFakeMC=1.

  python scripts/mc_generator.py -conf <tracker config> -gen <generator json> -out <tree.root>

The body of the old script is the body of `generate` (its helpers are local functions), so the random numbers are
drawn in the same order and a seed gives the same events.
"""
from __future__ import annotations

import json
import math
import os
import random
from pathlib import Path

from ..errors import WTrackerError
from ..geometry import Geometry
from ..io.rootenv import load_detector_event


def generate(cfg, gen: dict, out=None, seed=None, base: Path | None = None, log=print) -> str:
    """Generate the events of the generator configuration `gen` (a dict, the old json) in the geometry of `cfg`.
    out: the output file (default: gen["output"]; "RunX" is replaced by the run number, and the folder that holds
    runs/ is tagged _aligned/_misaligned and _wbkg/_wobkg). base: the folder relative paths in gen are taken from.
    Returns the path written."""
    def resolve(p):
        p = Path(p)
        return p if p.is_absolute() or base is None else Path(base) / p

    gen = dict(gen)
    if(seed is not None): gen["seed"] = int(seed)
    ROOT = load_detector_event(cfg["detevtlib"])
    geo = Geometry(cfg)
    rng = random.Random(gen.get("seed",12345))
    ROOT.gRandom.SetSeed(gen.get("seed",12345))   ### the Landau sampler below uses this one

    outname = str(out) if(out is not None) else gen["output"]
    ### the run number lives in "run" only - write the output path as .../tree_RunX.root and the X
    ### is filled in from it, so the two can never disagree
    if("RunX" in outname): outname = outname.replace("RunX",f"Run{gen.get('run',1)}")


    ### the sample has to say on the tin whether the detector it came from was misaligned, so that
    ### an aligned and a misaligned sample can never be confused for one another further down the
    ### chain. the tag goes on the DATA DIRECTORY, not the file, so that the run number in the file
    ### name stays parseable by utils.get_run_from_file.
    def tag_outname(name,ismis,isbkg):
        bits = name.split("/")
        ### the tagged directory is the one that HOLDS runs/, i.e. data/<this one>/runs/tree_RunX.root.
        ### anchoring on "runs" instead of counting from the front keeps absolute paths intact - with
        ### a leading / the first bit is "" and tagging it used to eat the / and make the path relative.
        if("runs" in bits[1:]): idir = bits.index("runs",1)-1
        elif(bits[0]=="data" and len(bits)>1): idir = 1
        else: return name                     ### no runs/ and not under data/ - the caller named it, leave it
        base = bits[idir]
        ### peel off whatever tags are already there, in any order, so re-tagging is idempotent
        for _ in range(4):
            for old in ("_misaligned","_aligned","_wbkg","_wobkg"):
                if(base.endswith(old)):
                    base = base[:-len(old)]; break
            else: break
        bits[idir] = base + ("_misaligned" if(ismis) else "_aligned") + ("_wbkg" if(isbkg) else "_wobkg")
        return "/".join(bits)


    ### radiation lengths [mm]
    X0_STEEL_mm = 17.6        ### stainless 304, X0 ~ 13.84 g/cm2 over rho ~ 7.87 g/cm3
    X0_AIR_mm   = 303900.0    ### dry air at NTP

    ### the misalignment to BUILD the detector with, from the generator json:
    ###   "misalignment": {"enabled": true, "planes": {"ALPIDE_1": {"dx":..,"dy":..,"theta":..}, ...}}
    ### dx, dy in mm and theta in rad, in the chip frame - the same meaning the tracker config's
    ### own misalignment line has. with "enabled": false the detector is built perfectly aligned.
    _mis = gen.get("misalignment",{})
    GENMIS = _mis.get("planes",{}) if(_mis.get("enabled",False)) else {}
    ### "enabled" with all-zero numbers is still an aligned detector, so judge by the values
    ISMISALIGNED = any(abs(v.get(k,0.))>0. for v in GENMIS.values() for k in ("dx","dy","theta"))

    ### the background block, decided here so the output path can carry it. "enable" is explicit;
    ### a block with no "enable" counts as on, and a zero rate counts as off whatever the flag says.
    _bkg = gen.get("background",None)
    if(_bkg is not None and _bkg.get("enable",True)):
        _mdl = _bkg.get("model","uniform")
        if(_mdl!="uniform"):
            raise WTrackerError(f"background model '{_mdl}' is not implemented - the only one there is is 'uniform'")
        _rate = _bkg.get("clusters_per_plane",_bkg.get("pixels_per_plane",_bkg.get("clusters_per_particle",0)))
        ### the rate may be a number, a [N1,N2] pair, or a {det: number-or-pair} map
        def _top(v): return max(float(x) for x in v) if(isinstance(v,(list,tuple))) else float(v)
        _any  = (max([_top(v) for v in _rate.values()]+[0.])>0) if(isinstance(_rate,dict)) else (_top(_rate)>0)
        BKG = _bkg if(_any) else None
    else:
        BKG = None
    HASBKG = (BKG is not None)

    outname = tag_outname(outname,ISMISALIGNED,HASBKG)


    ###############################################################################
    ### geometry: the exact same transform the reconstruction uses, and its inverse
    ###############################################################################
    def rot_matrix(stave):
        ### transform_to_real_space rotates x, then z, then y
        tx = cfg["thetax"][stave]; ty = cfg["thetay"][stave]; tz = cfg["thetaz"][stave]
        Rx = [[1,0,0],[0,math.cos(tx),-math.sin(tx)],[0,math.sin(tx),math.cos(tx)]]
        Rz = [[math.cos(tz),-math.sin(tz),0],[math.sin(tz),math.cos(tz),0],[0,0,1]]
        Ry = [[math.cos(ty),0,math.sin(ty)],[0,1,0],[-math.sin(ty),0,math.cos(ty)]]
        def mul(A,B): return [[sum(A[i][k]*B[k][j] for k in range(3)) for j in range(3)] for i in range(3)]
        return mul(Ry,mul(Rz,Rx))

    def mv(M,v):  return [sum(M[i][k]*v[k] for k in range(3)) for i in range(3)]
    def mtv(M,v): return [sum(M[k][i]*v[k] for k in range(3)) for i in range(3)]

    class Plane:
        ### one chip: its rotation, its origin in the lab, and its misalignment
        def __init__(self,det):
            self.det   = det
            self.stave = cfg["det2stvchp"][det][0]
            self.R     = rot_matrix(self.stave)
            self.t     = [ cfg["offsets_x"][det]+cfg["xGlobalOffset"],
                           cfg["offsets_y"][det]+cfg["yGlobalOffset"],
                           cfg["offsets_z"][det]+cfg["zGlobalOffset"] ]
            self.n     = mv(self.R,[0,0,1])                  ### plane normal in the lab
            ### the misalignment is the generator's own, NOT the tracker config's. the config stays
            ### at zero all the way through reconstruction, so the chain is blind to it exactly like
            ### real data: the detector is misaligned, nobody has told the reconstruction, and the
            ### alignment step has to discover it.
            m = GENMIS.get(det,{})
            self.mdx = m.get("dx",0.); self.mdy = m.get("dy",0.); self.mth = m.get("theta",0.)
        ### local (u,v) -> aligned local, exactly like utils.align
        def align(self,u,v):
            c = math.cos(self.mth); s = math.sin(self.mth)
            return (c*u-s*v)+self.mdx, (s*u+c*v)+self.mdy
        ### aligned local -> raw local (the inverse of align)
        def unalign(self,u,v):
            u = u-self.mdx; v = v-self.mdy
            c = math.cos(-self.mth); s = math.sin(-self.mth)
            return c*u-s*v, s*u+c*v
        ### local (u,v) -> lab, in the SAME order the reconstruction uses:
        ###   r = offsets + align( R * v )   - the alignment acts AFTER the rotation, in the rotated
        ### frame, not in the chip frame. with thetaz=90 deg the two orders differ by a 90 degree
        ### rotation of (dx,dy), which silently rotates the whole misalignment.
        def to_lab(self,u,v):
            w = mv(self.R,[u,v,0.])
            x,y = self.align(w[0],w[1])
            return [self.t[0]+x, self.t[1]+y, self.t[2]+w[2]]
        ### where does a lab ray hit this plane, and where is that in raw local coordinates
        def intersect(self,r0,d):
            den = sum(self.n[i]*d[i] for i in range(3))
            if(abs(den)<1e-12): return None,None,None
            num = sum(self.n[i]*(self.t[i]-r0[i]) for i in range(3))
            s = num/den
            if(s<=0): return None,None,None
            r = [r0[i]+s*d[i] for i in range(3)]
            dd = [r[i]-self.t[i] for i in range(3)]
            au,av = self.unalign(dd[0],dd[1])          ### undo the alignment in the ROTATED frame
            loc = mtv(self.R,[au,av,dd[2]])            ### and only then rotate back to the chip
            return r,loc[0],loc[1]

    planes = [Plane(det) for det in cfg["detectors"]]
    planes.sort(key=lambda p: p.t[2])   ### walk them in z order
    PLANEOF = {p.det:p for p in planes}

    ### local -> lab -> local must come back to where it started, otherwise the generator and the
    ### reconstruction disagree about the geometry and nothing downstream means anything
    for _pl in planes:
        _u,_v = 3.1,-2.7
        _r = _pl.to_lab(_u,_v)
        _,_u2,_v2 = _pl.intersect([_r[0],_r[1],_r[2]-100.],[0.,0.,1.])
        if(_u2 is None or abs(_u2-_u)>1e-6 or abs(_v2-_v)>1e-6):
            raise WTrackerError(f"geometry round trip FAILED on {_pl.det}: ({_u},{_v}) -> ({_u2},{_v2})")
    log("  geometry round trip local->lab->local: OK on all planes")

    if(len(GENMIS)>0):
        log("  GENERATING WITH A MISALIGNED DETECTOR (the tracker config is not told):")
        for pl in planes:
            m = GENMIS.get(pl.det,{})
            log(f"     {pl.det}: dx={m.get('dx',0.)*1e3:+8.1f} um  dy={m.get('dy',0.)*1e3:+8.1f} um  theta={m.get('theta',0.)*1e3:+7.3f} mrad")
        ### the sign convention, checked rather than asserted. BOTH sides compute
        ###   lab = offsets + align(R*v)
        ### so the config reproduces this geometry when its misalignment EQUALS the generator's -
        ### NOT its negative. the old closure check above only ran when GENMIS was empty, so this
        ### case was never covered and a negated set would have gone through silently, mirroring
        ### every residual and every dipole-exit position while leaving chi2 (which goes as the
        ### SQUARE) untouched and therefore looking perfectly healthy.
        _worst = 0.
        for pl in planes:
            for _u in (-14.,0.,14.):
                for _v in (-6.,0.,6.):
                    _g = pl.to_lab(_u,_v); _r = geo.to_lab([_u,_v,0.],pl.det)
                    _worst = max(_worst,max(abs(_g[i]-_r[i]) for i in range(3)))
        log(f"     the tracker config currently differs from this geometry by {_worst*1e3:.3f} um")
        log( "     to RECONSTRUCT WITH THE TRUTH ALIGNMENT, paste this into the .txt config:")
        log( "     misalignment = " + " ".join(
            f"{det}:dx={GENMIS.get(det,{}).get('dx',0.):.5E},dy={GENMIS.get(det,{}).get('dy',0.):.5E},theta={GENMIS.get(det,{}).get('theta',0.):.5E}"
            for det in cfg["detectors"]))
    else:
        ### perfectly aligned, so the generator and the reconstruction must agree exactly
        _worst = 0.
        for pl in planes:
            for _u in (-14.,0.,14.):
                for _v in (-6.,0.,6.):
                    _g = pl.to_lab(_u,_v); _r = geo.to_lab([_u,_v,0.],pl.det)
                    _worst = max(_worst,max(abs(_g[i]-_r[i]) for i in range(3)))
        log(f"  no misalignment: generator vs reconstruction transform agree to {_worst*1e3:.6f} um")
        if(_worst>1e-9): raise WTrackerError("generator and reconstruction geometry DISAGREE")

    ### everything the particle meets between the source and the last plane, in z order.
    ### a "slab" only scatters; a "plane" scatters AND records a hit. the ambient medium (the air
    ### after the window) is not a slab - its contribution is the path actually flown between two
    ### consecutive stations, added to the scattering at the second one.
    def build_stations(gen,cfg):
        mat = gen.get("material",{})
        st  = []
        for sl in mat.get("slabs",[]):
            x0 = sl.get("X0_mm", X0_STEEL_mm)
            st.append({"z":sl["z_mm"], "kind":"slab", "name":sl.get("name","slab"),
                       "xoX0":sl["thickness_mm"]/x0})
        for pl in planes:
            st.append({"z":pl.t[2], "kind":"plane", "name":pl.det, "plane":pl,
                       "xoX0":gen.get("material_xoverX0",{}).get(pl.det, gen.get("default_material_xoverX0",5.3e-4))})
        st.sort(key=lambda q: q["z"])
        return st

    STATIONS = build_stations(gen,cfg)
    AMB      = gen.get("material",{}).get("ambient",None)

    ### the chip's carrier board (23 Dec 2026, the FR-4 under the last rows of every E320/ELI chip): a particle that
    ### crosses a chip on the readout rows [first, last] scatters on the board too, at the chip (as the reconstruction's
    ### fit_material_extra/fit_material_rows assume). off the chip nothing is added: such a particle leaves no hit there.
    ###   "chip_board": {"name": "FR4", "thickness_mm": 1.6, "X0_mm": 178.7, "rows": [427, 511]}
    BOARD = gen.get("chip_board",None)
    if(BOARD is not None):
        BOARD_XOX0 = BOARD["thickness_mm"]/BOARD["X0_mm"]
        BOARD_ROWS = [float(r) for r in BOARD["rows"]]
        if(BOARD_XOX0<=0 or len(BOARD_ROWS)!=2 or BOARD_ROWS[0]>BOARD_ROWS[1]):
            raise WTrackerError(f"ERROR: bad chip_board {BOARD}: thickness_mm and X0_mm > 0, rows = [first, last]")


    ###############################################################################
    ### physics
    ###############################################################################
    def highland(p_GeV,xoverX0):
        ### theta0 = 13.6MeV/(beta c p) * z * sqrt(x/X0) * [1+0.038 ln(x z^2 /(X0 beta^2))]
        if(xoverX0<=0 or p_GeV<=0): return 0.
        return (0.0136/p_GeV)*math.sqrt(xoverX0)*(1.+0.038*math.log(xoverX0))

    ### ---------------------------------------------------------------------------------------
    ### the butterfly: the beam footprint on a chip, in PIXEL coordinates, as a hyperbolic band
    ###     |y'| < b*sqrt(1+(x'/c)^2)     rotated by t, centred on (X0,Y0), |x'| < a
    ### same form the reconstruction cuts on (selections.tilted_butterfly_RoI_cut_from_xy), but
    ### here b, c and t are PER PLANE, so a waist that actually changes along z can be described -
    ### the config version keeps them global and only moves the centre.
    def bfly_par(det):
        d = BFLY.get(det,{}) if(BFLY) else {}
        return (d.get("X0",512.), d.get("Y0",256.), d.get("a",500.),
                d.get("b",27.), d.get("c",200.), d.get("t_deg",0.)*math.pi/180.)

    ### how the particles are spread ALONG the butterfly. they are not uniform along it - the flux
    ### piles up at the pinch (the waist, x'=0) and falls away towards the wings. "gauss" does that
    ### with a width that defaults to c, the same scale on which the envelope opens. "uniform"
    ### restores the flat spread.
    def bfly_profile(det):
        d = BFLY.get(det,{}) if(BFLY) else {}
        ### profile_sigma is the fall-off ALONG the band, in pixels, and it is tight compared to
        ### the half length a - that is what makes the pinch a pinch. profile_sigma_y_frac is the
        ### fall-off ACROSS it, as a fraction of the local half width, and it is deliberately
        ### looser so the decay is strong in the long dimension and mild in the short one.
        return (d.get("profile","gauss"),
                d.get("profile_sigma", 0.25*d.get("a",500.)),
                d.get("profile_sigma_y_frac", 0.55))

    def in_butterfly(det,ix,iy):
        if(not BFLY): return True
        X0,Y0,a,b,c,t = bfly_par(det)
        dx = ix-X0; dy = iy-Y0
        xp =  dx*math.cos(t)+dy*math.sin(t)
        yp = -dx*math.sin(t)+dy*math.cos(t)
        if(abs(xp)>a): return False
        return abs(yp) <= b*math.sqrt(1.+(xp/c)**2)

    def sample_in_butterfly(det):
        ### uniform inside the band: throw in its bounding box and keep what falls in
        X0,Y0,a,b,c,t = bfly_par(det)
        prof,psig,yfrac = bfly_profile(det)
        for _ in range(200):
            if(prof=="gauss"):
                xp = rng.gauss(0.,psig)
                if(abs(xp)>a): continue
            else:
                xp = rng.uniform(-a,a)
            ### the half width of the band at this point along it
            w = b*math.sqrt(1.+(xp/c)**2)
            if(prof=="gauss"):
                yp = rng.gauss(0.,yfrac*w)
                if(abs(yp)>w): continue
            else:
                yp = rng.uniform(-w,w)
            ix = X0 + xp*math.cos(t) - yp*math.sin(t)
            iy = Y0 + xp*math.sin(t) + yp*math.cos(t)
            ### pixels -> local mm
            return ix*cfg["pix_x"]-cfg["chipX"]/2., iy*cfg["pix_y"]-cfg["chipY"]/2.
        return 0.,0.


    def poisson(lam):
        ### Knuth for small means, gaussian once that gets slow
        if(lam<=0): return 0
        if(lam>50): return max(0,int(round(rng.gauss(lam,math.sqrt(lam)))))
        L = math.exp(-lam); k = 0; pp = 1.0
        while True:
            k += 1; pp *= rng.random()
            if(pp<=L): return k-1


    def sample_energy(pop):
        lo,hi = pop.get("energy_GeV",[0.0,1e9])
        sp = pop.get("spectrum","uniform")
        if(sp=="landau"):
            ### ROOT's Landau is parameterised by the MOST PROBABLE value, not the mean - a true
            ### Landau has no finite mean because of its high tail. the energy has to come out
            ### positive, and inside [lo,hi] if one was given, so resample when it does not.
            mpv = pop["energy_mpv_GeV"]; sig = pop.get("energy_sigma_GeV",0.5)
            for _ in range(200):
                E = ROOT.gRandom.Landau(mpv,sig)
                if(E>0. and lo<=E<=hi): return E
            return mpv
        if(sp=="gauss"):
            ### a plain gaussian, resampled until it lands positive and inside the clamp
            mu = pop.get("energy_mean_GeV",pop.get("energy_mpv_GeV",1.93)); sig = pop.get("energy_sigma_GeV",0.5)
            for _ in range(200):
                E = rng.gauss(mu,sig)
                if(E>0. and lo<=E<=hi): return E
            return mu
        if(sp=="uniform"):   return rng.uniform(lo,hi)
        if(sp=="log"):       return math.exp(rng.uniform(math.log(lo),math.log(hi)))
        if(sp=="powerlaw"):
            g = pop.get("index",-2.0)
            if(abs(g+1.)<1e-9): return math.exp(rng.uniform(math.log(lo),math.log(hi)))
            a = lo**(g+1.); b = hi**(g+1.)
            return (a+rng.random()*(b-a))**(1./(g+1.))
        return rng.uniform(lo,hi)

    ### the dipole couples the energy and the bend angle:  p = 0.3*B*L / sin(theta_yz).
    ### thrown independently they contradict each other, and the reconstruction - which inverts
    ### exactly this relation in get_pz_from_fit - then recovers the ANGLE, not the energy we meant.
    DIPK = 0.3*cfg["fDipoleTesla"]*cfg["zDipoleLenghMeters"] if("zDipoleExit" in cfg) else 0.   ### no dipole: no coupling

    def energy_from_theta(thy):
        st = abs(math.sin(thy))
        return (DIPK/st) if(st>1e-9) else None

    def theta_from_energy(E):
        if(E<=0): return None
        r = DIPK/E
        return math.asin(r) if(r<=1.) else None     ### too soft to make it out of the dipole


    def sample_particle(pop):
        ### origin and direction, both in the lab frame, in mm and radians.
        ### two ways to aim:
        ###   free   - throw from an origin box with an angle distribution and see what hits
        ###   aimed  - pick the impact point on a named plane and work the origin back from it.
        ### the free way wastes most of the particles, because the angle distributions measured on
        ### reconstructed tracks are already shaped by the acceptance. aimed is what to use when you
        ### want a given occupancy.
        ### the XCOR deflection belongs to the primary beam. a SECOND source - halo, something
        ### scattered off the flange or the window - did not come down the nominal line, so it must
        ### be able to opt out and use its own theta_x_rad instead.
        if(XCOR_TH is not None and pop.get("use_xcor",True)):
            thx = rng.gauss(XCOR_TH,XCOR_SIG) if(XCOR_SIG>0) else XCOR_TH
        else:
            thx = rng.gauss(*pop["theta_x_rad"]) if(pop.get("angle_model","gauss")=="gauss") else rng.uniform(*pop["theta_x_rad"])
        thy = rng.gauss(*pop["theta_y_rad"]) if(pop.get("angle_model","gauss")=="gauss") else rng.uniform(*pop["theta_y_rad"])
        E   = sample_energy(pop)
        if(COUPLE=="angle_from_energy"):
            ### the thrown energy dictates the bend, so the aiming is overridden and where the
            ### particle lands becomes an output rather than something we chose
            for _ in range(200):
                th = theta_from_energy(E)
                if(th is not None): thy = th; break
                E = sample_energy(pop)
        d   = [math.tan(thx),math.tan(thy),1.0]
        nrm = math.sqrt(sum(q*q for q in d)); d = [q/nrm for q in d]
        oz  = rng.uniform(*pop["origin_z_mm"])
        om  = pop.get("origin_model","uniform")
        ox  = rng.gauss(*pop["origin_x_mm"]) if(om=="gauss") else rng.uniform(*pop["origin_x_mm"])
        oy  = rng.gauss(*pop["origin_y_mm"]) if(om=="gauss") else rng.uniform(*pop["origin_y_mm"])
        ### optional position-angle correlation at the source plane (a 2D gaussian per transverse plane):
        ### origin += slope [mm/mrad] x (theta - its mean). free populations only (aiming rebuilds the origin)
        sl = pop.get("origin_slope_mm_per_mrad")
        if(sl):
            ox += sl.get("x",0.)*1e3*(thx-pop["theta_x_rad"][0]); oy += sl.get("y",0.)*1e3*(thy-pop["theta_y_rad"][0])
        if(pop.get("aim_plane") and COUPLE!="angle_from_energy"):
            pl = PLANEOF[pop["aim_plane"]]
            if(pop.get("aim_in_butterfly",False) and BFLY):
                u,v = sample_in_butterfly(pop["aim_plane"])
            else:
                ### aim_model picks, per CHIP axis, "uniform" [lo,hi] (the default) or "gauss" [mean,sigma].
                ### gauss on aim_y_mm (= lab x) with aim_axes "xy" makes the x-waist at the tracker.
                am = pop.get("aim_model",{})
                ax = pop.get("aim_x_mm",[-cfg["chipX"]/2.,cfg["chipX"]/2.])
                ay = pop.get("aim_y_mm",[-cfg["chipY"]/2.,cfg["chipY"]/2.])
                u  = rng.gauss(*ax) if(am.get("x","uniform")=="gauss") else rng.uniform(*ax)
                v  = rng.gauss(*ay) if(am.get("y","uniform")=="gauss") else rng.uniform(*ay)
            r  = pl.to_lab(u,v)
            if(pop.get("aim_from_origin",False)):
                ### the physical case: the particle really starts at the source point and the
                ### direction is whatever it takes to reach the aimed point on the plane. the angles
                ### then follow from the geometry instead of being drawn independently of it.
                ### only the DISPERSIVE axis may be aimed. the dipole bends in lab y, so aiming y is
                ### what sets the energy acceptance. lab x belongs to the XCOR, and aiming it too
                ### overwrote the XCOR angle here and threw the beam flat across the chip.
                ### watch out: thetaz=90, so the chip's SHORT side (aim_y_mm) is lab x.
                dz  = r[2]-oz
                dx  = math.tan(thx)*dz if(AIMAXES=="y") else r[0]-ox
                d = [dx, r[1]-oy, dz]
                nrm = math.sqrt(sum(q*q for q in d)); d = [q/nrm for q in d]
                thx = math.atan2(d[0],d[2]); thy = math.atan2(d[1],d[2])
                if(COUPLE=="energy_from_angle"):
                    Ec = energy_from_theta(thy)
                    if(Ec is not None): E = Ec
                return [ox,oy,oz], d, E, thx, thy
            ### same here - back-project the origin onto the aimed point in y only, so the thrown
            ### origin x survives instead of being dragged to wherever the aiming asked for.
            s  = (r[2]-oz)/d[2]
            px = ox if(AIMAXES=="y") else r[0]-s*d[0]
            return [px, r[1]-s*d[1], oz], d, E, thx, thy
        return [ox,oy,oz],d,E,thx,thy


    ###############################################################################
    ### digitization
    ###############################################################################
    clsshape = json.load(open(resolve(gen["cluster_shape_json"]))) if(gen.get("cluster_shape_json")) else {}

    def sample_from(hist):
        ### hist is {value: probability}
        r = rng.random(); acc = 0.
        for k,v in sorted(hist.items(), key=lambda kv: int(kv[0])):
            acc += v
            if(r<=acc): return int(k)
        return int(sorted(hist.keys(), key=lambda k:int(k))[-1])

    ### charge sharing: the deposited charge is a gaussian blob, each pixel integrates it over its
    ### own area and fires if it is above threshold. this is what makes the cluster SIZE depend on
    ### where inside the pixel the particle went, and that correlation is the whole reason a binary
    ### sensor resolves better than pitch/sqrt(12). sampling the size independently of the position
    ### - which is what "sampled" below does - throws the correlation away and lands on the floor.
    def digitize_charge(det,u,v,par):
        px = cfg["pix_x"]; py = cfg["pix_y"]
        fx = (u+cfg["chipX"]/2.)/px
        fy = (v+cfg["chipY"]/2.)/py
        if(fx<0 or fx>=cfg["npix_x"] or fy<0 or fy>=cfg["npix_y"]): return []
        sx = par.get("sigma_frac_x",0.45); sy = par.get("sigma_frac_y",0.45); thr = par.get("threshold",0.11)
        ### the deposited charge fluctuates hit to hit (Landau-like); without it there is no tail
        ### of big clusters at all. a lognormal is a good enough stand-in here.
        lw = par.get("charge_lognorm_width",0.65)
        qscale = math.exp(rng.gauss(0,lw)) if(lw>0) else 1.0
        i0 = int(math.floor(fx)); j0 = int(math.floor(fy))
        def phi(a): return 0.5*(1.+math.erf(a/math.sqrt(2.)))
        best = None; bestq = -1.; out = []
        for i in range(i0-2,i0+3):
            qx = phi((i+1-fx)/sx)-phi((i-fx)/sx)
            for j in range(j0-2,j0+3):
                if(i<0 or i>=cfg["npix_x"] or j<0 or j>=cfg["npix_y"]): continue
                q = qx*(phi((j+1-fy)/sy)-phi((j-fy)/sy))*qscale
                if(q>bestq): bestq = q; best = (i,j)
                if(q>thr): out.append((i,j))
        if(len(out)==0 and best is not None): out=[best]    ### always at least the pixel it went through
        return out


    def digitize(det,u,v):
        ### u,v are raw local mm. return the list of (ix,iy) pixels of one cluster whose centroid
        ### sits as close as possible to (u,v). the cluster size is sampled from the data; the
        ### pixels are added greedily, each time taking the one that pulls the centroid closest.
        px = cfg["pix_x"]; py = cfg["pix_y"]
        fx = (u+cfg["chipX"]/2.)/px          ### target in pixel units
        fy = (v+cfg["chipY"]/2.)/py
        if(fx<0 or fx>=cfg["npix_x"] or fy<0 or fy>=cfg["npix_y"]): return []
        sh = clsshape.get(det,{})
        nx = sample_from(sh["nx"]) if("nx" in sh) else 2
        ny = sample_from(sh["ny"]) if("ny" in sh) else 2
        n  = sample_from(sh["n"])  if("n"  in sh) else 3
        n  = max(1,min(n,nx*ny))
        ### the bounding box that contains the target
        i0 = int(math.floor(fx))-(nx-1)//2
        j0 = int(math.floor(fy))-(ny-1)//2
        box = [(i,j) for i in range(i0,i0+nx) for j in range(j0,j0+ny)]
        box = [(i,j) for i,j in box if(0<=i<cfg["npix_x"] and 0<=j<cfg["npix_y"])]
        if(len(box)==0): return []
        n = min(n,len(box))
        chosen = []
        for _ in range(n):
            best = None; bestd = None
            for c in box:
                if(c in chosen): continue
                cand = chosen+[c]
                cx = sum(q[0]+0.5 for q in cand)/len(cand)
                cy = sum(q[1]+0.5 for q in cand)/len(cand)
                d  = ((cx-fx)*px)**2+((cy-fy)*py)**2
                if(bestd is None or d<bestd): bestd = d; best = c
            if(best is None): break
            chosen.append(best)
        return chosen


    ###############################################################################
    ### the event loop
    ###############################################################################
    lib = cfg["detevtlib"]

    PVS = ["RADM:LI20:1:CH01:MEAS","TORO:LI20:2040:TMIT_PC","TORO:LI20:2452:TMIT_PC","TORO:LI20:3163:TMIT_PC",
           "TORO:LI20:3255:TMIT_PC","PMT:LI20:3060:QDCRAW","PMT:LI20:3070:QDCRAW","PMT:LI20:3179:QDCRAW",
           "PMT:LI20:3350:QDCRAW","PMT:LI20:3360:QDCRAW","BPMS:LI20:3156:X","BPMS:LI20:3156:Y","BPMS:LI20:3156:TMIT",
           "BPMS:LI20:3218:X","BPMS:LI20:3218:Y","BPMS:LI20:3218:TMIT","BPMS:LI20:3265:X","BPMS:LI20:3265:Y",
           "BPMS:LI20:3265:TMIT","BPMS:LI20:3315:X","BPMS:LI20:3315:Y","BPMS:LI20:3315:TMIT",
           "SIOC:SYS1:ML00:AO395","SIOC:SYS1:ML00:AO396","SIOC:SYS1:ML02:AO400",
           "PATT:SYS1:1:PULSEID","PATT:SYS1:1:SEC","PATT:SYS1:1:NSEC"]

    HASEPICS = hasattr(ROOT.detector_event(),"ev_epics_frame")
    log(f"  DetectorEvent lib {lib}: ev_epics_frame {'present' if HASEPICS else 'absent, skipping the PV map'}")

    os.makedirs(os.path.dirname(outname) or ".",exist_ok=True)
    fout = ROOT.TFile(outname,"RECREATE")
    tree = ROOT.TTree("MyTree","MyTree")
    ev   = ROOT.detector_event()
    tree.Branch("event",ev)

    ### the truth, one entry per fired pixel
    ### t_pop: index of the population in the json the particle came from (-1 for background)
    TI = {k:ROOT.std.vector("int")()   for k in ("t_det","t_ix","t_iy","t_pid","t_pop")}
    TF = {k:ROOT.std.vector("float")() for k in ("t_xtrue","t_ytrue","t_xsmr","t_ysmr","t_E","t_thx","t_thy","t_vx","t_vy","t_vz")}
    for k,v in list(TI.items())+list(TF.items()): tree.Branch(k,v)

    digimodel = gen.get("digitization",{}).get("model","charge_sharing")
    digipar   = gen.get("digitization",{})
    res   = gen.get("resolution_um",{})
    defres= gen.get("default_resolution_um",5.0)
    pops  = gen["populations"]
    wsum  = sum(p.get("weight",1.) for p in pops)

    ### how well does the digitizer alone locate a hit? measure it, then the extra gaussian smear
    ### below is only what is missing to reach the requested total resolution.
    def measure_digi_resolution(det,ntry=3000):
        px = cfg["pix_x"]; py = cfg["pix_y"]; sx=[]; sy=[]
        for _ in range(ntry):
            u = (rng.random()-0.5)*px*2 ; v = (rng.random()-0.5)*py*2
            hits = digitize_charge(det,u,v,digipar) if(digimodel=="charge_sharing") else digitize(det,u,v)
            if(len(hits)==0): continue
            cx = sum(i+0.5 for i,_ in hits)/len(hits); cy = sum(j+0.5 for _,j in hits)/len(hits)
            sx.append(cx*px-cfg["chipX"]/2.-u); sy.append(cy*py-cfg["chipY"]/2.-v)
        def rms(a): return (sum(q*q for q in a)/len(a))**0.5 if(len(a)>2) else 0.
        return rms(sx)*1e3, rms(sy)*1e3

    SMEAR = {}
    log("  per-plane resolution budget [um]:")
    for pl in planes:
        dx,dy = measure_digi_resolution(pl.det)
        tx = res.get(pl.det,{}).get("x",defres); ty = res.get(pl.det,{}).get("y",defres)
        ex = math.sqrt(max(tx*tx-dx*dx,0.)); ey = math.sqrt(max(ty*ty-dy*dy,0.))
        if(tx<dx or ty<dy): log(f"     {pl.det}: WANTED {tx:.1f}/{ty:.1f} but the digitizer alone already gives {dx:.1f}/{dy:.1f} - cannot go below that")
        else:              log(f"     {pl.det}: want {tx:.1f}/{ty:.1f}  digitizer {dx:.1f}/{dy:.1f}  -> extra smear {ex:.1f}/{ey:.1f}")
        SMEAR[pl.det] = (ex*1e-3,ey*1e-3)

    ### the background mixture. it can be given either as clusters per plane or as pixels per
    ### plane; pixels are converted with the digitizer's own mean cluster size so that both ways
    ### mean the same thing.
    ### "none" (default, the old behaviour), "energy_from_angle" (aim as before, then let the
    ### dipole fix the energy - keeps the butterfly and the occupancy exactly as they were), or
    ### "angle_from_energy" (throw the energy, let the dipole fix the bend - the physical
    ### spectrometer, where the landing position is an output and the aiming is ignored).
    COUPLE = gen.get("energy_angle_coupling","none")
    if(COUPLE!="none" and "zDipoleExit" not in cfg): raise WTrackerError(f"ERROR: energy_angle_coupling={COUPLE} needs the dipole, and the job has no [DIPOLE] keys")

    ### the XCOR corrector bends the beam in x before the dipole. the particles enter it at x=0 and
    ### are at x_exit_mm by the time they leave the dipole, a lever_mm away, so the angle they carry
    ### from there on is arctan(x_exit/lever). deriving it here rather than writing the number into
    ### theta_x_rad keeps it tied to the geometry - a hardcoded angle silently goes stale.
    ### the divergence is the spread about that angle; it is a BEAM property and has no business
    ### being larger than the deflection itself, so it is given as a fraction of it by default.
    XCOR = gen.get("xcor",None)
    XCOR_TH = XCOR_SIG = None
    if(XCOR is not None):
        XCOR_TH = math.atan(XCOR["x_exit_mm"]/XCOR["lever_mm"])
        if("divergence_rad" in XCOR): XCOR_SIG = XCOR["divergence_rad"]
        else:                         XCOR_SIG = XCOR.get("divergence_frac",0.25)*abs(XCOR_TH)
        frac = XCOR_SIG/abs(XCOR_TH) if(abs(XCOR_TH)>0) else 0.
        log(f"  XCOR: x_exit={XCOR['x_exit_mm']} mm over lever={XCOR['lever_mm']} mm"
              f"  ->  theta_xz = {XCOR_TH*1e3:+.3f} mrad, divergence {XCOR_SIG*1e3:.3f} mrad ({100*frac:.0f}% of it)")
        if(frac>1.):
            log(f"  WARNING: the divergence is larger than the deflection itself ({100*frac:.0f}%) - the sign of theta_xz will flip for a good fraction of the beam")

    ### which LAB axes the aiming may set. stated in LAB terms on purpose: thetaz=90 means the chip's
    ### long side is lab y and the short one lab x, so aim_x_mm/aim_y_mm do NOT read as lab x/y.
    ### "y"  - aim the dispersive axis only, lab x comes from the XCOR  <- localised, what we want
    ### "xy" - aim both, i.e. flat across the whole chip in x. only sensible with no XCOR.
    AIMAXES = gen.get("aim_axes", "y" if(XCOR_TH is not None) else "xy")
    if(AIMAXES not in ("y","xy")): raise WTrackerError(f"ERROR: bad aim_axes '{AIMAXES}' - use 'y' or 'xy'")
    log(f"  aim_axes = {AIMAXES}  ->  lab x from " + ("the XCOR" if(AIMAXES=="y") else "the aiming"))

    ### the single-scattering tail. highland() is the GAUSSIAN CORE only - real scattering has a
    ### Rutherford tail going as 1/theta^4 in solid angle, i.e. 1/theta^3 in the space angle, which
    ### the gaussian misses completely. it matters here because one hard kink BETWEEN planes gives a
    ### large chi2 AND a back-extrapolation that misses the source, and nothing else tried so far
    ### does both: a displaced source mis-points with a good chi2, misalignment inflates chi2 without
    ### mis-pointing. a kink upstream of the telescope mis-points with a good chi2 too, so the two
    ### cases separate by themselves - that is the point of the test, not a flaw.
    ###   "ms_tail": {"enable":true, "fraction":0.02, "theta_min_in_theta0":2.5, "theta_max_in_theta0":100}
    MSTAIL = gen.get("ms_tail",None)
    MST_ON = (MSTAIL is not None and MSTAIL.get("enable",True))
    MST_F  = MSTAIL.get("fraction",0.02)            if(MST_ON) else 0.
    MST_LO = MSTAIL.get("theta_min_in_theta0",2.5)  if(MST_ON) else 2.5
    MST_HI = MSTAIL.get("theta_max_in_theta0",100.) if(MST_ON) else 100.
    if(MST_F<0. or MST_F>1.):  raise WTrackerError(f"ERROR: ms_tail fraction {MST_F} is not in [0,1]")
    if(MST_LO<=0 or MST_HI<=MST_LO): raise WTrackerError(f"ERROR: ms_tail needs 0 < theta_min_in_theta0 ({MST_LO}) < theta_max_in_theta0 ({MST_HI})")
    if(MST_F>0): log(f"  MS tail: {100*MST_F:.2f}% of scatters from a 1/theta^3 tail over [{MST_LO},{MST_HI}] x theta0")
    else:        log("  MS tail: off (gaussian Highland core only)")

    def scatter_angles(th0):
        ### the two PROJECTED deflections. core = the usual Highland gaussian on each projection.
        ### tail = a SPACE angle drawn from 1/theta^3 with a flat azimuth, then projected, which is
        ### what the Rutherford solid-angle law gives once dOmega = theta dtheta dphi is folded in.
        ### inverse-CDF for p(theta) ~ 1/theta^3 on [lo,hi]:  theta = (a - u(a-b))^(-1/2)
        ### with a = lo^-2 and b = hi^-2.
        if(MST_F>0. and rng.random()<MST_F):
            a  = (MST_LO*th0)**-2
            b  = (MST_HI*th0)**-2
            th = (a-rng.random()*(a-b))**-0.5
            ph = rng.random()*2.*math.pi
            return th*math.cos(ph), th*math.sin(ph)
        return rng.gauss(0,th0), rng.gauss(0,th0)

    BFLY = gen.get("butterfly",None)
    if(BFLY):
        log("  butterfly (pixels, per plane):")
        for pl in planes:
            X0,Y0,a_,b_,c_,t_ = bfly_par(pl.det)
            pr,ps,pyf = bfly_profile(pl.det)
            log(f"     {pl.det}: X0={X0:6.1f} Y0={Y0:6.1f} a={a_:6.1f} b={b_:6.1f} c={c_:6.1f} "
                  f"t={t_*180/math.pi:+5.2f} deg   profile={pr} sigma_long={ps:.0f}px "
                  f"sigma_short={pyf:.2f}xhalfwidth")

    ### how many background clusters a plane gets in one event. a [N1,N2] pair is drawn UNIFORMLY
    ### between them (inclusive), exactly like ntracks_per_event; a single number means that many
    ### every event. it used to be poisson around a mean - the spread is the config's business now.
    def bkg_range(val,scale=1.0):
        v = list(val) if(isinstance(val,(list,tuple))) else [val,val]
        if(len(v)!=2): raise WTrackerError(f"ERROR: background multiplicity {val} must be a number or [N1,N2]")
        lo,hi = int(round(float(v[0])*scale)), int(round(float(v[1])*scale))
        if(lo>hi): lo,hi = hi,lo
        if(lo<0): raise WTrackerError(f"ERROR: negative background multiplicity {val}")
        return lo,hi

    BKGRANGE = {}
    ### "clusters_per_particle": [f1,f2] makes the background SCALE with the beam: each plane gets
    ### round(f*N) clusters, f uniform in [f1,f2], N = the particles that fired that plane this event
    BKGPP = tuple(BKG["clusters_per_particle"]) if(BKG is not None and "clusters_per_particle" in BKG) else None
    if(BKG is not None):
        meansize = {}
        for pl in planes:
            tot = 0; ncl = 0
            for _ in range(500):
                u = (rng.random()-0.5)*cfg["chipX"]; v = (rng.random()-0.5)*cfg["chipY"]
                h = digitize_charge(pl.det,u,v,digipar) if(digimodel=="charge_sharing") else digitize(pl.det,u,v)
                if(len(h)>0): tot += len(h); ncl += 1
            meansize[pl.det] = tot/max(ncl,1)
        log("  background:")
        for pl in planes:
            if("clusters_per_plane" in BKG):
                m = BKG["clusters_per_plane"]
                n1,n2 = bkg_range(m.get(pl.det,0) if(isinstance(m,dict)) else m)
            elif("pixels_per_plane" in BKG):
                m = BKG["pixels_per_plane"]
                n1,n2 = bkg_range(m.get(pl.det,0) if(isinstance(m,dict)) else m, 1./max(meansize[pl.det],1e-9))
            else:
                n1 = n2 = 0
            BKGRANGE[pl.det] = (n1,n2)
            if(BKGPP is not None):
                log(f"     {pl.det}: background clusters/event = f x (particles on the plane), f uniform in [{BKGPP[0]},{BKGPP[1]}]"
                      f"  (mean cluster size {meansize[pl.det]:.2f})")
                continue
            avg = 0.5*(n1+n2)
            log(f"     {pl.det}: background clusters/event uniform in [{n1},{n2}] (mean {avg:6.2f})"
                  f"  (~{avg*meansize[pl.det]:7.2f} pixels, mean cluster size {meansize[pl.det]:.2f})")

    nev = gen["nevents"]
    log(f"generating {nev} events into {outname}")
    log(f"  planes (z order): {[p.det for p in planes]}")
    log(f"  populations: {[p['name'] for p in pops]}")
    log(f"  digitization: {digimodel}")
    if("zDipoleExit" in cfg): log(f"  energy/angle coupling: {COUPLE}   (dipole: B={cfg['fDipoleTesla']} T, L={cfg['zDipoleLenghMeters']} m -> p = {DIPK:.5f}/sin(theta_yz) GeV)")
    else:                     log(f"  energy/angle coupling: {COUPLE}   (no dipole)")
    if(COUPLE!="none"):
        log(f"     the chip's angular acceptance maps to p_z in "
              f"[{DIPK/math.sin(0.0296):.2f},{DIPK/math.sin(0.0195):.2f}] GeV")
    log("  material along the way (x/X0 at each station, the ambient path is added on top):")
    for stn in STATIONS:
        log(f"     z={stn['z']:9.3f}  {stn['kind']:5s} {stn['name']:12s} x/X0={stn['xoX0']:.3e}")
    if(AMB is not None):
        log(f"     ambient '{AMB.get('name','air')}': X0={AMB.get('X0_mm',X0_AIR_mm):.0f} mm, filling z>{AMB.get('from_z_mm',0.)} mm")
    if(BOARD is not None):
        log(f"     chip board '{BOARD.get('name','board')}': x/X0={BOARD_XOX0:.3e} more on chip rows {BOARD_ROWS[0]:g}-{BOARD_ROWS[1]:g}")
    ntrk_tot = 0; npix_tot = 0; nbkg_cls_tot = 0; nsig_cls_tot = 0; nbfly_rej = 0
    for iev in range(nev):
        ev.st_ev_buffer.clear()
        ev.trg_n = iev; ev.ts_begin = 0; ev.ts_end = 0; ev.run_number = gen.get("run",1)
        ### only the newer DetectorEvent libraries carry ev_epics_frame with a pv_map; the 20250223
        ### one has a different, older epics_frame and multiproc_analyzer skips it there anyway.
        if(HASEPICS):
            ev.ev_epics_frame.pv_map.clear()
            for pv in PVS:
                e = ROOT.epics_frame.epics_pv(); e.name = pv; e.ca_server_timestamp = "0"
                ### PULSEID drives the even/odd and shutter logic downstream; keep it moving
                e.value = str(10+36*iev) if(pv=="PATT:SYS1:1:PULSEID") else "0"
                ev.ev_epics_frame.pv_map[pv] = e
        for k,v in list(TI.items())+list(TF.items()): v.clear()

        ### how many particles this event
        ### [lo,hi] = uniform (the old behaviour); {"poisson": mean} = Poisson (the dark current is Poisson per trigger)
        NT = gen["ntracks_per_event"]
        if(isinstance(NT,dict)): ntrk = poisson(NT["poisson"])
        else: lo,hi = NT; ntrk = rng.randint(lo,hi)
        fired = {det:{} for det in cfg["detectors"]}   ### det -> {(ix,iy): truth}

        for pid in range(ntrk):
            r = rng.random()*wsum; acc = 0.; pop = pops[-1]
            for q in pops:
                acc += q.get("weight",1.)
                if(r<=acc): pop = q; break
            ### if the population must live inside the butterfly, the STRAIGHT line has to be
            ### inside it on every plane it crosses, not just on the one it was aimed at. multiple
            ### scattering is far smaller than the band, so testing the straight line is enough.
            r0,d,E,thx,thy = sample_particle(pop)
            if(pop.get("require_butterfly",False) and BFLY):
                ok = False
                for _ in range(pop.get("butterfly_max_tries",60)):
                    ok = True
                    for pl2 in planes:
                        h2,u2,v2 = pl2.intersect(r0,d)
                        if(h2 is None): continue
                        if(abs(u2)>cfg["chipX"]/2. or abs(v2)>cfg["chipY"]/2.): continue
                        i2 = (u2+cfg["chipX"]/2.)/cfg["pix_x"]; j2 = (v2+cfg["chipY"]/2.)/cfg["pix_y"]
                        if(not in_butterfly(pl2.det,i2,j2)): ok = False; break
                    if(ok): break
                    r0,d,E,thx,thy = sample_particle(pop)
                if(not ok):
                    nbfly_rej += 1
                    continue
            pos = list(r0); dirv = list(d)
            for stn in STATIONS:
                if(stn["z"]<=pos[2]): continue
                ### fly to this station
                if(stn["kind"]=="plane"):
                    hit,u,v = stn["plane"].intersect(pos,dirv)
                    if(hit is None): break
                else:
                    sstep = (stn["z"]-pos[2])/dirv[2]
                    if(sstep<=0): break
                    hit = [pos[i]+sstep*dirv[i] for i in range(3)]; u = v = None
                ### the medium actually flown through to get here
                xx0 = stn["xoX0"]
                if(AMB is not None):
                    za = max(pos[2],AMB.get("from_z_mm",0.)); zb = hit[2]
                    if(zb>za): xx0 += ((zb-za)/max(abs(dirv[2]),1e-9))/AMB.get("X0_mm",X0_AIR_mm)
                ### record the hit if this is a chip and the particle is on it
                if(stn["kind"]=="plane" and u is not None and abs(u)<=cfg["chipX"]/2. and abs(v)<=cfg["chipY"]/2.):
                    pl = stn["plane"]
                    sx,sy = SMEAR[pl.det]
                    us = u+(rng.gauss(0,sx) if(sx>0) else 0.); vs = v+(rng.gauss(0,sy) if(sy>0) else 0.)
                    hits = digitize_charge(pl.det,us,vs,digipar) if(digimodel=="charge_sharing") else digitize(pl.det,us,vs)
                    for (ix,iy) in hits:
                        fired[pl.det][(ix,iy)] = {"pid":pid,"pop":pops.index(pop),"xtrue":u,"ytrue":v,"xsmr":us,"ysmr":vs,
                                                  "E":E,"thx":thx,"thy":thy,"vx":r0[0],"vy":r0[1],"vz":r0[2]}
                    if(len(hits)>0): nsig_cls_tot += 1
                    if(BOARD is not None and BOARD_ROWS[0]<=(v+cfg["chipY"]/2.)/cfg["pix_y"]<BOARD_ROWS[1]+1.):
                        xx0 += BOARD_XOX0
                ### then scatter on whatever is here
                th0 = highland(E,xx0)
                if(th0>0):
                    dthx,dthy = scatter_angles(th0)
                    dirv[0] += dthx; dirv[1] += dthy
                    nrm = math.sqrt(sum(q*q for q in dirv)); dirv = [q/nrm for q in dirv]
                pos = hit
            ntrk_tot += 1

        ### incoherent background: clusters that belong to no track, spread over the chip. they go
        ### through the SAME digitizer as the signal, so their size distribution matches, and they
        ### are tagged with a negative pid so the truth can always tell them apart.
        if(BKG is not None):
            ### the pid counter runs across ALL planes, not per plane. with a per-plane index the
            ### first background cluster on every plane got pid -1, so anything that GROUPS by pid
            ### (e.g. the truth-matching degree) saw one fake particle crossing all five layers.
            ibkg = 0
            for det in cfg["detectors"]:
                if(BKGPP is not None):
                    npl = len({tr["pid"] for tr in fired[det].values()})
                    nb  = int(round(rng.uniform(*BKGPP)*npl))
                else:
                    nb = rng.randint(*BKGRANGE[det])     ### uniform in [N1,N2], same as ntracks_per_event
                for _ in range(nb):
                    ib = ibkg; ibkg += 1
                    u = (rng.random()-0.5)*cfg["chipX"]
                    v = (rng.random()-0.5)*cfg["chipY"]
                    hits = digitize_charge(det,u,v,digipar) if(digimodel=="charge_sharing") else digitize(det,u,v)
                    for (ix,iy) in hits:
                        fired[det][(ix,iy)] = {"pid":-1-ib,"pop":-1,"xtrue":u,"ytrue":v,"xsmr":u,"ysmr":v,
                                               "E":0.,"thx":0.,"thy":0.,"vx":0.,"vy":0.,"vz":0.}
                    nbkg_cls_tot += 1

        ### pack into the real DAQ layout
        bystave = {}
        for det in cfg["detectors"]:
            stv,chp = cfg["det2stvchp"][det]
            bystave.setdefault(stv,[]).append((chp,det))
        for stv in sorted(bystave):
            st = ROOT.stave_event(); st.stave_id = stv; st.trg_n = iev; st.ts_begin = 0; st.ts_end = 0
            for chp,det in sorted(bystave[stv]):
                ch = ROOT.chip_event(); ch.chip_id = chp; ch.channel = 0
                idet = cfg["detectors"].index(det)
                for (ix,iy),tr in fired[det].items():
                    ch.hits.push_back(ROOT.std.pair("unsigned short","unsigned short")(ix,iy))
                    npix_tot += 1
                    if(tr is None): continue
                    TI["t_det"].push_back(idet); TI["t_ix"].push_back(ix); TI["t_iy"].push_back(iy)
                    TI["t_pid"].push_back(tr["pid"]); TI["t_pop"].push_back(tr["pop"])
                    for k in ("xtrue","ytrue","xsmr","ysmr","E","thx","thy","vx","vy","vz"):
                        TF["t_"+k].push_back(tr[k])
                st.ch_ev_buffer.push_back(ch)
            ev.st_ev_buffer.push_back(st)
        tree.Fill()
        if(nev>=20 and iev%max(1,nev//10)==0): log(f"   {iev}/{nev}")

    fout.Write(); fout.Close()
    nd = len(cfg["detectors"])
    log(f"done: {nev} events, {ntrk_tot} particles thrown, {npix_tot} pixels fired "
          f"({npix_tot/max(nev,1)/nd:.1f} pixels/chip/event)")
    if(nbfly_rej>0): log(f"  butterfly: {nbfly_rej} particles dropped after the retry limit")
    log(f"  mixture per chip per event:  signal {nsig_cls_tot/max(nev,1)/nd:6.2f} clusters   "
          f"background {nbkg_cls_tot/max(nev,1)/nd:6.2f} clusters   "
          f"-> background fraction {100*nbkg_cls_tot/max(nsig_cls_tot+nbkg_cls_tot,1):.1f}%")
    log(f"wrote {outname}")
    log(f"  ^ tagged '{'_misaligned' if(ISMISALIGNED) else '_aligned'}{'_wbkg' if(HASBKG) else '_wobkg'}'. point inputfile in the tracker config at exactly this path.")
    return outname
