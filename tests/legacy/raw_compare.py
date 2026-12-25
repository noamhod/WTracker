"""Run in a separate process by test_reco_input.py (one DetectorEvent version per process):

    python -m tests.legacy.raw_compare <job file> <run> <raw file> <first entry | i,j,k,...> <n entries> [<noise file>|-] [maxfits]

Reads the entries with the old code and with wtracker and asserts that the pixels, DAQ errors, accelerator data,
clusters, the Hough seeds, the fits of the seeds (up to maxfits per event, default 25), and (with a noise file) the
noise mask are identical. Prints a one-line summary.
"""
import sys
import tempfile

from tests.legacy.oldcode import CONFIG, HIT_ERROR_KEYS, ensure_root, old, old_text, use_old_config

assert ensure_root()

from wtracker.config import load  # noqa: E402
from wtracker.geometry import Geometry  # noqa: E402
from wtracker.io.raw import RawFile, event_header  # noqa: E402
from wtracker.objects import Cls, Hit  # noqa: E402
from wtracker.fitting.track_fit import TrackFitter  # noqa: E402
from wtracker.objects import TrackSeed  # noqa: E402
from wtracker.reco import clustering, pixels as P  # noqa: E402
from wtracker.reco.seeding import HoughSeeder  # noqa: E402
from tests.legacy.test_fitting import eq, old_fit  # noqa: E402


def same(a, b, what):
    if a != b:
        raise AssertionError(f"{what}: old={a!r} new={b!r}")


def same_hit(o, n, what):
    for s in Hit.__slots__:
        same(getattr(o, s), getattr(n, s), f"{what}.{s}")


def main():
    job, run, raw = sys.argv[1], int(sys.argv[2]), sys.argv[3]
    if "," in sys.argv[4]:
        todo = [int(v) for v in sys.argv[4].split(",") if v]
    else:
        todo = list(range(int(sys.argv[4]), int(sys.argv[4]) + int(sys.argv[5])))
    n = len(todo)
    noisefile = sys.argv[6] if len(sys.argv) > 6 and sys.argv[6] != "-" else None
    maxfits = int(sys.argv[7]) if len(sys.argv) > 7 else 25
    tmp = tempfile.mkdtemp()
    cfg = load(CONFIG / "jobs" / job, run=run)
    from tests.legacy.reco_compare import old_material   # the E320 FR-4 board (23 Dec 2026) into the old text too
    om = use_old_config(old_material(old_text(job, run), cfg.values), tmp)
    for k in HIT_ERROR_KEYS:
        om[k] = cfg[k]
    geo = Geometry(cfg)
    matrix = P.PixelMatrix.from_config(cfg)
    quiet = lambda *a, **k: None  # noqa: E731
    OP, OC, OE, OO, OH = old("Pixels"), old("Clusters"), old("errors"), old("objects"), old("hists")
    import contextlib
    import io
    hpix = OH.GetPixMatrix()
    seeder = HoughSeeder(cfg, geo, log=quiet)
    fitter = TrackFitter(cfg, geo)
    OS = old("hough_seeder")
    npix = ncls = nerr = nseeds = nfits = nseeded = 0
    with RawFile(raw, cfg) as rf:
        for i in todo:
            if i >= rf.n_events:
                break
            evt = rf.entry(i)
            with contextlib.redirect_stdout(io.StringIO()):
                o = OP.get_all_pixels(evt, hpix)
            nw = P.pixels_from_event(evt, geo, matrix, log=quiet)
            same(o[:3], nw[:3], f"entry {i} counts")
            if not cfg["isMC"]:
                oe, ne = OE.check_errors(evt), P.daq_errors(evt, cfg)
                same(oe, ne, f"entry {i} errors")
                nerr += oe[0]
            h = event_header(evt, cfg)
            if h.acceleratordata is not None:
                oa = OO.AcceleratorData(evt.event.ev_epics_frame.pv_map)
                for s in type(h.acceleratordata).__slots__[1:]:
                    same(getattr(oa, s), getattr(h.acceleratordata, s), f"entry {i} accelerator {s}")
            oclusters, nclusters = {}, {}
            for det in cfg["detectors"]:
                op, np_ = o[3][det], nw[3][det]
                same(len(op), len(np_), f"entry {i} {det} npixels")
                for k, (a, b) in enumerate(zip(op, np_)):
                    same_hit(a, b, f"entry {i} {det} pixel {k}")
                npix += len(op)
                # a mask made of every 7th fired pixel
                masked = {hpix[det].FindBin(p.x, p.y): [p.x, p.y] for p in op[::7]}
                og = P.good_pixels(np_, masked, matrix)
                with contextlib.redirect_stdout(io.StringIO()):
                    oldg = old("noise").getGoodPixels(det, op, masked, hpix[det])
                same([(p.x, p.y) for p in oldg], [(p.x, p.y) for p in og], f"entry {i} {det} good pixels")
                oc = OC.BFS_GetAllClusters(list(op), det)
                nc = clustering.find_clusters(list(np_), det, geo)
                same(len(oc), len(nc), f"entry {i} {det} nclusters")
                for a, b in zip(oc, nc):
                    for s in Cls.__slots__:
                        if s == "pixels":
                            same([(p.x, p.y, p.q) for p in a.pixels], [(p.x, p.y, p.q) for p in b.pixels], f"entry {i} {det} cluster pixels")
                        else:
                            same(getattr(a, s), getattr(b, s), f"entry {i} {det} cluster {a.CID}.{s}")
                ncls += len(oc)
                oclusters[det], nclusters[det] = oc, nc
            if geo.count_active_layers(nclusters) < cfg["layers"]:
                continue
            with contextlib.redirect_stdout(io.StringIO()):
                os_ = OS.HoughSeeder(oclusters, i)
            ns = seeder.run(nclusters, i)
            nseeded += 1
            for k in ("nseeds", "ntunnels", "npairs_all", "npairs_pivot", "nclspertunnel"):
                same(getattr(os_, k), getattr(ns, k), f"entry {i} seeder {k}")
            if os_.nseeds > 0:
                for k in ("seeds", "tnlid", "coord", "npair", "tunnel_nsseds", "hough_space", "cellpairs"):
                    same(getattr(os_, k), getattr(ns, k), f"entry {i} seeder {k}")
                nseeds += os_.nseeds
                for iseed in range(min(maxfits, os_.nseeds)):
                    seed = ns.seeds[iseed]
                    oseed = OO.TrackSeed(os_.seeds[iseed], os_.tnlid[iseed], os_.coord[iseed], oclusters, os_.npair[iseed])
                    nseed = TrackSeed(seed, ns.tnlid[iseed], ns.coord[iseed], nclusters, ns.npair[iseed])
                    for k in TrackSeed.__slots__:
                        same(getattr(oseed, k), getattr(nseed, k), f"entry {i} seed {iseed} {k}")
                    r = old_fit(oseed, oclusters, old("config").Config().map)
                    t = fitter.fit_seed(nseed, nclusters)
                    for k in ("chisq", "ndof", "nll", "theta2", "params", "paramerr", "paramcov", "direction", "centroid", "points", "errors"):
                        eq(r[k], getattr(t, k), f"entry {i} seed {iseed} fit {k}")
                    same(r["success"], t.success, f"entry {i} seed {iseed} fit success")
                    nfits += 1
    if noisefile:
        import ROOT
        ON = old("noise")
        tf = ROOT.TFile(noisefile, "READ")
        for det in cfg["detectors"]:
            h1, h2 = tf.Get("h_noisescan_pix_occ_1D_" + det), tf.Get("h_noisescan_pix_occ_2D_" + det)
            with contextlib.redirect_stdout(io.StringIO()):
                ot = ON.getNoiseThreshold(h1, cfg["pTrim"], cfg["nSigma"], cfg["zeroSupp"])
                om = ON.getPixels2Mask(h1, h2, ot[2])
            c1 = [h1.GetBinContent(b) for b in range(h1.GetNbinsX() + 1)]
            nt = P.noise_threshold(c1, cfg["pTrim"], cfg["nSigma"], cfg["zeroSupp"], log=quiet)
            same(ot, nt, f"{det} noise threshold")
            c2 = [[h2.GetBinContent(bx, by) for by in range(h2.GetNbinsY() + 1)] for bx in range(h2.GetNbinsX() + 1)]
            same(om, P.pixels_to_mask(c2, matrix, nt[2]), f"{det} noise mask")
    print(f"OK entries={n} pixels={npix} clusters={ncls} errors={nerr} seeded={nseeded} seeds={nseeds} fits={nfits}")


if __name__ == "__main__":
    main()
