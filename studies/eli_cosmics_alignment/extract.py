import os; LEGACY_ROOT = os.environ["WTRACKER_LEGACY_ROOT"]  # the folder of the old code (legacy_root in local.toml)
### dump every track of the alltrks pickles into flat numpy arrays (one row per hit), read-only on the pickles
import sys, os, numpy as np
sys.path.append(LEGACY_ROOT)
os.chdir(LEGACY_ROOT)
from tracker_lib import config, utils
conf = sys.argv[1]; datadir = sys.argv[2]; out = sys.argv[3]
runs = [int(r) for r in sys.argv[4].split(",")]
config.init_config(conf, False)
cfg = config.Config().map
rows = []   ### per hit
trk  = []   ### per track
itr = 0
for run in runs:
    path = f"{datadir}/{utils.format_run_number(run)}/tree_Run{run}_alltrks.pkl"
    with open(path,"rb") as h:
        for e in utils.read_pickle_stream(h):
            t = e["track"]
            dets = sorted(t.detectors, key=lambda d: t.trkcls[d].zTnoGmm)
            p = t.params
            trk.append([itr, run, e["eudaq_trigger"], len(dets), t.chi2ndof, p[0], p[1], p[2], p[3], t.maxcls, int(t.success)])
            for d in dets:
                c = t.trkcls[d]
                rows.append([itr, int(d.split("_")[1]), cfg["det2stvchp"][d][0], cfg["det2tdm"][d],
                             c.xTnoGmm, c.yTnoGmm, c.zTnoGmm, c.xTmm, c.yTmm, c.zTmm,
                             c.dxTnoGmm, c.dyTnoGmm, c.nx, c.ny, c.n, c.CID, c.x, c.y])
            itr += 1
np.savez(out, hits=np.array(rows,dtype=float), trks=np.array(trk,dtype=float),
         hitcols=np.array(["itrk","chip","stave","layer","x","y","z","xT","yT","zT","ex","ey","nx","ny","n","cid","px","py"]),
         trkcols=np.array(["itrk","run","trig","nhit","chi2ndof","x0","mx","y0","my","maxcls","success"]))
print(f"{itr} tracks, {len(rows)} hits -> {out}")
