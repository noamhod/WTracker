### one pass over a run's event pickles -> compact per-track records, so every cut downstream
### is a cheap re-evaluation instead of another pass over hundreds of MB of pixels.
### usage: python dkstudy/extract.py CONF.txt OUT.pkl
import sys,os,glob,pickle,math
sys.path.append('.')
from tracker_lib import config
CONF,OUT = sys.argv[1],sys.argv[2]
config.Config(CONF)
from tracker_lib import utils, selections
cfg = config.Config().map
run = utils.get_run_from_file(cfg["inputfile"])
rundir = os.path.dirname(cfg["inputfile"])+f"/run_{run:07d}"
bad = set()
bt = f"{rundir}/beam_quality/tree_Run{run}_BadTriggers.pkl"
if(os.path.isfile(bt)): bad = set(int(t) for t in pickle.load(open(bt,'rb')))
fns = [f for f in sorted(glob.glob(f"{rundir}/tree_Run{run}_[0-9]*.pkl")) if utils.is_event_stream_pkl(f)]
dets = cfg["detectors"]
events = []; nall = 0; nbad = 0
for fn in fns:
    with open(fn,'rb') as f:
        for ev in utils.read_pickle_stream(f):
            nall += 1
            if(int(ev.trigger) in bad): nbad += 1; continue
            nc = ev.nclusters if(isinstance(ev.nclusters,dict)) else {}
            E = {"trg":int(ev.trigger),"shut":ev.epics_shutter,"par":ev.epics_parity,
                 "ncls":{d:nc.get(d,0) for d in dets},"ntnl":getattr(ev,"ntunnels",-1),"trk":[]}
            for t in ev.tracks:
                r0,rN,rW,rF,rD = utils.get_track_point_at_extremes(t,ismultiproc=False)
                d = t.direction
                thx = math.atan2(d[0],d[2]); thy = math.atan2(d[1],d[2])
                cl = {}
                for det in t.detectors:
                    c = t.trkcls[det]
                    dx,dy = utils.res_track2cluster(det,t.detectors,t.points,t.direction,t.centroid)
                    ### MC only: the truth pid of the cluster (-999 for data, <0 for background)
                    tr = getattr(c,"truth",None)
                    pid = tr["pid"] if(tr is not None) else -999
                    cl[det] = (c.CID,c.x,c.y,c.n,c.nx,c.ny,c.xTmm,c.yTmm,c.zTmm,dx,dy,pid)
                E["trk"].append({
                    "tnl":t.tunnelid,"ok":bool(t.success),"c2":t.chi2ndof,"maxcls":t.maxcls,
                    "nint":getattr(t,"nintersections",-1),"th2":t.theta2,
                    "thx":thx,"thy":thy,"r0":list(r0),"rN":list(rN),"rW":list(rW),"rF":list(rF),"rD":list(rD),
                    "geo":bool(selections.pass_geoacc_selection(t,ismultiproc=False)),
                    "cl":cl})
            events.append(E)
pickle.dump({"run":run,"conf":CONF,"nall":nall,"nbad":nbad,"events":events},open(OUT,'wb'),protocol=pickle.HIGHEST_PROTOCOL)
ntr = sum(len(e["trk"]) for e in events)
print(f"run {run}: {nall} events, {nbad} bad, {len(events)} good, {ntr} tracks -> {OUT}")
