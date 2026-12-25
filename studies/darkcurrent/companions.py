### do dark-current tracks arrive with companion hits (a shower), unlike foil positrons?
### count the OTHER clusters within R of the track on each plane, against a control point offset
### along lab y (the long chip axis), so the local random density is subtracted per event.
import sys,glob,math,statistics as st
sys.path.append('dkstudy'); sys.path.append('.')
from tracker_lib import config
config.Config(sys.argv[1]); cfg=config.Config().map
from tracker_lib import utils
import evaluate,table
run=int(sys.argv[2]); var=sys.argv[3]
dets=cfg["detectors"]; B=table.butterfly(run,cfg)
fns=sorted(glob.glob(f'data/e320_dkstudy/{var}/runs/run_{run:07d}/tree_Run{run}_[0-9].pkl'))
R=1.5; OFF=4.0
near=[];ctrl=[];ntrk=0
for fn in fns:
    with open(fn,'rb') as f:
        for ev in utils.read_pickle_stream(f):
            for t in ev.tracks:
                if(not t.success or t.maxcls>4 or not(0.2<=t.chi2ndof<=0.7)): continue
                if(not evaluate.in_btrfly({"cl":{d:(0,t.trkcls[d].x,t.trkcls[d].y) for d in t.detectors}},B)): continue
                ntrk+=1
                for d in dets:
                    own=t.trkcls[d].CID; x0,y0=t.trkcls[d].xTmm,t.trkcls[d].yTmm
                    cl=[c for c in ev.clusters.get(d,[]) if c.CID!=own]
                    near.append(sum(1 for c in cl if math.hypot(c.xTmm-x0,c.yTmm-y0)<R))
                    ctrl.append(sum(1 for c in cl if math.hypot(c.xTmm-x0,c.yTmm-(y0+OFF))<R))
a=st.mean(near) if near else float('nan'); b=st.mean(ctrl) if ctrl else float('nan')
print(f"run {run}: {ntrk} tracks   other clusters within {R} mm per plane = {a:.4f}   control ({OFF} mm away) = {b:.4f}   excess = x{a/b if b else float('nan'):.2f}")
