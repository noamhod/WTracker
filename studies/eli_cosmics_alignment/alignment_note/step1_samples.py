import os; LEGACY_ROOT = os.environ["WTRACKER_LEGACY_ROOT"]  # the folder of the old code (legacy_root in local.toml)
### the input sample of every in-stave fit of 11 Dec: number of tracks, chi2 range, and which constants the reco ran with
import sys,os,glob,pickle,re,time,collections,numpy as np
P=LEGACY_ROOT; sys.path.insert(0,P); os.chdir(P)
from tracker_lib import config,utils,objects,mle_fit
S=os.path.dirname(os.path.abspath(sys.argv[0]))
config.init_config(S+"/config_step1_iteration4.txt",False); cfg=config.Config().map
txt=open(S+"/config_step1_iteration4.txt").read()
def parse(l): return {a.split(":")[0]:{k:float(v) for k,v in (q.split("=") for q in a.split(":")[1].split(","))} for a in l.split()}
sets={}
it=None
for l in txt.split("\n"):
    m=re.match(r"### Iteration (\d)",l)
    if m: it=int(m.group(1))
    m=re.match(r"#? ?misalignment = (.*)",l)
    if m and it is not None: sets[it]=parse(m.group(1))   ### the last one under each header is the combined one
zero={k:{q:0. for q in v} for k,v in sets[0].items()}
sets={-1:zero,**sets}
print({k:(v["ALPIDE_0"]["dx"],v["ALPIDE_5"]["dx"]) for k,v in sets.items()})
A="alignment/eli_cosmics_Dec2025_synced_wmatmap/"
for f in sorted(glob.glob(A+"*/*.pkl"),key=os.path.getmtime):
    D=pickle.load(open(f,"rb")); T=[e["track"] for e in D]
    c=np.array([t.chi2ndof for t in T]); n=collections.Counter(tuple(sorted({cfg["det2stvchp"][q][0] for q in t.detectors})) for t in T)
    best=[]
    for k,m in sets.items():
        cfg["misalignment"]=m; dev=0
        for t in T[:40]:
            for q in t.detectors:
                kl=t.trkcls[q]; r=utils.undo_global_offsets(utils.transform_to_real_space([kl.xmm,kl.ymm,0.],q),q); dev=max(dev,abs(r[0]-kl.xTnoGmm),abs(r[1]-kl.yTnoGmm),abs(r[2]-kl.zTnoGmm))
        best.append((dev,k))
    best.sort(); runs=collections.Counter(e.get("eudaq_run_num",e.get("run")) for e in D)
    k0=T[0].trkcls[T[0].detectors[0]]
    print(time.strftime("%H:%M",time.localtime(os.path.getmtime(f))),os.path.basename(f).split("inputs_")[1].replace("maxcls0_alwshrcls0_mlttrkpertnl1_cnstclserr_",""),"| N",len(T),dict(n),"| chi2 %.3g..%.4g med %.2f peak<3 %.2f"%(c.min(),c.max(),np.median(c),np.mean(c<3)),"| reco with constants of iteration %d (dev %.2g um, next %.2g)"%(best[0][1],best[0][0]*1e3,best[1][0]*1e3),"| err %.4f th0 %.3g runs %d"%(utils.clserr_x(k0),np.sqrt(T[0].theta2),len(runs)))
