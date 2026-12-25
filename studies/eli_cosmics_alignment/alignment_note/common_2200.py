import os; LEGACY_ROOT = os.environ["WTRACKER_LEGACY_ROOT"]  # the folder of the old code (legacy_root in local.toml)
### shared set-up of the 2.2 GeV round (15 Dec): the frozen final config (config_2200MeV_final.txt), the constants of every iteration of the
### three steps parsed from its comment log, a switch to put any of them into the config map, and the loaders of the fitter pickles
import sys,os,glob,pickle,re,numpy as np
P=LEGACY_ROOT; sys.path.insert(0,P); os.chdir(P)
from tracker_lib import config,utils,objects,mle_fit,fast_alignment
S=os.path.dirname(os.path.abspath(__file__))
CONF=S+"/config_2200MeV_final.txt"
config.init_config(CONF,False); cfg=config.Config().map
A="alignment/eli_cosmics_Dec2025_synced_wmatmap_2200MeV/"
PLOT=S+"/plotruns_2200/alignment/eli_cosmics_Dec2025_synced_wmatmap_2200MeV/"   ### the no-cut plot runs on the final reco (made for the note)
TXT=open(CONF).read()
def parse(l): return {a.split(":")[0]:{k:float(v) for k,v in (q.split("=") for q in a.split(":")[1].split(","))} for a in l.split()}
def block(a,b): i=TXT.index(a); return TXT[i:TXT.index(b,i)] if b else TXT[i:]
def iters(txt):
    ### the last misalignment line under each "### Iteration N" header (step 1: the combined one of both staves)
    out={}; it=None
    for l in txt.split("\n"):
        m=re.match(r"(?:# )?### Iteration (\d)",l)
        if m: it=int(m.group(1))
        m=re.match(r"#? ?misalignment = (.*)",l)
        if m and it is not None: out[it]=parse(m.group(1))
    return out
S1=iters(block("### STEP #1","### STEP #3")); S3=iters(block("### STEP #3","### STEP #2"))
S1[-1]={k:{q:0. for q in v} for k,v in S1[0].items()}
MOVE={}; it=None
for l in block("### STEP #2","[GLOBALALIGNMENT]").split("\n"):
    m=re.match(r"#? ?### Iteration (\d)",l)
    if m: it=int(m.group(1)); MOVE[it]={}
    m=re.match(r"#? ?(delta\w+)\s*=\s*0:0 1:(\S+)",l)
    if m and it is not None: MOVE[it][m.group(1)]=float(m.group(2))
ZEROMOVE={k:0. for k in ("deltax","deltay","deltaz","deltathetax","deltathetay","deltathetaz")}
### every set of constants: (step, iteration) -> (misalignment, stave-1 move)
SETS={("1",k):(v,ZEROMOVE) for k,v in S1.items()}
SETS.update({("2",k):(S1[4],v) for k,v in MOVE.items()})
SETS.update({("3",k):(v,MOVE[4]) for k,v in S3.items()})
FINAL=("3",4)
def set_constants(key):
    ### put one set of constants into the config map (misalignment and the rigid move of stave 1), as config.py builds them
    mis,mv=SETS[key]; cfg["misalignment"]=mis
    T=[mv["deltathetax"]*np.pi/180.,mv["deltathetay"]*np.pi/180.,mv["deltathetaz"]*np.pi/180.]; D=[mv["deltax"],mv["deltay"],mv["deltaz"]]
    M=config.stave_rotation(*T)-np.eye(3); sm=cfg["stave_move"][1]
    sm.update({"on":any(v!=0 for v in D+T),"D":D,"T":T,"M":M.tolist()})
    mle_fit._FRAMES["cfg"]=None
set_constants(FINAL)
def local_hit(kl,q):
    ### the hit in the noG frame with the constants now in the config
    return utils.undo_global_offsets(utils.transform_to_real_space([kl.xmm,kl.ymm,0.],q),q)
def load(pat): return [e["track"] for e in pickle.load(open(glob.glob(pat)[0],"rb"))]
CH={0:[f"ALPIDE_{i}" for i in range(5)],1:[f"ALPIDE_{i}" for i in range(5,10)]}; REF={0:"ALPIDE_4",1:"ALPIDE_9"}
STV=lambda d: cfg["det2stvchp"][d][0]
Z=lambda d: cfg["rdetectors"][d][2]
