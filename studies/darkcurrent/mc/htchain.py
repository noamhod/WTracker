### the core-tuned efficiency chain at every HT binning (first 600 MC events), next to the data rates
import sys,os,pickle,numpy as np
sys.path.append('dkstudy/mc'); sys.path.append('dkstudy'); sys.path.append('.')
import mceff,table,evaluate
from tracker_lib import config
config.Config('dkstudy/conf/HT1250_940.txt'); cfg=config.Config().map
B943=table.butterfly(943,cfg); B940=table.butterfly(940,cfg)
RW=np.load("dkstudy/mc/reweight.npz"); W5={tuple(k):x for k,x in zip(RW["all5"],RW["w5"]) if k[0]<600}; S5=sum(W5.values())
W=dict(c2min=-1,c2max=1e30,maxcls=4,btrfly=False); C=dict(W,c2min=0.2,c2max=0.7)
ALL=dict(W,maxcls=99,geo=False,tunnel=False,shared=False)
def eff(F,cuts):
    f={(i,mceff.match(t)[1]) for i,t in mceff.stage(F,cuts,B943) if mceff.match(t)[0]==5}
    return sum(W5.get(k,0.) for k in f)/S5
print(" HT   | MC (core-tuned) eff per 5-plane particle: seeding  base   chi2-win  butterfly  chi2+bfly | data /trig: 943 base  940 base  943 chi2+bf  940 chi2+bf")
for H in (500,750,1000,1250,1500,2000,2500):
    fn="dkstudy/feat/"+("MC943_10.pkl" if H==1250 else f"MC943HT{H}_10.pkl")
    if(not os.path.isfile(fn)): continue
    F=pickle.load(open(fn,"rb")); F={"events":[E for E in F["events"] if E["trg"]<600]}
    Fd=table.feats(f"HT{H}c",943); Fd9=table.feats(f"HT{H}",940)
    d=lambda X,c,B: f"{evaluate.rate(X,c,B)[2]:6.2f}" if X is not None else "   -  "
    print(f" {H:5d}|  {100*eff(F,ALL):5.1f}%  {100*eff(F,W):5.1f}%  {100*eff(F,C):5.1f}%   {100*eff(F,dict(W,btrfly=True)):5.1f}%   {100*eff(F,dict(C,btrfly=True)):5.1f}%"
          f"     |  {d(Fd,W,None)}    {d(Fd9,W,None)}     {d(Fd,dict(C,btrfly=True),B943)}      {d(Fd9,dict(C,btrfly=True),B940)}",flush=True)
