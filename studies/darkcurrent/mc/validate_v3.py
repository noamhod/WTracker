### the final Run943-like MC against Run943, UNWEIGHTED: rates, occupancy, cluster sizes, chi2, and the 7
### kinematic BDT inputs split by population (plot via plot_fit2pop.py on the saved npz)
import sys,os,pickle,numpy as np
sys.path.append('dkstudy/mc'); sys.path.append('dkstudy'); sys.path.append('.')
import bdt_nobf as N, mceff, table, evaluate, cutflow as CF, darkkill as DK
DETS = CF.DETS
### DKVER picks the MC version (default v3)
VER = os.environ.get("DKVER","v3"); RUN = 10*int(VER.lstrip("v"))
P = DK.pop_truth(f"data/e320_dkstudy/MC943{VER}_misaligned_wbkg/runs/tree_Run{RUN}.root")
NC = dict(N.base,maxcls=99)
print("%-8s %-6s | %-9s %-9s %-9s | %-10s | %-28s | %-9s | %-8s"%("sample","HT","base/trig","chi2<3","+bfly","ncls/plane","cluster n=1..5+ [%]","maxcls<=4","chi2 med"))
for H in (1000,1250,1500):
    for nm,F,B in (("Run943",table.feats(f"HT{H}c",943),CF.B943),("MC",pickle.load(open(f"dkstudy/feat/MC943{VER}HT{H}_{RUN}.pkl","rb")),CF.B943)):
        T = [t for E in F["events"] for t in evaluate.select_event(E,N.base,None)]; ng = len(F["events"])
        c2 = np.array([t["c2"] for t in T]); bf = np.array([evaluate.in_btrfly(t,B) for t in T])
        nc = np.mean([np.mean([E["ncls"][d] for d in E["ncls"]]) for E in F["events"]])
        T2 = [t for E in F["events"] for t in evaluate.select_event(E,NC,None)]
        n = np.array([[t["cl"][d][3] for d in DETS] for t in T2]); h = [np.mean(n==k)*100 for k in range(1,5)]+[np.mean(n>=5)*100]
        print("%-8s %-6d | %9.2f %9.2f %9.2f | %10.1f | %s | %8.1f%% | %8.3f"%(nm,H,len(T)/ng,(c2<3).sum()/ng,((c2<3)&bf).sum()/ng,nc,
              " ".join(f"{x:4.1f}" for x in h),100*np.mean(n.max(1)<=4),np.median(c2)))
### the kinematic inputs at HT1250 (Run943's own calibration, as in the fit)
M = pickle.load(open(f"dkstudy/feat/MC943{VER}HT1250_{RUN}.pkl","rb")); sel = mceff.stage(M,N.base,None)
T = [t for _,t in sel]; K,Pp,_,_ = N.feats_from(*N.raw(T)); X = np.column_stack([K,Pp])
pop = np.array([P.get((i,mceff.match(t)[1]),[-1])[0] if(mceff.match(t)[0]>=3) else -1 for i,t in sel])
pop = np.where(pop>=1,1,pop)
print(f"\nMC HT1250 base tracks: core {np.mean(pop==0):.3f}  broad {np.mean(pop==1):.3f}  unmatched {np.mean(pop==-1):.3f}")
### the 7 engineered features and the 6 raw track parameters (13 columns, as in fit3pop/fit4pop)
X = np.column_stack([X,N.raw(T)[0]]); X943 = np.column_stack([N.F[943][0],N.F[943][1],N.R[943][0]])
np.savez(f"dkstudy/mc/validate_{VER}.npz",X=X,pop=pop,w=np.ones(len(X)),X943=X943)
