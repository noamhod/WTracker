### occupancy and base-track rate of extracted samples: clusters per plane (mean, common and plane-independent
### variance) and base tracks per event / good trigger.  usage: python dkstudy/mc/occ.py VAR_RUN [VAR_RUN ...]
import sys,pickle,numpy as np
sys.path.append('dkstudy/mc'); sys.path.append('dkstudy'); sys.path.append('.')
import cutflow as CF
D = ["ALPIDE_0","ALPIDE_1","ALPIDE_2","ALPIDE_3","ALPIDE_4"]
for a in sys.argv[1:]:
    F = pickle.load(open(f"dkstudy/feat/{a}.pkl","rb")); n = np.array([[E["ncls"][d] for d in D] for E in F["events"]],float)
    C = np.cov(n.T); off = C[~np.eye(5,dtype=bool)].mean(); T,_ = CF.base_tracks(F)
    print(f"{a:22s} events {len(n):6d}  clusters/plane {n.mean():6.2f} ("+" ".join(f"{x:.1f}" for x in n.mean(0))+
          f")  common var {off:6.2f}  plane-indep var {np.diag(C).mean()-off:6.2f}  base tracks/event {len(T)/len(n):.3f}")
