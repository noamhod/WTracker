### the broad component of Run943 taken from the DATA: Run943 minus the (MC) core, track by track.
### a classifier MC core (truth 5/5) vs Run943 on the 6 raw track parameters gives the density ratio
### r = p_core/p_943 = c/(1-c) (classes balanced); each Run943 track then gets the broad weight
### w = max(0, 1 - (1-b) r), with (1-b) the core share of Run943's base tracks. out-of-fold by trigger for
### Run943 and by event for the MC, so no track weights itself. the efficiency is flat across phase space
### (29-32% for core and broad), so reusing reconstructed tracks as a source does not bias the shape.
### the output is the generator's phase-space file: each track's line at z = +1 mm (just behind the steel
### window, so its multiple scattering is not applied twice), its angles and its weight.
### usage: python dkstudy/mc/broad_from_data.py [CORE_SHARE]
import sys,pickle,numpy as np
sys.path.append('dkstudy/mc'); sys.path.append('dkstudy'); sys.path.append('.')
import bdt, table, mceff, cutflow as CF, darkkill as DK
CORE = float(sys.argv[1]) if(len(sys.argv)>1) else 0.64
Z0 = 1.0                                        ### mm, just behind the 0.5 mm window at z = 0
F9 = table.feats("HT1250",943); T9,G9 = CF.base_tracks(F9); X9 = DK.raw6(T9)
DK.TAG = "MC943v3"                              ### darkkill reads its MC tag from argv at import
P,run = DK.mc_truth(DK.TAG); dm = DK.mc(1250,P,run); core = dm["lab"]==0
Xc,Gc = DK.raw6([t for t,c in zip(dm["T"],core) if c]),dm["G"][core]
r9 = np.zeros(len(X9)); rc = np.zeros(len(Xc))
for k in range(5):
    a,b = DK.fold(Gc)!=k, DK.fold(G9)!=k
    X = np.vstack([Xc[a],X9[b]]); y = np.r_[np.ones(a.sum()),np.zeros(b.sum())]
    m = bdt.model().fit(X,y,sample_weight=np.where(y==1,b.sum()/a.sum(),1.0))
    c = np.clip(m.predict_proba(X9[~b])[:,1],1e-6,1-1e-6); r9[~b] = c/(1-c)
    c = np.clip(m.predict_proba(Xc[~a])[:,1],1e-6,1-1e-6); rc[~a] = c/(1-c)
w = np.clip(1-CORE*r9,0,None)
print(f"Run943 base tracks {len(X9)}, MC core {len(Xc)};  mean r on Run943 {r9.mean():.3f} (1 for a perfect ratio), on MC core {np.mean(1/rc):.3f} (same, inverted)")
print(f"core share {CORE}: broad weight sum / N = {w.sum()/len(w):.3f} (expected {1-CORE:.2f}),  clipped to 0: {100*np.mean(w==0):.1f}% of tracks,"
      f"  effective broad tracks {w.sum()**2/(w**2).sum():.0f}")
r0 = np.array([t["r0"] for t in T9]); thx = np.array([t["thx"] for t in T9]); thy = np.array([t["thy"] for t in T9])
x = r0[:,0]+np.tan(thx)*(Z0-r0[:,2]); y = r0[:,1]+np.tan(thy)*(Z0-r0[:,2])
keep = w>0
np.savez("dkstudy/mc/broad_ps_943.npz",x=x[keep],y=y[keep],z=np.full(keep.sum(),Z0),thx=thx[keep],thy=thy[keep],w=w[keep])
np.savez("dkstudy/mc/broad_from_data.npz",X9=X9,w=w,r9=r9,Xc=Xc)
print(f"wrote dkstudy/mc/broad_ps_943.npz: {keep.sum()} tracks")
