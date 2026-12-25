from step1_common import *
from types import SimpleNamespace as NS
### can the cross-stave tracks see what step 1 cannot? stave-1 move with the 6 rigid parameters, plus a stretch, a shear and a torsion of stave 1 relative to stave 0.
### tracks: the cross-stave tracks of 10 Dec (hits only), positions recomputed with the in-stave constants of iteration 4 and zero stave move, 5 um errors, all the material, 2.4 GeV
D=[e["track"] for e in pickle.load(open(glob.glob("alignment/eli_cosmics_Dec2025_synced/HT100*allstaves_afterstavealignment_crossstavealignment_iter6/*nocuts*.pkl")[0],"rb"))]
D=[t for t in D if len({cfg["det2stvchp"][q][0] for q in t.detectors})==2]; print(len(D),"cross-stave tracks")
C0=np.loadtxt("notes/eli_cosmics_pulls_chi2/analysis/alignment_note/round_10december/stave_constants.txt")[-1]; p0=np.r_[C0[:3],np.radians(C0[3:])]; print("start",p0*1e3)
PV=np.array([.05,0,47.2]); th2=float(np.exp(mle_fit.highland_log_theta_sq(cfg["fit_theta2_pMeV"])))
def move(H,mov,p,q):
    ### q: shear x, shear y, stretch, torsion of stave 1 (per mm, about its middle chip), applied before the rigid move
    X=H.copy(); R=config.stave_rotation(*p[3:]); Y=H[mov]-PV; z=Y[:,2].copy(); Y=np.column_stack([Y[:,0]+q[0]*z-q[3]*z*Y[:,1],Y[:,1]+q[1]*z+q[3]*z*Y[:,0],z*(1+q[2])]); X[mov]=(R@Y.T).T+PV+p[:3]; return X
rec=[]
RUNS=[]
for t in D:
    ds=list(t.detectors); H=[]
    for q in ds:
        k=t.trkcls[q]; H.append(utils.undo_global_offsets(utils.transform_to_real_space([k.xmm,k.ymm,0.],q),q))
    H=np.array(H); mov=np.array([cfg["det2stvchp"][q][0]==1 for q in ds]); X=move(H,mov,p0,np.zeros(4)); o=np.argsort(X[:,2]); H,mov,X=H[o],mov[o],X[o]; ds=[ds[i] for i in o]
    c=[NS(det=q,xTnoGmm=r[0],yTnoGmm=r[1],zTnoGmm=r[2]) for q,r in zip(ds,X)]; L=mle_fit.MSLayers(c); Cx,Cy=mle_fit.scattering_structure(X[:,2],L)
    W=[np.linalg.inv(np.linalg.cholesky(np.eye(len(ds))*.005**2+th2*C)) for C in (Cx,Cy)]; rec.append((H,mov,W))
def res(r,v):
    H,mov,W=r; X=move(H,mov,v[:6],v[6:]); A=np.column_stack([np.ones(len(X)),X[:,2]]); o=[]
    for k in (0,1):
        LA=W[k]@A; y=W[k]@X[:,k]; o.append(y-LA@np.linalg.solve(LA.T@LA,LA.T@y))
    return np.concatenate(o)
ST=np.array([1e-4]*3+[1e-6]*3+[1e-6]*3+[1e-7])
def fit(R,v0,free,nit=8):
    v=v0.copy()
    for it in range(nit):
        A=0;g=0;c2=0
        for r in R:
            e=res(r,v); J=np.column_stack([(res(r,v+np.eye(10)[k]*ST[k])-res(r,v-np.eye(10)[k]*ST[k]))/(2*ST[k]) for k in free]); A=A+J.T@J; g=g+J.T@e; c2+=e@e
        d=-np.linalg.solve(A,g); v[free]+=d
        if np.all(abs(d)<ST[free]*.02): break
    return v,np.linalg.inv(A),c2
v=np.r_[p0,np.zeros(4)]; c=lambda r,v: res(r,v)@res(r,v)/(2*len(r[0])-4)
for _ in range(2):
    sel=[r for r in rec if c(r,v)<3]; v,_c,_2=fit(sel,v,list(range(6)))
NAM=["dx um","dy um","dz um","rotx mrad","roty mrad","rotz mrad","shear x um/80mm","shear y um/80mm","stretch um/80mm","torsion mrad/80mm"]; SC=np.array([1e3]*6+[80e3]*3+[80e3])
def show(nm,v,C,fr,c2): print(nm,f"chi2 {c2:.1f}"," | ".join(f"{NAM[k]} {v[k]*SC[k]:+.3f}+-{np.sqrt(C[i,i])*SC[k]:.3f}" for i,k in enumerate(fr)),flush=True)
print(len(sel),"tracks with chi2/dof<3")
b=list(range(6)); r6=fit(sel,v,b); show("rigid (6)",r6[0],r6[1],b,r6[2])
n9=b+[6,7,8]
c6=r6[2]
def both(nm,S_,v0=r6[0]):
    a=fit(S_,v0,b); q=fit(S_,a[0],n9); e=np.sqrt(np.diag(q[1])); print(f"{nm:34s} {len(S_):5d} trk  rigid chi2 {a[2]:8.1f} -> 9 par {a[2]-q[2]:6.1f} lower | shear x {q[0][6]*80e3:+7.1f}+-{e[6]*80e3:5.1f} y {q[0][7]*80e3:+7.1f}+-{e[7]*80e3:5.1f} stretch {q[0][8]*80e3:+6.1f}+-{e[8]*80e3:4.1f} um/80mm | roty {q[0][4]*1e3:+.2f}+-{e[4]*1e3:.2f} rotx {q[0][3]*1e3:+.2f}+-{e[3]*1e3:.2f} mrad dz {q[0][2]*1e3:.1f}+-{e[2]*1e3:.1f} (rigid {a[0][2]*1e3:.1f})",flush=True); return a,q
A_,Q=both("all, chi2/dof<3",sel)
for s in (2.,1.2): both(f"chi2/dof<{s}",[r for r in sel if c(r,Q[0])<s])
both("chi2/dof<10",[r for r in rec if c(r,Q[0])<10])
both("first half",sel[:len(sel)//2]); both("second half",sel[len(sel)//2:])
sl=np.array([abs((r[0][-1,0]-r[0][0,0])/(r[0][-1,2]-r[0][0,2])) for r in sel]); md=np.median(sl)
both(f"|slope x|<{md:.2f}",[r for r,q in zip(sel,sl) if q<md]); both(f"|slope x|>{md:.2f}",[r for r,q in zip(sel,sl) if q>=md])
### closure: the same tracks with simulated hits (5 um, the scattering of the fit), a perfectly rigid stave 1: the three extra parameters must come out 0. then with the fitted deformation put in
rng=np.random.default_rng(3)
def toy(v):
    o=[]
    for H,mov,W in sel:
        X=move(H,mov,v[:6],v[6:]); A=np.column_stack([np.ones(len(X)),X[:,2]]); Y=X.copy()
        for k in (0,1):
            LA=W[k]@A; ab=np.linalg.solve(LA.T@LA,LA.T@(W[k]@X[:,k])); Y[:,k]=A@ab+np.linalg.solve(W[k],rng.normal(size=len(X)))
        ### undo the move for the hits of stave 1 (Newton on the exact move)
        G=H.copy()
        for _ in range(4): G+=Y-move(G,mov,v[:6],v[6:])
        ### a hit stays on its chip: only x,y are measured, z follows from the chip plane -> project along the track
        dz=H[:,2]-G[:,2]; sx=[np.linalg.lstsq(A,X[:,k],rcond=None)[0][1] for k in (0,1)]; G[:,0]+=sx[0]*dz; G[:,1]+=sx[1]*dz; G[:,2]=H[:,2]; o.append((G,mov,W))
    return o
both("simulation, rigid stave 1",toy(A_[0]),A_[0]); both("simulation, deformed as fitted",toy(Q[0]),A_[0])
