from step2_common import *
### what do the cross-stave tracks see that the present procedure does not correct? a linear fit of small extra corrections per chip,
### on top of the final constants, with the single- AND cross-stave tracks with chi2/dof<5 (the window of step 2).
### per chip k: dx, dy, rotation about z (th), shift in z (dz), tilt about x (al: z grows with y), tilt about y (be: z grows with x).
### a hit at (x,y) on chip k, track slopes tx,ty, moves at fixed z by  dX = dx - th*v - tx*(dz+al*v+be*u),  dY = dy + th*u - ty*(dz+al*v+be*u)
### (u,v: position relative to the mean hit of the chip). chip ALPIDE_4 is the reference (all six fixed); the shear and the stretch of the
### whole detector are held at zero as in step 1 (they are invisible to all tracks). the models below are subsets (linear maps of fewer parameters)
CUT=float(sys.argv[1]) if len(sys.argv)>1 else 5.
T=load(FIN["all"]); NP=6; NC=10
R=[]
for t in T:
    ds,X,L=hits(t); CC,M=weights(X,L)
    if chi2dof(X,M)>=CUT: continue
    R.append([np.array([int(q[7:]) for q in ds]),X,M,np.polyfit(X[:,2],X[:,0],1)[0],np.polyfit(X[:,2],X[:,1],1)[0],int(len({stave(q) for q in ds})==2),CC])
ch=np.concatenate([r[0] for r in R]); XX=np.vstack([r[1] for r in R]); C0=np.array([XX[ch==k,:2].mean(0) for k in range(NC)]); Z0=np.array([XX[ch==k,2].mean() for k in range(NC)])
print(len(R),"tracks with chi2/dof <",CUT,"(cross:",sum(r[5] for r in R),")"); print("chip mean hit x,y,z:",np.round(np.column_stack([C0,Z0]),2).tolist())
def design(r):
    c,X,M,tx,ty=r[:5]; n=len(c); u=X[:,0]-C0[c,0]; v=X[:,1]-C0[c,1]; Dx=np.zeros((n,NP*NC)); Dy=np.zeros((n,NP*NC))
    for i in range(n):
        o=NP*c[i]; Dx[i,o:o+NP]=[1,0,-v[i],-tx,-tx*v[i],-tx*u[i]]; Dy[i,o:o+NP]=[0,1,u[i],-ty,-ty*v[i],-ty*u[i]]
    return Dx,Dy
NN=np.zeros((NP*NC,NP*NC)); bb=np.zeros(NP*NC); c20=0; DD=[]
for r in R:
    Dx,Dy=design(r); X,M=r[1],r[2]; DD.append((Dx,Dy))
    NN+=Dx.T@M[0]@Dx+Dy.T@M[1]@Dy; bb+=Dx.T@M[0]@X[:,0]+Dy.T@M[1]@X[:,1]; c20+=X[:,0]@M[0]@X[:,0]+X[:,1]@M[1]@X[:,1]
### weak modes: shear x, shear y, stretch of all ten chips (zeta = z - mean z), held at zero within s (as in step 1)
ze=Z0-Z0.mean(); s=1e-5; PR=np.zeros((NP*NC,NP*NC))
for j in (0,1,3):
    g=np.zeros(NP*NC); g[j::NP]=ze/(ze@ze); PR+=np.outer(g,g)/s**2
def solve(B,nm,quiet=False):
    ### parameters q with p = B q; chips ALPIDE_4 removed by B
    N_=B.T@(NN+PR)@B; b_=B.T@bb; q=-np.linalg.solve(N_,b_); dc=-(q@b_)  ### chi2 change = -b'N^-1 b
    if not quiet: print(f"{nm:52s} {B.shape[1]:3d} par  chi2 {c20:.0f} -> {c20+q@N_@q+2*q@b_:.0f}  (lower by {-(q@N_@q+2*q@b_):.0f})")
    return B@q,np.sqrt(np.diag(B@np.linalg.inv(N_)@B.T))
def sel(cols,chips=range(NC)):
    ### one free parameter per (chip, column)
    L=[NP*k+j for k in chips if k!=4 for j in cols]; B=np.zeros((NP*NC,len(L)))
    for i,a in enumerate(L): B[a,i]=1
    return B
S1=[k for k in range(5,10)]
def stave_modes(which):
    ### rigid move of stave 1 (3 shifts, 3 rotations about its middle-chip pivot) and optionally its shear x/y and stretch relative to stave 0
    pv=np.array([C0[7,0],C0[7,1],Z0[7]]); cols=[]
    for m in which:
        p=np.zeros(NP*NC)
        for k in S1:
            o=NP*k; dxy=np.array([C0[k,0],C0[k,1],Z0[k]])-pv
            if m=="sx": p[o]=dxy[2]
            if m=="sy": p[o+1]=dxy[2]
            if m=="st": p[o+3]=dxy[2]
            if m=="x": p[o]=1
            if m=="y": p[o+1]=1
            if m=="z": p[o+3]=1
            if m=="rz": p[o]=-dxy[1]; p[o+1]=dxy[0]; p[o+2]=1
            if m=="rx": p[o+1]=-dxy[2]; p[o+3]=dxy[1]; p[o+4]=1     ### y -> y - a z, z -> z + a y, chip tilts with z growing with y
            if m=="ry": p[o]=dxy[2]; p[o+3]=-dxy[0]; p[o+5]=-1     ### x -> x + b z, z -> z - b x: z falls with x
        cols.append(p)
    return np.array(cols).T
RIG=["x","y","z","rx","ry","rz"]
MOD={"rigid stave move only (check: must be ~0)":stave_modes(RIG),
     "rigid + shear x,y + stretch of stave 1":stave_modes(RIG+["sx","sy","st"]),
     "per chip dx,dy,rotation (as steps 1+2, all tracks)":sel([0,1,2]),
     "per chip dz":sel([3]),
     "per chip tilts (about x and y)":sel([4,5]),
     "per chip tilt about y":sel([5]),
     "per chip tilt about x":sel([4]),
     "per chip dz + tilts":sel([3,4,5]),
     "per chip all six":sel(range(6))}
OUT={}
for nm,B in MOD.items(): OUT[nm]=solve(B,nm)
p,e=OUT["per chip all six"]; NAM=["dx um","dy um","rot mrad","dz um","tilt x mrad","tilt y mrad"]; SC=[1e3,1e3,1e3,1e3,1e3,1e3]
for k in range(NC): print(f"ALPIDE_{k}: "+"  ".join(f"{NAM[j]} {p[NP*k+j]*SC[j]:+6.2f}+-{e[NP*k+j]*SC[j]:.2f}" for j in range(NP)))
p2,e2=OUT["per chip dz + tilts"]
print("dz + tilts only:"); [print(f"ALPIDE_{k}: "+"  ".join(f"{NAM[j]} {p2[NP*k+j]*SC[j]:+6.2f}+-{e2[NP*k+j]*SC[j]:.2f}" for j in (3,4,5))) for k in range(NC)]
p3,e3=OUT["rigid + shear x,y + stretch of stave 1"]
pickle.dump({"C0":C0,"Z0":Z0,"OUT":OUT,"cut":CUT,"ntrk":len(R)},open(S+f"/extra_cut{int(CUT)}.pkl","wb"))
### halves (alternating tracks), for the full model
for h in (0,1):
    NN_=np.zeros_like(NN); bb_=np.zeros_like(bb)
    for i,(r,(Dx,Dy)) in enumerate(zip(R,DD)):
        if i%2!=h: continue
        X,M=r[1],r[2]; NN_+=Dx.T@M[0]@Dx+Dy.T@M[1]@Dy; bb_+=Dx.T@M[0]@X[:,0]+Dy.T@M[1]@X[:,1]
    B=sel([3,4,5]); q=-np.linalg.solve(B.T@(NN_+PR)@B,B.T@bb_); pp=B@q
    print(f"half {h}: dz um",np.round(pp[3::NP]*1e3,1).tolist(),"\n        tilt x mrad",np.round(pp[4::NP]*1e3,2).tolist(),"\n        tilt y mrad",np.round(pp[5::NP]*1e3,2).tolist())
### closure: the same tracks with simulated hits of a perfectly aligned detector (5 um, the scattering of the fit): the fit must find nothing
rng=np.random.default_rng(5); NNs=np.zeros_like(NN); bbs=np.zeros_like(bb)
for r,(Dx,Dy) in zip(R,DD):
    X,M,CC=r[1],r[2],r[6]
    h=[np.linalg.cholesky(np.eye(len(X))*SIG**2+TH2*C)@rng.normal(size=len(X)) for C in CC]
    NNs+=Dx.T@M[0]@Dx+Dy.T@M[1]@Dy; bbs+=Dx.T@M[0]@h[0]+Dy.T@M[1]@h[1]
for nm in ("per chip tilts (about x and y)","per chip dz + tilts","rigid + shear x,y + stretch of stave 1"):
    B=MOD[nm]; N_=B.T@(NNs+PR)@B; b_=B.T@bbs; q=-np.linalg.solve(N_,b_); pp=B@q; e=np.sqrt(np.diag(B@np.linalg.inv(N_)@B.T)); m=e>0
    print(f"simulation, perfect alignment, {nm}: chi2 lower by {-q@b_:.1f} for {B.shape[1]} parameters; pulls of the fitted values: rms {np.sqrt(np.mean((pp[m]/e[m])**2)):.2f}")
