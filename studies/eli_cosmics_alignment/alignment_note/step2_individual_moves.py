import os; LEGACY_ROOT = os.environ["WTRACKER_LEGACY_ROOT"]  # the folder of the old code (legacy_root in local.toml)
### does letting the chips of stave 1 move individually in step 2 spoil the in-stave alignment of stave 1?
### reuses the setup of step2_tilts.py (not modified); fits on the even tracks (chi2/dof<5), judged on the odd tracks
import sys; D=LEGACY_ROOT + "/notes/eli_cosmics_pulls_chi2/analysis/alignment_note"; sys.path.insert(0,D)
src=open(D+"/step2_tilts.py").read(); src=src[:src.index('print(f"fit on')]
src=src.replace("from step2_common import *","from step2_common import *\n__file__='%s/step2_tilts.py'"%D)
exec(src)
Ns1,bs1,_=acc(ev[kind[ev]==1]); Nc,bc,_=acc(ev[kind[ev]==2]); Na,ba,_=acc(ev)
RIG=["sx","sy","sz","rx","ry","rz"]; S1C=list(range(5,10))
def look2(p,nm):
    o=[];c2=[]
    for i in od:
        c,X,L,M,tx,ty,kd,_=G[i]; Dx,Dy=DES[i]; Y=X.copy(); Y[:,0]+=Dx@p; Y[:,1]+=Dy@p; n=len(Y); q=chi2dof(Y,M); c2.append((kd,q))
        rx,ry,vx,vy=mle_fit.loo_residuals(Y[:,0],Y[:,1],Y[:,2],[SIG]*n,[SIG]*n,L,TH2)
        for k in range(n): o.append((kd,int(k in (0,n-1)),rx[k],ry[k],q))
    o=np.array(o); c2=np.array(c2); s=[]
    for kd in (1,2):
        q=o[(o[:,0]==kd)&(o[:,4]<5)]
        s.append(f"{np.median(c2[c2[:,0]==kd,1]):.3f} x {w(q[q[:,1]==0,2])*1e3:4.2f}/{w(q[q[:,1]==1,2])*1e3:5.2f} y {w(q[q[:,1]==0,3])*1e3:4.2f}/{w(q[q[:,1]==1,3])*1e3:5.2f}")
    d1=p@Ns1@p+2*p@bs1
    ### non-rigid part of the move of the stave-1 chips: what is left after the best rigid move of stave 1
    R=stave_cols(RIG); q=np.linalg.lstsq(R,p,rcond=None)[0]; r=(p-R@q).reshape(NC,NP)[5:]
    print(f"  {nm:52s} stave-1 single: {s[0]} | cross: {s[1]} | in-sample dchi2 of stave-1 single tracks {d1:+7.1f} | non-rigid max |dx|,|dy|,|dz| {abs(r[:,0]).max()*1e3:4.1f} {abs(r[:,1]).max()*1e3:4.1f} {abs(r[:,3]).max()*1e3:4.1f} um, rotz {abs(r[:,2]).max()*1e3:.2f}, tilts {abs(r[:,4]).max()*1e3:.1f} {abs(r[:,5]).max()*1e3:.1f} mrad",flush=True)
print(f"even tracks with chi2/dof<5: stave-1 single {np.sum(kind[ev]==1)}, cross {np.sum(kind[ev]==2)}; odd tracks judged: stave-1 single {np.sum(kind[od]==1)}, cross {np.sum(kind[od]==2)}")
print("  columns: median chi2/dof (all odd tracks of the kind), LOO width inner/ends [um] for chi2/dof<5")
PR=prior([list(range(10))],[4])
look2(np.zeros(NP*NC),"as now")
MODELS=(("rigid stave 1 only (step 2 as now)",stave_cols(RIG)),
        ("stave-1 chips individually: dx dy dz rotz (+ rigid rx ry)",np.hstack([stave_cols(["rx","ry"]),chipcols(S1C,[0,1,2,3])])),
        ("stave-1 chips individually: all six",chipcols(S1C,range(6))),
        ("rigid + tilts of the stave-1 chips only",np.hstack([stave_cols(RIG),chipcols(S1C,[4,5])])))
for lab,N_,b_ in (("CROSS-STAVE TRACKS ONLY",Nc,bc),("ALL TRACKS",Na,ba)):
    print(lab)
    for nm,B in MODELS:
        p,_=solve(N_,b_,PR,B); look2(p,nm)
