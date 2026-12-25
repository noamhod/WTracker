from step2_common import *
### which tracks can measure a tilt of each chip (about x and about y), and in which alignment step does it belong?
### per chip k: dx, dy, rotation about z (th), dz, tilt al (z grows with y: about x), tilt be (z grows with x: about y), linear, on top of
### the final constants (as step2_extra.py). fitted with the EVEN tracks (chi2/dof<5) of a chosen kind, judged on the ODD tracks.
T=load(FIN["all"]); NP=6; NC=10; w=lambda v:(np.quantile(v,.84)-np.quantile(v,.16))/2
G=[]
for t in T:
    ds,X,L=hits(t); CC,M=weights(X,L); c=np.array([int(q[7:]) for q in ds]); sv={stave(q) for q in ds}
    G.append((c,X,L,M,np.polyfit(X[:,2],X[:,0],1)[0],np.polyfit(X[:,2],X[:,1],1)[0],(2 if len(sv)==2 else list(sv)[0]),chi2dof(X,M)))
ch=np.concatenate([g[0] for g in G]); XX=np.vstack([g[1] for g in G]); C0=np.array([XX[ch==k,:2].mean(0) for k in range(NC)]); Z0=np.array([XX[ch==k,2].mean() for k in range(NC)])
def design(g):
    c,X,L,M,tx,ty=g[:6]; n=len(c); u=X[:,0]-C0[c,0]; v=X[:,1]-C0[c,1]; Dx=np.zeros((n,NP*NC)); Dy=np.zeros((n,NP*NC))
    for i in range(n):
        o=NP*c[i]; Dx[i,o:o+NP]=[1,0,-v[i],-tx,-tx*v[i],-tx*u[i]]; Dy[i,o:o+NP]=[0,1,u[i],-ty,-ty*v[i],-ty*u[i]]
    return Dx,Dy
DES=[design(g) for g in G]
good=np.array([g[7]<5 for g in G]); kind=np.array([g[6] for g in G]); idx=np.arange(len(G)); ev=idx[good&(idx%2==0)]; od=idx[idx%2==1]
def acc(sel):
    N=np.zeros((NP*NC,NP*NC)); b=np.zeros(NP*NC); c2=0
    for i in sel:
        Dx,Dy=DES[i]; X,M=G[i][1],G[i][3]; N+=Dx.T@M[0]@Dx+Dy.T@M[1]@Dy; b+=Dx.T@M[0]@X[:,0]+Dy.T@M[1]@X[:,1]; c2+=X[:,0]@M[0]@X[:,0]+X[:,1]@M[1]@X[:,1]
    return N,b,c2
def prior(groups,refs,s=1e-5):
    ### shear x, shear y, stretch of each group of chips held at zero; the reference chips: all six parameters held at zero
    rows=[]
    for gr in groups:
        ze=np.zeros(NC); ze[gr]=Z0[gr]-Z0[gr].mean()
        for j in (0,1,3): g=np.zeros(NP*NC); g[j::NP]=ze/(ze@ze); rows.append(g)
    for r in refs:
        for j in range(NP): g=np.zeros(NP*NC); g[NP*r+j]=1; rows.append(g)
    R=np.array(rows); return R.T@R/s**2
def solve(N,b,PR,B=None):
    if B is None: B=np.eye(NP*NC)
    A_=B.T@(N+PR)@B; q=-np.linalg.solve(A_,B.T@b); return B@q, B@np.linalg.inv(A_)@B.T
### a common tilt of all five chips of one stave: invisible to the tracks of that stave? (plane z = z_k + be*(x - x0) for all its chips)
Ns,bs,c2s=acc(idx[good&(kind==0)]); chk=[]
for nm,cols in (("common tilt of stave 0 about y, 1 mrad",(5,0)),("common tilt of stave 0 about x, 1 mrad",(4,1)),("tilt of ALPIDE_2 alone about y, 1 mrad",None)):
    p=np.zeros(NP*NC)
    if cols:
        for k in range(5): p[NP*k+cols[0]]=1e-3; p[NP*k+3]=1e-3*(C0[k,cols[1]]-C0[:5,cols[1]].mean())
    else: p[NP*2+5]=1e-3
    print(f"  chi2 change of the stave-0 tracks (chi2/dof<5, {c2s:.0f}): {nm}: {p@Ns@p+2*p@bs:+.1f}")
### stave-level corrections of stave 1 (chips 5-9) about the pivot of step 2: shifts, rotation about z, tilts, shears, stretch
Pv=np.array([0.05,0.,47.2]); S1=range(5,10)
def stave_cols(names):
    B=np.zeros((NP*NC,len(names)))
    for i,nm in enumerate(names):
        for k in S1:
            cx,cy=C0[k]-Pv[:2]; dz=Z0[k]-Pv[2]; o=NP*k
            if nm=="sx": B[o,i]=1
            if nm=="sy": B[o+1,i]=1
            if nm=="sz": B[o+3,i]=1
            if nm=="rz": B[o,i]=-cy; B[o+1,i]=cx; B[o+2,i]=1
            if nm=="ty": B[o+5,i]=1; B[o+3,i]=cx           ### tilt: z grows with x
            if nm=="tx": B[o+4,i]=1; B[o+3,i]=cy           ### tilt: z grows with y
            if nm=="hx": B[o,i]=dz                          ### shear in x
            if nm=="hy": B[o+1,i]=dz
            if nm=="st": B[o+3,i]=dz                        ### stretch
            if nm=="ry": B[o,i]=dz; B[o+5,i]=-1; B[o+3,i]=-cx   ### rigid rotation about y = shear x - tilt
            if nm=="rx": B[o+1,i]=-dz; B[o+4,i]=1; B[o+3,i]=cy  ### rigid rotation about x = tilt - shear y
    return B
def chipcols(chips,cols):
    L=[NP*k+j for k in chips for j in cols]; B=np.zeros((NP*NC,len(L)))
    for i,a in enumerate(L): B[a,i]=1
    return B
def look(p,nm):
    o=[];c2=[]
    for i in od:
        g=G[i]; Dx,Dy=DES[i]; c,X,L,M,tx,ty,kd,_=g; Y=X.copy(); Y[:,0]+=Dx@p; Y[:,1]+=Dy@p; n=len(Y); q=chi2dof(Y,M); c2.append((kd==2,q))
        rx,ry,vx,vy=mle_fit.loo_residuals(Y[:,0],Y[:,1],Y[:,2],[SIG]*n,[SIG]*n,L,TH2)
        for k in range(n): o.append((kd==2,int(k in (0,n-1)),rx[k],ry[k],ty,q,c[k],X[k,0]-C0[c[k],0],X[k,1]-C0[c[k],1]))
    o=np.array(o); c2=np.array(c2); s=[]
    for cr in (0,1):
        q=o[(o[:,0]==cr)&(o[:,5]<5)]
        s.append(f"{np.median(c2[c2[:,0]==cr,1]):.2f} {w(q[q[:,1]==0,3])*1e3:4.1f}/{w(q[q[:,1]==1,3])*1e3:4.1f} {w(q[(q[:,1]==0)&(abs(q[:,4])>.3),3])*1e3:4.1f}/{w(q[(q[:,1]==1)&(abs(q[:,4])>.3),3])*1e3:4.1f}")
    q=o[(o[:,0]==1)&(o[:,5]<5)&(abs(o[:,3])<.05)]; sl=[]
    for k,ax in ((4,7),(5,7),(4,8),(5,8),(8,8),(9,8)):
        m=q[:,6]==k; sl.append(np.polyfit(q[m,ax],q[m,3],1)[0]*1e3)
    print(f"  {nm:58s} "+" | ".join(s)+" | "+" ".join(f"{x:+5.2f}" for x in sl),flush=True)
    return o
print(f"fit on {len(ev)} even tracks with chi2/dof<5 (single {np.sum(kind[ev]<2)}, cross {np.sum(kind[ev]==2)}); judged on the {len(od)} odd tracks")
print(f"  {'':58s} single: median, y width inner/ends, at |ty|>0.3 | cross: same | cross dy slope um/mm: 4 vs x, 5 vs x, 4,5,8,9 vs y")
res={}
look(np.zeros(NP*NC),"as now (flat, untilted chips)")
Ns,bs,_=acc(ev[kind[ev]<2]); Nc,bc,_=acc(ev[kind[ev]==2]); Na,ba,_=acc(ev)
ST=[list(range(5)),list(range(5,10))]
### A: step 1 as now, refitted (no tilts): control
pA,_=solve(Ns,bs,prior(ST,[4,9]),chipcols([0,1,2,3,5,6,7,8],[0,1,2,3])); look(pA,"single-stave tracks, dx dy dz rot per chip (control)")
### B: step 1 + tilts per chip, single-stave tracks only, references 4 and 9
pB,cB=solve(Ns,bs,prior(ST,[4,9]),chipcols([0,1,2,3,5,6,7,8],range(6))); look(pB,"single-stave tracks, + tilts per chip (step 1)")
### B then step 2 as now (rigid stave 1) / extended, cross tracks
for nm,cols in (("rigid stave 1 (step 2 as now)",["sx","sy","sz","rx","ry","rz"]),("rigid + its own tilt, shear and stretch",["sx","sy","sz","rz","tx","ty","hx","hy","st"])):
    B=stave_cols(cols); q,_=solve(Nc,bc+Nc@pB,np.zeros_like(Nc),B); res[nm]=pB+q; look(pB+q,"  then cross-stave tracks: "+nm)
    if "tilt" in nm: print("     stave-1 tilt about x %.2f, about y %.2f mrad; shear x %.2f, y %.2f um over 80 mm; stretch %.1f um over 80 mm"%(*(np.linalg.lstsq(B,q,rcond=None)[0][[4,5]]*1e3),*(np.linalg.lstsq(B,q,rcond=None)[0][[6,7]]*80e3),np.linalg.lstsq(B,q,rcond=None)[0][8]*80e3))
### C: tilts per chip from the cross-stave tracks alone, and from all tracks, reference ALPIDE_4
pC,cC=solve(Nc,bc,prior([list(range(10))],[4]),chipcols([k for k in range(10) if k!=4],range(6))); look(pC,"cross-stave tracks, 6 per chip, ref. 4")
pD,cD=solve(Na,ba,prior([list(range(10))],[4]),chipcols([k for k in range(10) if k!=4],range(6))); look(pD,"all tracks, 6 per chip, ref. 4 (one combined fit)")
### E/F: step 2 extended: the rigid move of stave 1 + a tilt of every chip but ALPIDE_4 (nothing else changes), with all / with the cross tracks
BE=np.hstack([stave_cols(["sx","sy","sz","rx","ry","rz"]),chipcols([k for k in range(10) if k!=4],[4,5])])
pE,cE=solve(Na,ba,prior([list(range(10))],[4]),BE); look(pE,"all tracks: rigid stave 1 + tilts of 9 chips (step 2+)")
pF,_=solve(Nc,bc,prior([list(range(10))],[4]),BE); look(pF,"cross tracks: rigid stave 1 + tilts of 9 chips")
### G: step 1 with tilts (single), then step 2+ (rigid + tilts of 9 chips) with all tracks on top
pG,_=solve(Na,ba+Na@pB,prior([list(range(10))],[4]),BE); look(pB+pG,"step 1 + tilts (single), then step 2+ (all tracks)")
print("tilts per chip relative to the reference chip of its stave (4 or 9) [mrad]: about x (al) | about y (be)")
def rel(p,cv,k,j):
    r=4 if k<5 else 9; a=np.zeros(NP*NC); a[NP*k+j]=1; a[NP*r+j]-=1; return (p@a)*1e3, np.sqrt(a@cv@a)*1e3
for k in [0,1,2,3,5,6,7,8]:
    print(f"  ALPIDE_{k}: "+"  ".join(f"{lab} " + " ".join("%+5.2f+-%.2f"%rel(p,cv,k,j) for j in (4,5)) for lab,p,cv in (("single",pB,cB),("cross",pC,cC),("all",pD,cD))))
for lab,p,cv in (("single",pB,cB),("cross",pC,cC)):
    pass
a=np.array([[rel(pB,cB,k,j)[0] for j in (4,5)] for k in [0,1,2,3,5,6,7,8]]).ravel(); b=np.array([[rel(pD,cD,k,j)[0] for j in (4,5)] for k in [0,1,2,3,5,6,7,8]]).ravel(); c=np.array([[rel(pC,cC,k,j)[0] for j in (4,5)] for k in [0,1,2,3,5,6,7,8]]).ravel()
print("correlation of the in-stave tilts: single vs cross %.2f, single vs all %.2f"%(np.corrcoef(a,c)[0,1],np.corrcoef(a,b)[0,1]))
print("stave 1 vs stave 0 (chip 9 vs chip 4) from the combined fit: al %.2f+-%.2f, be %.2f+-%.2f mrad"%(pD[NP*9+4]*1e3,np.sqrt(cD[NP*9+4,NP*9+4])*1e3,pD[NP*9+5]*1e3,np.sqrt(cD[NP*9+5,NP*9+5])*1e3))
### the same two models fitted with the ODD half (for 2-fold cross-fitting in step2_figs.py: every track corrected with the other half)
og=idx[good&(idx%2==1)]; Ns2,bs2,_=acc(og[kind[og]<2]); Na2,ba2,_=acc(og)
pB2,_=solve(Ns2,bs2,prior(ST,[4,9]),chipcols([0,1,2,3,5,6,7,8],range(6))); pE2,_=solve(Na2,ba2,prior([list(range(10))],[4]),BE)
print("step 2 + tilts (all tracks): tilts relative to ALPIDE_4 [mrad], even half | odd half")
for k in range(10):
    if k!=4: print(f"  ALPIDE_{k}: about x {pE[NP*k+4]*1e3:+5.2f}+-{np.sqrt(cE[NP*k+4,NP*k+4])*1e3:.2f} | {pE2[NP*k+4]*1e3:+5.2f}   about y {pE[NP*k+5]*1e3:+5.2f}+-{np.sqrt(cE[NP*k+5,NP*k+5])*1e3:.2f} | {pE2[NP*k+5]*1e3:+5.2f}")
v1=np.array([pE[NP*k+j] for k in range(10) if k!=4 for j in (4,5)]); v2=np.array([pE2[NP*k+j] for k in range(10) if k!=4 for j in (4,5)])
print("  correlation of the two halves %.2f"%np.corrcoef(v1,v2)[0,1])
qE=np.linalg.lstsq(BE,pE,rcond=None)[0]; print("  rigid move of stave 1 in the same fit: shifts %.2f %.2f %.2f um, rotations about x,y,z %.3f %.3f %.3f mrad"%(*(qE[:3]*1e3),*(qE[3:6]*1e3)))
### per stave or per chip? the same step-2 fit (all even tracks, on top of the rigid move of stave 1) with one tilt common to all five chips of
### stave 1 (each chip turned about its own centre, the chips not moved), with tilts per chip of one stave only, and with a tilt per chip everywhere (= E)
print("per stave or per chip (all tracks, on top of the rigid move of stave 1; in-sample chi2 drop of the even tracks in brackets):")
RIG=["sx","sy","sz","rx","ry","rz"]
for nm,B in (("one common tilt of stave 1 (2 extra)",stave_cols(RIG+["tx","ty"])),
             ("a tilt per chip of stave 1 only (10 extra)",np.hstack([stave_cols(RIG),chipcols(range(5,10),[4,5])])),
             ("a tilt per chip of stave 0 only, ref. 4 (8 extra)",np.hstack([stave_cols(RIG),chipcols(range(0,4),[4,5])])),
             ("a tilt per chip, all but ALPIDE_4 (18 extra)",BE)):
    p,_=solve(Na,ba,prior([list(range(10))],[4]),B); res["kind:"+nm]=p; look(p,nm+" [%.0f]"%(-(p@Na@p+2*p@ba)))
for lab,j in (("about x",4),("about y",5)):
    v=np.array([pE[NP*k+j] for k in range(10)])*1e3; m0,m1=v[:5].mean(),v[5:].mean()
    print(f"  tilts of E {lab}: stave-0 mean {m0:+.2f}, stave-1 mean {m1:+.2f} mrad (difference {m1-m0:+.2f}); chip-to-chip rms around the stave means {np.sqrt(np.mean(np.r_[v[:5]-m0,v[5:]-m1]**2)):.2f} mrad")
pickle.dump({"C0":C0,"Z0":Z0,"pB":pB,"cB":cB,"pC":pC,"pD":pD,"cD":cD,"pE":pE,"cE":cE,"pF":pF,"res":res,"B":{"p_even":pB,"p_odd":pB2},"E":{"p_even":pE,"p_odd":pE2}},open(S+"/tilts_step.pkl","wb"))
