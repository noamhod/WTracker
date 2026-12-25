from step2_common import *
### apply the extra corrections of step2_extra.py (fitted with chi2/dof<5) to ALL final tracks and look again: chi2/dof, widths of the
### leave-one-out residuals and pulls, and the slopes of dy vs x and dy vs y per chip for cross-stave tracks (the features of the alignment plots)
E=pickle.load(open(S+"/extra_cut5.pkl","rb")); C0=E["C0"]; NP=6
T=load(FIN["all"]); w=lambda v:(np.quantile(v,.84)-np.quantile(v,.16))/2
MODS=["none","rigid + shear x,y + stretch of stave 1","per chip dz","per chip tilts (about x and y)","per chip dz + tilts","per chip all six"]
def shift(c,X,tx,ty,p):
    u=X[:,0]-C0[c,0]; v=X[:,1]-C0[c,1]; q=p.reshape(10,NP)[c]; dzz=q[:,3]+q[:,4]*v+q[:,5]*u
    Y=X.copy(); Y[:,0]+=q[:,0]-q[:,2]*v-tx*dzz; Y[:,1]+=q[:,1]+q[:,2]*u-ty*dzz; return Y
G=[]
for t in T:
    ds,X,L=hits(t); CC,M=weights(X,L); c=np.array([int(q[7:]) for q in ds]); G.append((c,X,L,M,np.polyfit(X[:,2],X[:,0],1)[0],np.polyfit(X[:,2],X[:,1],1)[0],int(len({stave(q) for q in ds})==2),stave(ds[0])))
RES={}
for nm in MODS:
    p=np.zeros(10*NP) if nm=="none" else E["OUT"][nm][0]; tr=[]; hi=[]
    for i,(c,X,L,M,tx,ty,cr,s0) in enumerate(G):
        Y=shift(c,X,tx,ty,p); n=len(Y); tr.append((cr,s0,chi2dof(Y,M)))
        rx,ry,vx,vy=mle_fit.loo_residuals(Y[:,0],Y[:,1],Y[:,2],[SIG]*n,[SIG]*n,L,TH2)
        for k in range(n): hi.append((i,c[k],int(k in (0,n-1)),rx[k],ry[k],rx[k]/np.sqrt(SIG**2+vx[k]),ry[k]/np.sqrt(SIG**2+vy[k]),Y[k,0],Y[k,1],ty))
    tr=np.array(tr); hi=np.array(hi); RES[nm]=(tr,hi); it=hi[:,0].astype(int)
    print(f"\n### {nm}")
    for pn,m in (("single-stave",tr[:,0]==0),("cross-stave",tr[:,0]==1)):
        c2=tr[m,2]; print(f"  {pn}: median chi2/dof {np.median(c2):.2f}, >3 {100*np.mean(c2>3):.1f}%, >10 {100*np.mean(c2>10):.1f}%")
        for oc,on in ((0,"inner"),(1,"outer")):
            h=hi[m[it]&(tr[it,2]<5)&(hi[:,2]==oc)]; print(f"     {on}: residual width x {w(h[:,3])*1e3:.2f} y {w(h[:,4])*1e3:.2f} um, pull x {w(h[:,5]):.3f} y {w(h[:,6]):.3f}")
    h=hi[(tr[it,0]==1)&(tr[it,2]<5)&(abs(hi[:,4])<.05)]; sl=[]
    for k in range(10):
        q=h[h[:,1]==k]; a=np.polyfit(q[:,7],q[:,4],1)[0]*1e3; b=np.polyfit(q[:,8],q[:,4],1)[0]*1e3; sl.append((a,b))
    print("  cross-stave, slope of dy vs x [um/mm]:"," ".join(f"{k}:{a:+.2f}" for k,(a,b) in enumerate(sl)))
    print("  cross-stave, slope of dy vs y [um/mm]:"," ".join(f"{k}:{b:+.2f}" for k,(a,b) in enumerate(sl)))
pickle.dump(RES,open(S+"/apply_step2.pkl","wb"))
