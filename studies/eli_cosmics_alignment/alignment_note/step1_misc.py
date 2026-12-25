from step1_common import *
### final single-stave sample of step 1: boards of the other stave crossed, and the distance hit - fitted line per plane
### 15 Dec: the final single-stave tracks of the 2.2 GeV round, no chi2 cut
set_constants(FINAL); D=load(FINS); th2=float(np.exp(mle_fit.highland_log_theta_sq(cfg["fit_theta2_pMeV"]))); full=cfg["fit_material"]["full"]; nb=[]; R=[]; sl=[]
for t in D:
    d,c,L=data(t); o=np.argsort(c[:,2]); c=c[o]; own=set(CH[cfg["det2stvchp"][d[0]][0]]); nb.append(sum(1 for q,x in zip(L.det,L.xX0) if q is not None and x>5*full and q not in own)); 
    CC=mle_fit.scattering_structure(c[:,2],L); X=np.column_stack([np.ones(5),c[:,2]-c[0,2]]); r=[]
    for k in (0,1): V=np.linalg.inv(np.eye(5)*25e-6+th2*CC[k]); b=np.linalg.solve(X.T@V@X,X.T@V@c[:,k]); r.append(c[:,k]-X@b); sl.append((k,b[1]))
    if t.chi2ndof<3: R.append(np.r_[r[0],r[1]])
nb=np.array(nb); R=np.array(R); print("boards of the other stave crossed: at least one %.3f, mean %.2f"%(np.mean(nb>0),nb.mean())); w=lambda v:(np.quantile(v,.84)-np.quantile(v,.16))/2*1e3
print("hit minus fitted line, width per plane um: x",[round(w(R[:,i]),1) for i in range(5)],"y",[round(w(R[:,5+i]),1) for i in range(5)]); sl=np.array(sl); print("slope spread x %.3f y %.3f; |slope y| 95%% %.2f"%(sl[sl[:,0]==0,1].std(),sl[sl[:,0]==1,1].std(),np.quantile(abs(sl[sl[:,0]==1,1]),.95)))
### 15 Dec: the 2.2 GeV round has no no-cut run of step 1 at HT20 and HT50; the stave-1 tracks with chi2/dof<3 of iterations 1-3 (constants changed by <1 um in between)
for it in (1,2,3): print("stave 1 iteration",it,"HT",HT[it],"tracks in the window",WIN[(it,1)],len(load(IN[(it,1)])))
