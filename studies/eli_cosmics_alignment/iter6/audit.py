### independent check of the material map -> Highland -> covariance -> chi2 chain
from com import *
import glob,pickle
m=cfg["fit_material"]; print("config parsed:",m)
f=.05/93.7+.05/285.7; e=1.6/178.7+.1/360; print("by hand: full %.7f extra %.7f"%(f,e),"equal:",np.isclose(m["full"],f),np.isclose(m["extra"],e))
H1=lambda x,p: 13.6/p*np.sqrt(x)*(1+.038*np.log(x))
print("theta0 [mrad] hand: full %.4f, strip %.4f | code: %.4f, %.4f | stored in the pickle: %.4f"%(1e3*H1(f,1100),1e3*H1(f+e,1100),1e3*np.sqrt(th2),1e3*np.sqrt(th2*mle_fit.scattering_weights([f+e])[0]),1e3*np.sqrt(t[0,11])))
b=1/np.sqrt(1+(105.66/1100)**2); print("muon beta at 1.1 GeV %.4f -> theta0 x%.4f"%(b,1/b))
print("row edges: ",{r:round(mle_fit.plane_xX0(r),5) for r in (0,431,431.5,432,511)})
### brute force: random kicks plane by plane, empirical covariance vs the code's
rng=np.random.default_rng(3); z=np.array([0,7.35,20,40,60,80.]); x0=[mle_fit.plane_xX0(r) for r in (100,450,200,440,300,10)]; N=400000; pos=np.zeros((N,6)); sl=np.zeros(N); yy=np.zeros(N)
for k in range(6):
    if k: yy=yy+sl*(z[k]-z[k-1])
    pos[:,k]=yy; sl=sl+rng.normal(size=N)*H1(x0[k],1100)
emp=np.cov(pos.T); code=th2*mle_fit.build_covariance_matrix_structure(z,mle_fit.scattering_weights(x0)); q=code>0; print("covariance, simulated kicks / code: min %.4f max %.4f (stat ~%.4f)"%((emp[q]/code[q]).min(),(emp[q]/code[q]).max(),np.sqrt(2/N)))
### stored reco chi2 of tracks with strip hits, recomputed from scratch here
bd=[i for i in range(NT) if np.any(T[i][:,hc["py"]]>=432)]; o=[]
for i in bd:
    k=T[i]; z=k[:,5]; w=np.array([(H1(f+(e if 432<=r<=511 else 0),1100))**2 for r in k[:,hc["py"]]]); s=0
    Cc=np.array([[sum(w[l]*(z[a]-z[l])*(z[b_]-z[l]) for l in range(len(z)) if z[l]<min(z[a],z[b_])) for b_ in range(len(z))] for a in range(len(z))]); X=np.c_[np.ones(len(z)),z]
    for q_,e_ in ((3,6),(4,7)): Vi=np.linalg.inv(np.diag(k[:,e_]**2)+Cc); r=k[:,q_]-X@np.linalg.solve(X.T@Vi@X,X.T@Vi@k[:,q_]); s+=r@Vi@r
    o.append(s/(2*len(z)-4)/CHI[i]-1)
print(f"{len(bd)} tracks with strip hits: my chi2 / stored chi2 - 1: max {np.max(np.abs(o)):.1e}")
### corrections that the code leaves out
print("log term with the whole telescope's material instead of one plane: theta^2 x%.2f"%(((1+.038*np.log(5*f))/(1+.038*np.log(f)))**2))
mx=np.array([np.polyfit(k[:,5],k[:,3],1)[0] for k in T]); my=np.array([np.polyfit(k[:,5],k[:,4],1)[0] for k in T]); s2=1+mx**2+my**2
for nm,s in (("single",TY<2),("cross",TY==2)): print(nm,"inclined path and projection, theta^2 factor: x %.2f y %.2f (mean), 95%% %.2f %.2f"%((np.sqrt(s2)*s2*(1+mx**2))[s].mean(),(np.sqrt(s2)*s2*(1+my**2))[s].mean(),np.quantile((np.sqrt(s2)*s2*(1+mx**2))[s],.95),np.quantile((np.sqrt(s2)*s2*(1+my**2))[s],.95)))
Xa=303900.; print("air: 20 mm = %.2e X0, 7.2 mm = %.2e X0; plane = %.2e X0 -> air/plane = %.1f%%"%(20/Xa,7.2/Xa,f,100*20/Xa/f)); print("air kick at 1.1 GeV over 20 mm: %.4f mrad -> %.2f um at the next plane"%(1e3*13.6/1100*np.sqrt(20/Xa)*(1+.038*np.log(5*f)),1e3*20/np.sqrt(3)*13.6/1100*np.sqrt(20/Xa)*(1+.038*np.log(5*f))))
