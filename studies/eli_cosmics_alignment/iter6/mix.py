### split the true position error from scattering: per track -2lnL of x and y residuals (line projected out, REML) for a grid of scattering angles,
### with free weights per angle (= free momentum spectrum, EM). the position errors are fitted on top. all tracks, no chi2 cut.
from com import *
from scipy.optimize import minimize
K=sys.argv[1] if len(sys.argv)>1 else "quad"; XY=np.load(H+"/corr.npz")[K] if K!="none" else None
off=np.r_[0,np.cumsum(n)]
G=[]   ### groups by number of hits
for m in np.unique(n):
    r=np.where(n==m)[0]
    if len(r)<20 and False: continue
    xy=np.stack([ (XY[off[i]:off[i+1]] if XY is not None else T[i][:,[hc["x"],hc["y"]]]) for i in r]); k=np.stack([T[i] for i in r])
    G.append(dict(r=r,m=m,x=xy[:,:,0],y=xy[:,:,1],z=k[:,:,hc["z"]],C=np.stack([C[i] for i in r]),ch=k[:,:,1].astype(int),wx=np.minimum(k[:,:,hc["ny"]],4).astype(int)-1,wy=np.minimum(k[:,:,hc["nx"]],4).astype(int)-1,ex=k[:,:,hc["ex"]],ey=k[:,:,hc["ey"]]))
TH=1e-3*np.geomspace(0.02,60,28)     ### rad per plane (full-chip material); 0.238 mrad = 1.1 GeV
def errs(g,par,model):
    if model=="scale": return g["ex"]*par[0],g["ey"]*par[1]
    if model=="const": return np.full_like(g["x"],par[0]),np.full_like(g["y"],par[1])
    if model=="chip":  return par[:10][g["ch"]],par[10:][g["ch"]]
    if model=="width": return par[:4][g["wx"]],par[4:][g["wy"]]
def logL(par,model):
    L=np.zeros((NT,len(TH)))
    for g in G:
        ex,ey=errs(g,np.abs(np.asarray(par)),model); I=np.eye(g["m"]); X=np.stack([np.ones_like(g["z"]),g["z"]-g["z"][:,:1]],2)
        for v,e in ((g["x"],ex),(g["y"],ey)):
            V=(e**2)[:,None,:,None]*I+TH[None,:,None,None]**2*g["C"][:,None]
            Vi=np.linalg.inv(V); XV=X.transpose(0,2,1)[:,None]@Vi; A=XV@X[:,None]; u=XV@v[:,None,:,None]
            q=np.einsum("ti,taij,tj->ta",v,Vi,v)-np.einsum("taij,taij->ta",u,np.linalg.solve(A,u))
            L[g["r"]]+=-0.5*(q+np.linalg.slogdet(V)[1]+np.linalg.slogdet(A)[1])
    return L
def em(L,w=None,nit=300):
    w=np.full(len(TH),1/len(TH)) if w is None else w; m=L.max(1,keepdims=True); E=np.exp(L-m)
    for _ in range(nit):
        p=E*w; s=p.sum(1,keepdims=True); w=(p/s).mean(0)
    return w,float((np.log(s)+m).sum()),p/s
ST={"scale":[1.,1.],"const":[.005,.005],"chip":[.005]*20,"width":[.0047,.0055,.0046,.010,.0056,.0057,.0053,.010]}
if __name__=="__main__":
    for model in ("scale","const","width","chip"):
        p0=np.array(ST[model]); f=lambda q: -2*em(logL(q*p0,model))[1]
        ### coordinate parabola steps: cheap and robust for nearly uncorrelated parameters
        q=np.ones(len(p0)); fb=f(q); err=np.ones(len(p0))
        for it in range(3 if model!="chip" else 2):
            for j in range(len(q)):
                h_=0.04; a,b=q.copy(),q.copy(); a[j]-=h_; b[j]+=h_; fa,fc=f(a),f(b); cu=(fa+fc-2*fb)/h_**2; s=(fa-fc)/(2*h_)/cu if cu>0 else 0; c=q.copy(); c[j]+=np.clip(s,-.15,.15); fn=f(c); err[j]=np.sqrt(2/cu) if cu>0 else np.nan
                if fn<fb: q,fb=c,fn
        L=logL(q*p0,model); w,l,po=em(L,nit=1000)
        u=1e3 if model!="scale" else 1
        print(f"{K} {model:6s} -2lnL {-2*l:.1f}  "+" ".join(f"{u*a:.2f}+-{u*b:.2f}" for a,b in zip(q*p0,err*p0)),flush=True)
        np.savez(H+f"/mix_{K}_{model}.npz",par=q*p0,w=w,TH=TH,post=po)
    p=13.6*0  # noqa
    print("theta [mrad]",np.round(1e3*TH,2)); print("weights %",np.round(100*w,1))
