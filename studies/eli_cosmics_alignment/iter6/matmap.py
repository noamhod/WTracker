### relative theta^2 per plane crossing, in bands of chip rows / columns / per chip (momentum spectrum free, overall scale is arbitrary -> mean 1)
import mix; from mix import *
which=sys.argv[2]; par=np.load(H+"/mix_quad_const.npz")["par"]; par=np.array([.0042,.0048])
if which=="rows": ed=np.array([0,64,128,192,256,320,384,432,472,513]); lab=lambda k: np.digitize(k[:,hc["py"]],ed)-1; nb=len(ed)-1
if which=="cols": ed=np.arange(0,1025,128); ed[-1]=1025; lab=lambda k: np.digitize(k[:,hc["px"]],ed)-1; nb=len(ed)-1
if which=="chip": ed=np.arange(11); lab=lambda k: k[:,1].astype(int); nb=10
for g in mix.G: g["b"]=np.stack([np.clip(lab(T[i]),0,nb-1) for i in g["r"]]); g["bd"]=np.stack([T[i][:,hc["py"]]>=432 for i in g["r"]])
cnt=np.bincount(np.concatenate([g["b"].ravel() for g in mix.G]),minlength=nb)
def f(lw):
    w=np.exp(lw)
    for g in mix.G:
        ww=w[g["b"]]*(np.where(g["bd"],3.,1.) if which!="rows" else 1.); A=np.tril(g["z"][:,:,None]-g["z"][:,None,:],-1)*np.sqrt(ww)[:,None,:]; g["C"]=A@A.transpose(0,2,1)
    return -2*em(logL(par,"const"),nit=200)[1]
q=np.zeros(nb)
if which=="rows": q[-2:]=np.log(3)
fb=f(q); er=np.zeros(nb)
for it in range(3):
    for j in range(nb):
        s=.25; a,b=q.copy(),q.copy(); a[j]-=s; b[j]+=s; fa,fc=f(a),f(b); cu=(fa+fc-2*fb)/s**2; st=(fa-fc)/(2*s)/cu if cu>0 else np.sign(fa-fc)*s; c=q.copy(); c[j]+=np.clip(st,-.8,.8); fn=f(c); er[j]=np.sqrt(2/cu) if cu>0 else 9
        if fn<fb: q,fb=c,fn
w=np.exp(q); r=np.exp((cnt*q).sum()/cnt.sum()) if which!="rows" else np.exp((cnt*q)[:7].sum()/cnt[:7].sum())
print(which,"bands",ed.tolist(),"hits",cnt.tolist()); print("   theta^2 relative:"," ".join(f"{a/r:.2f}+-{a/r*e:.2f}" for a,e in zip(w,er)),flush=True)
