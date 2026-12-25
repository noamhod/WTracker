### fit the two board thicknesses (as theta^2 ratios to one Si+Kapton plane) with a free momentum spectrum and free constant hit errors
import mix,sys; from mix import *; import boards; from boards import *
def prep(**kw):
    L=[layers(i,**kw) for i in range(NT)]; B=[(cov(i,l,0,0),cov(i,l,1,0)-cov(i,l,0,0),cov(i,l,0,1)-cov(i,l,0,0)) for i,l in enumerate(L)]
    for g in mix.G: g["B"]=[np.stack([B[i][q] for i in g["r"]]) for q in range(3)]
    return L
def val(a,b,s,sel=None,full=False):
    for g in mix.G: g["C"]=g["B"][0]+a*g["B"][1]+b*g["B"][2]
    L=logL([s[0],s[1]],"const"); L=L if sel is None else L[sel]; r=em(L,nit=400); return (-2*r[1],r[0]) if full else -2*r[1]
def mini(p0,sel=None,fix=()):
    p=np.log(np.array(p0,float)); f=lambda q: val(np.exp(q[0]),np.exp(q[1]),np.exp(q[2:]),sel); fb=f(p); e=np.full(4,np.nan); st=[.35,.35,.05,.05]
    for it in range(4):
        for j in range(4):
            if j in fix: continue
            a,b=p.copy(),p.copy(); a[j]-=st[j]; b[j]+=st[j]; fa,fc=f(a),f(b); cu=(fa+fc-2*fb)/st[j]**2
            c=p.copy(); c[j]+=np.clip((fa-fc)/(2*st[j])/cu,-3*st[j],3*st[j]) if cu>0 else (-st[j] if fa<fc else st[j]); fn=f(c); e[j]=np.sqrt(2/cu) if cu>0 else np.nan
            for q_,v_ in ((c,fn),(a,fa),(b,fc)):
                if v_<fb: p,fb=q_.copy(),v_
    return np.exp(p),e,fb
if __name__=="__main__":
    import time; t0=time.time(); prep()
    old=[C[i] for i in range(NT)]
    for g in mix.G: g["C"]=np.stack([old[i] for i in g["r"]])
    b0=-2*em(logL([.0042,.0048],"const"),nit=400)[1]; print(f"config map (R=18.4 strip at the plane): -2lnL {b0:.0f}   ({time.time()-t0:.0f}s)")
    p,e,f=mini([3,1e-4,.0042,.0048],fix=(1,)); print(f"no other board, own strip free: {f-b0:+.0f}  own {p[0]:.1f} ({100*e[0]:.0f}%)  err {1e3*p[2]:.2f} {1e3*p[3]:.2f}",flush=True)
    p,e,f=mini([8,8,.0042,.0048]); print(f"CAD map, both free: {f-b0:+.0f}  own {p[0]:.1f} (+-{100*e[0]:.0f}%)  other {p[1]:.1f} (+-{100*e[1]:.0f}%)  err {1e3*p[2]:.2f}+-{1e3*p[2]*e[2]:.2f} {1e3*p[3]:.2f}+-{1e3*p[3]*e[3]:.2f}",flush=True)
    print("CAD map, both = 18.4 (1.6 mm FR-4 + glue): %+.0f; both = 17.0: %+.0f   (%.0fs)"%(val(18.4,18.4,p[2:])-b0,val(17,17,p[2:])-b0,time.time()-t0))
    f2,w=val(p[0],p[1],p[2:],full=True); np.savez(H+f"/cadfit_{K}.npz",p=p,e=e,w=w,TH=TH)
    for nm,s in (("stave 0 only",TY==0),("stave 1 only",TY==1),("cross",TY==2)):
        q,e,f=mini(p,sel=s,fix=(2,3)); z0=val(q[0],1e-4,q[2:],sel=s); print(f"  {nm}: own {q[0]:.1f} (+-{100*e[0]:.0f}%) other {q[1]:.1f} (+-{100*e[1]:.0f}%)",flush=True)
