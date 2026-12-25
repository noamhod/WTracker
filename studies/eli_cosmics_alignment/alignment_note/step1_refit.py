from step1_common import *
### redo the in-stave fits of all iterations: same cost, same priors, three starts. compare with the constants in the config
def fit(tr,st,sh=1e-5,zs=1e-5,starts=2,quiet=False):
    al=[d for d in CH[st] if d!=REF[st]]; B=fast_alignment.TrackBatch(tr,{d:i for i,d in enumerate(al)}); z=np.array([Z(d)-Z(REF[st]) for d in al]); zz=(z*z).sum()
    def cost(p):
        x,y,t,dz=p.reshape(4,4); return ((z@x/zz/sh)**2+(z@y/zz/sh)**2 if sh else 0.)+((z@dz/zz/zs)**2 if zs else 0.)+float(B.nll(x,y,t,dz).sum())
    lim=[(-.5,.5)]*8+[(-.05,.05)]*4+[(-.5,.5)]*4; rng=np.random.default_rng(7); r=[]
    for k in range(starts+1):
        lo,hi=np.array(lim).T; m=Minuit(cost,np.zeros(16) if k==0 else .6*(hi-lo)*(rng.random(16)-.5)); m.errordef=1; m.limits=lim; m.errors=[1e-3]*8+[1e-4]*4+[1e-3]*4
        for _ in range(5):
            m.migrad()
            if m.valid: break
        m.hesse(); r.append(m)
    b=min(r,key=lambda q:q.fval); p=np.array(b.values); e=np.array(b.errors); n=sum(np.max(np.abs(np.array(q.values)-p)/e)<.1 for q in r)
    return al,z,p,e,n,np.array(b.covariance),cost
if __name__=="__main__":
    out={}
    for st in (0,1):
        for it in range(5):
            tr=[data(t) for t in load(IN[(it,st)])]; al,z,p,e,n,cov,_=fit(tr,st); x,y,t,dz=p.reshape(4,4); zz=(z*z).sum(); old,new=sets[it-1],sets[it]; dev=[0,0,0,0]; res={}
            for i,d in enumerate(al):
                a,b=utils.rotate(t[i],old[d]["dx"],old[d]["dy"]); v=[a+x[i],b+y[i],old[d]["dz"]+dz[i],old[d]["theta"]+t[i]]; res[d]=v
                for k,q in enumerate(("dx","dy","dz","theta")): dev[k]=max(dev[k],abs(v[k]-new[d][q]))
            tors=z@t/zz; g=np.zeros(16); g[8:12]=z/zz; print(f"iteration {it} stave {st}: {len(tr)} tracks, {n}/3 starts; minus config: dx {dev[0]*1e3:.2f} dy {dev[1]*1e3:.2f} dz {dev[2]*1e3:.2f} um theta {dev[3]*1e3:.3f} mrad | largest step dx {abs(x).max()*1e3:.2f} dy {abs(y).max()*1e3:.2f} dz {abs(dz).max()*1e3:.2f} um th {abs(t).max()*1e3:.3f} mrad | shear x {z@x/zz:.1e} y {z@y/zz:.1e} zscale {z@dz/zz:.1e} torsion {tors:.2e} +- {np.sqrt(g@cov@g):.1e} rad/mm",flush=True)
            print("     errors um/mrad: dx",(e[:4]*1e3).round(2),"dy",(e[4:8]*1e3).round(2),"th",(e[8:12]*1e3).round(3),"dz",(e[12:]*1e3).round(2),flush=True); out[(it,st)]=dict(p=p,e=e,cov=cov,n=len(tr),starts=n,res=res)
    pickle.dump(out,open(S+"/refit.pkl","wb"))
