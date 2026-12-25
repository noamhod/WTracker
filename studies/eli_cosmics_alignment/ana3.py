### linearised 6-dof-per-chip alignment fit per stave (dx,dy,theta,dz,tilt_x,tilt_y) on single-stave tracks, lines profiled;
### then unbiased pulls before/after, cross-validated (fit on even tracks, evaluate on odd and vice versa)
import sys, numpy as np
d=np.load(sys.argv[1]); H=d["hits"]; hc={n:i for i,n in enumerate(d["hitcols"])}
itrk=H[:,0].astype(int); o=np.argsort(itrk,kind="stable"); H=H[o]; itrk=itrk[o]
st=np.r_[0,np.nonzero(np.diff(itrk))[0]+1]; en=np.r_[st[1:],len(itrk)]
### chip centres in the lab (TnoG), from the mean hit position per chip is not right (acceptance), use the config values
CEN={0:(0,27.4),1:(0,27.4),2:(0,27.4),3:(0,27.4),4:(0,27.4),5:(0.05,0),6:(0.05,0),7:(0.05,0),8:(0.05,0),9:(0.05,0)}
NP=6; PN=["dx[um]","dy[um]","rot[mrad]","dz[um]","tiltx[mrad]","tilty[mrad]"]
tracks=[]
for s,e in zip(st,en):
    stv=set(H[s:e,hc["stave"]])
    if(len(stv)!=1 or e-s<5): continue
    tracks.append((int(list(stv)[0]),H[s:e]))
def lsq(z,v,w):
    S=w.sum();Sz=(w*z).sum();Szz=(w*z*z).sum();D=S*Szz-Sz**2
    b=(S*(w*z*v).sum()-Sz*(w*v).sum())/D; a=((w*v).sum()-b*Sz)/S; return a,b
def jac(h,mx,my):
    ### corrected = measured + J p, per hit: rows x and y, 6 columns of its chip
    ch=int(h[hc["chip"]]); xc,yc=CEN[ch]; u=h[hc["x"]]-xc; w_=h[hc["y"]]-yc
    Jx=np.array([1,0,-w_, -mx, -mx*u, -mx*w_]); Jy=np.array([0,1,u, -my, -my*u, -my*w_])
    return ch,Jx,Jy
def fit_stave(trs,chips):
    idx={c:i for i,c in enumerate(chips)}; n=NP*len(chips); A=np.zeros((n,n)); b=np.zeros(n)
    for _,h in trs:
        z=h[:,hc["z"]]
        wx=1/h[:,hc["ex"]]**2; wy=1/h[:,hc["ey"]]**2
        _,mx=lsq(z,h[:,hc["x"]],wx); _,my=lsq(z,h[:,hc["y"]],wy)
        for ax,w,vcol in ((0,wx,"x"),(1,wy,"y")):
            X=np.c_[np.ones(len(z)),z]; Wd=np.diag(w)
            Hm=X@np.linalg.solve(X.T@Wd@X,X.T@Wd); M=Wd@(np.eye(len(z))-Hm)   ### W(I-H)
            J=np.zeros((len(z),n))
            for k,hh in enumerate(h):
                ch,Jx,Jy=jac(hh,mx,my); J[k,NP*idx[ch]:NP*idx[ch]+NP]=(Jx if ax==0 else Jy)
            v=h[:,hc[vcol]]
            A+=J.T@M@J; b+=-J.T@M@v
    ev,U=np.linalg.eigh(A); keep=ev>1e-9*ev.max()
    p=U[:,keep]@((U[:,keep].T@b)/ev[keep])
    return p, (~keep).sum()
def apply(trs,chips,p):
    idx={c:i for i,c in enumerate(chips)}; out=[]
    for s,h in trs:
        h=h.copy(); z=h[:,hc["z"]]
        _,mx=lsq(z,h[:,hc["x"]],1/h[:,hc["ex"]]**2); _,my=lsq(z,h[:,hc["y"]],1/h[:,hc["ey"]]**2)
        for k in range(len(h)):
            ch,Jx,Jy=jac(h[k],mx,my); pp=p[NP*idx[ch]:NP*idx[ch]+NP]
            h[k,hc["x"]]+=Jx@pp; h[k,hc["y"]]+=Jy@pp
        out.append((s,h))
    return out
def pulls(trs):
    P={}; 
    for s,h in trs:
        z=h[:,hc["z"]]; n=len(h)
        for ax,vc,ec in ((0,"x","ex"),(1,"y","ey")):
            v=h[:,hc[vc]]; e=h[:,hc[ec]]; w=1/e**2
            for i in range(n):
                m=np.arange(n)!=i; a,b=lsq(z[m],v[m],w[m])
                S=w[m].sum();Sz=(w[m]*z[m]).sum();Szz=(w[m]*z[m]**2).sum();D=S*Szz-Sz**2
                vt=(Szz-2*z[i]*Sz+z[i]**2*S)/D
                P.setdefault((int(h[i,hc["chip"]]),ax),[]).append((v[i]-(a+b*z[i]))/np.sqrt(e[i]**2+vt))
    return {k:np.array(v) for k,v in P.items()}
def rs(x): return 1.4826*np.median(np.abs(x-np.median(x)))
for stave,chips in ((0,[0,1,2,3,4]),(1,[5,6,7,8,9])):
    trs=[t for t in tracks if t[0]==stave]
    even=trs[0::2]; odd=trs[1::2]
    pe,nde=fit_stave(even,chips); po,ndo=fit_stave(odd,chips); pall,nda=fit_stave(trs,chips)
    print(f"\n##### stave {stave}: {len(trs)} single-stave tracks; {nda} degenerate (weak) modes removed")
    print("fitted corrections (all tracks; even-half / odd-half in brackets):")
    sc=np.array([1e3,1e3,1e3,1e3,1e3,1e3])
    for i,ch in enumerate(chips):
        print(f"  chip {ch}: "+"  ".join(f"{PN[k]}={sc[k]*pall[NP*i+k]:+7.2f} ({sc[k]*pe[NP*i+k]:+6.1f}/{sc[k]*po[NP*i+k]:+6.1f})" for k in range(NP)))
    P0=pulls(trs); P1=pulls(apply(odd,chips,pe)+apply(even,chips,po))   ### cross-validated
    ### also: only dx,dy,rot (the existing alignment model) re-fitted, z and tilts set to 0
    pe3=pe.copy(); po3=po.copy()
    for i in range(len(chips)): pe3[NP*i+3:NP*i+6]=0; po3[NP*i+3:NP*i+6]=0
    P3=pulls(apply(odd,chips,pe3)+apply(even,chips,po3))
    print("unbiased pull robust sigma (and fraction beyond 3 sigma=3): before | only dx,dy,rot | full 6-dof, cross-validated")
    for ch in chips:
        for ax in (0,1):
            a,b3,c=P0[(ch,ax)],P3[(ch,ax)],P1[(ch,ax)]
            print(f"  chip {ch} {'xy'[ax]}: {rs(a):.3f} ({np.mean(np.abs(a)>3):.3f}) | {rs(b3):.3f} ({np.mean(np.abs(b3)>3):.3f}) | {rs(c):.3f} ({np.mean(np.abs(c)>3):.3f})")
    allb=np.concatenate(list(P0.values())); all3=np.concatenate(list(P3.values())); alla=np.concatenate(list(P1.values()))
    print(f"  ALL     : {rs(allb):.3f} ({np.mean(np.abs(allb)>3):.3f}) | {rs(all3):.3f} ({np.mean(np.abs(all3)>3):.3f}) | {rs(alla):.3f} ({np.mean(np.abs(alla)>3):.3f})")
