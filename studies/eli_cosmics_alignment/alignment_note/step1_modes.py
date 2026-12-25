from step1_common import *
from step1_refit import fit
### what the tracks say about collective movements of the five chips, iteration-4 samples, no priors
out={}
for st in (0,1):
    tr=[data(t) for t in load(IN[(4,st)])]; al,z4,p,e,n,cov,_=fit(tr,st,starts=0); B=fast_alignment.TrackBatch(tr,{d:i for i,d in enumerate(CH[st])}); z=np.array([Z(d) for d in CH[st]]); zr=z-Z(REF[st]); L=80.; r=CH[st].index(REF[st])
    full=np.zeros((4,5)); full[:,[i for i in range(5) if i!=r]]=p.reshape(4,4)
    f0=B.nll(*full).sum(); one=np.ones(5); o=np.zeros(5); lin=zr/L; qd=(zr/L)**2; s=np.sign(zr.sum()); lin=lin*s; mid=4*(lin-lin**2) # bow: 0 at both ends, 1 in the middle
    a=.010; th=1e-3
    M={"common shift x":(a*one,o,o,o),"common shift y":(o,a*one,o,o),"common shift z":(o,o,o,a*one),"common rotation (1 mrad)":(o,o,th*one,o),"shear x":(a*lin,o,o,o),"shear y":(o,a*lin,o,o),"stretch z":(o,o,o,a*lin),
       "torsion (1 mrad at the far chip)":(o,o,th*lin,o),"bow x":(a*mid,o,o,o),"bow y":(o,a*mid,o,o),"bow z":(o,o,o,a*mid),"one chip x":(a*(np.arange(5)==2),o,o,o),"one chip z":(o,o,o,a*(np.arange(5)==2))}
    print("stave",st,len(tr),"tracks")
    for k,v in M.items():
        d=[B.nll(*(full+sg*np.array(v))).sum()-f0 for sg in (1,-1)]; print(f"   {k:34s} change of -2lnL for +-10 um: {d[0]:12.4f} {d[1]:12.4f}  -> mean {np.mean(d):.4f}",flush=True); out[(st,k)]=d
    ### the gauge: priors 10x looser / tighter, and instead of priors a second fixed chip with shear and stretch removed afterwards
    zz=(z4@z4); ref=p.reshape(4,4)
    for nm,kw in (("priors x10",dict(sh=1e-4,zs=1e-4)),("priors /10",dict(sh=1e-6,zs=1e-6))):
        q=fit(tr,st,starts=0,**kw)[2].reshape(4,4); print("  ",nm,"largest change um:",(abs(q-ref).max(1)*1e3).round(3),"shear x,y, zscale",f"{z4@q[0]/zz:.1e} {z4@q[1]/zz:.1e} {z4@q[3]/zz:.1e}",flush=True)
    far=int(np.argmax(abs(z4)))
    B4=fast_alignment.TrackBatch(tr,{d:i for i,d in enumerate(al)}); fr=[i for i in range(16) if i not in (far,4+far,12+far)]
    def c2(v):
        w=np.zeros(16); w[fr]=v; return float(B4.nll(*w.reshape(4,4)).sum())
    m=Minuit(c2,np.zeros(13)); m.errordef=1; m.errors=[1e-4 if 8<=i<12 else 1e-3 for i in fr]; m.migrad(); m.hesse(); w=np.zeros(16); w[fr]=np.array(m.values); w=w.reshape(4,4)
    sh=[z4@w[k]/zz for k in (0,1,3)]
    for k,c in zip((0,1,3),sh): w[k]-=c*z4
    print("   two fixed chips instead of priors, after removing shear and stretch: valid",m.valid,"largest difference um / mrad",(abs(w-ref).max(1)*1e3).round(3),"| removed shear x,y stretch [um over 80 mm]",(np.array(sh)*80e3).round(1),flush=True)
    ### the stretch without its prior: profile of -2lnL against the stretch, everything else refitted
    C=[]
    for c in (-.01,-.003,-.001,0.,.001,.003,.01):
        def c3(v):
            w=v.reshape(4,4).copy(); w[3]+=c*z4; return ((z4@v[:4]/zz/1e-5)**2+(z4@v[4:8]/zz/1e-5)**2+(z4@v[12:]/zz/1e-5)**2)+float(B4.nll(*w).sum())
        m=Minuit(c3,p); m.errordef=1; m.errors=[1e-3]*8+[1e-4]*4+[1e-3]*4; m.migrad(); C.append((c,m.fval))
    C=np.array(C); C[:,1]-=C[3,1]; k2,k1,_=np.polyfit(C[:,0],C[:,1],2); print("   stretch profile (stretch, d -2lnL):",[(x,round(y,2)) for x,y in C],f"-> best {-k1/2/k2:.4f} +- {1/np.sqrt(k2):.4f}",flush=True)
pickle.dump(out,open(S+"/modes.pkl","wb"))
