from step1_common import *
from step1_refit import fit
### is the small change for a z shift / stretch only the scattering term? same numbers with the scattering frozen (theta2 -> 0)
for st in (0,1):
    tr=[data(t) for t in load(IN[(4,st)])]; al,z4,p,e,n,cov,_=fit(tr,st,starts=0); B=fast_alignment.TrackBatch(tr,{d:i for i,d in enumerate(CH[st])}); zr=np.array([Z(d)-Z(REF[st]) for d in CH[st]]); r=CH[st].index(REF[st]); full=np.zeros((4,5)); full[:,[i for i in range(5) if i!=r]]=p.reshape(4,4); o=np.zeros(5)
    for nm,th in (("with scattering",B.theta2),("without",1e-30)):
        B.theta2=th; 
        for g in B.groups: g["fixedV"]=None
        f0=B.nll(*full).sum(); print("stave",st,nm,[round(B.nll(*(full+np.array([o,o,o,v]))).sum()-f0,4) for v in (.01*np.ones(5),.01*abs(zr)/80,-.01*abs(zr)/80)])
