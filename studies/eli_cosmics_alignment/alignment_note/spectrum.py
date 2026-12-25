import numpy as np
### muon momentum spectrum at the detector (13 Dec, user: the setup is under a ceiling of ~2 m of, probably borated, concrete).
### Reyna's sea-level spectrum with its zenith-angle form I(p,theta) = cos^3(theta) I_V(p cos(theta)), p > 0.15 GeV at the surface, slowed in
### the ceiling: Portland concrete (PDG: Z/A, I, Sternheimer density-effect parameters), Bethe-Bloch + a small radiative term, mean (CSDA)
### range, path XCEIL/cos(theta). theta = angle of the track to the z axis (vertical). used by every simulation of the note.
MMU,ME,K=105.658,.51100,.307075
ZA,I,C_,X0,X1,A_,KK=.50274,135.2e-6,3.9464,.1301,3.0466,.07515,3.5467
XCEIL=460.   ### g/cm2: 2 m x 2.3 g/cm3
def dedx(T):
    ### MeV cm2/g of a muon of kinetic energy T [MeV]
    E=T+MMU; g=E/MMU; b2=1-1/g**2; bg2=b2*g**2; W=2*ME*bg2/(1+2*g*ME/MMU+(ME/MMU)**2); x=np.log10(np.sqrt(bg2))
    d=np.where(x>=X1,2*np.log(10)*x-C_,np.where(x>=X0,2*np.log(10)*x-C_+A_*np.clip(X1-x,0,None)**KK,0.))
    return K*ZA/b2*(.5*np.log(2*ME*bg2*W/I**2)-b2-d/2)+3e-6*E
_T=np.geomspace(1.,5e5,20000); _S=dedx(_T)
RANGE=np.concatenate([[0],np.cumsum(np.diff(_T)/(.5*(_S[1:]+_S[:-1])))])+1./_S[0]   ### g/cm2
PRANGE=np.sqrt((_T+MMU)**2-MMU**2)/1e3                                                ### GeV
IV=lambda p: .00253*p**-(.2455+1.288*np.log10(p)-.2555*np.log10(p)**2+.0209*np.log10(p)**3)
PG=np.geomspace(.01,300,6000); DP=np.gradient(PG)
beta=lambda p: p/np.sqrt(p**2+(MMU/1e3)**2)
def pdf(c,X=XCEIL,pmin=.15):
    ### momentum pdf on PG at the detector, for cos(zenith) c, under X g/cm2 of concrete (vertical thickness)
    if X<=0: ps=PG; jac=np.ones_like(PG)
    else: ps=np.interp(np.interp(PG,PRANGE,RANGE)+X/c,RANGE,PRANGE); jac=np.gradient(ps,PG)
    f=c**3*IV(ps*c)*jac*(ps*c>pmin); return f/np.sum(f*DP)
class Spectrum:
    ### draws momenta at the detector for tracks of given cos(zenith); X=0: open sky with the track angles; vertical=True: the old I_V only
    def __init__(self,X=XCEIL,vertical=False):
        self.X=X; self.vertical=vertical; self.cg=np.linspace(.45,1.,111)
        self.F=[pdf(1. if vertical else c,X) for c in self.cg]; self.CD=[np.cumsum(f*DP)/np.sum(f*DP) for f in self.F]
    def k(self,cos): return np.clip(np.rint((np.asarray(cos)-self.cg[0])/(self.cg[1]-self.cg[0])).astype(int),0,len(self.cg)-1)
    def draw(self,r,cos):
        kk=self.k(cos); u=r.random(len(kk)); out=np.empty(len(kk))
        for j in np.unique(kk): m=kk==j; out[m]=np.interp(u[m],self.CD[j],PG)
        return out
    def mixture(self,cos):
        ### the momentum pdf of a sample of tracks with these directions (each track one muon)
        kk=self.k(cos); return np.sum([self.F[j]*np.sum(kk==j) for j in np.unique(kk)],0)/len(kk)
    def numbers(self,cos):
        f=self.mixture(cos); cm=np.cumsum(f*DP); cm/=cm[-1]; q=lambda x:float(np.interp(x,cm,PG))
        return dict(median=q(.5),mean=float(np.sum(f*PG*DP)),q10=q(.1),q90=q(.9),f05=float(np.interp(.5,PG,cm)),f1=float(np.interp(1.,PG,cm)),f01=float(np.interp(.1,PG,cm)))
def track_cos(X):
    ### cos(zenith) of a track from its hits (least-squares slopes, as MSLayers)
    z=X[:,2]; dz=z-z.mean(); mx,my=(dz*X[:,0]).sum()/(dz**2).sum(),(dz*X[:,1]).sum()/(dz**2).sum(); return 1/np.sqrt(1+mx**2+my**2)
def theta_scale(p,pfit=2.2):
    ### scattering angle of a muon of momentum p over the one the fit assumes at pfit (the fit's theta has no beta; the old scripts' convention)
    ### pfit = fit_theta2_pMeV: 2.2 GeV since 15 Dec (2.4 before); the callers pass it
    return pfit*beta(pfit)/(p*beta(p))
