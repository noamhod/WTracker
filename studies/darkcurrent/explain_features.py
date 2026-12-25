### what d2, u_x, u_y and z(theta) actually are, with Run943's own numbers and one worked example
import sys,numpy as np
sys.path.append('dkstudy'); sys.path.append('.')
import bdt,knn,locus,table,compare
from tracker_lib import config
config.Config('dkstudy/conf/HT1250_940.txt'); cfg=config.Config().map
base=dict(c2min=0.2,c2max=0.7,maxcls=4)
K={r:bdt.matrix(compare.tracks(table.feats("HT1250",r),base,table.butterfly(r,cfg)),bdt.KIN) for r in (943,940)}
A,D=K[943],K[940]; NM=["xD [mm]","yD [mm]","thxz [mrad]","thyz [mrad]"]
c,Si=knn.robust_cov(A); S=np.linalg.inv(Si); sg=np.sqrt(np.diag(S)); R=S/np.outer(sg,sg)
print("beam centre c and spread sigma = sqrt(diag S), from the robust core of Run943:")
for i in range(4): print("   %-12s c=%+8.3f   sigma=%6.3f"%(NM[i],c[i],sg[i]))
print("correlation matrix of S:")
for i in range(4): print("   %-12s "%NM[i]+" ".join("%+6.3f"%R[i,j] for j in range(4)))
### principal axes: d2 = sum_k (projection on axis k / its sigma)^2
lam,E=np.linalg.eigh(S)
print("principal axes of the beam ellipse (unit vectors in (xD,yD,thxz,thyz)), with their sigma:")
for k in range(4): print("   axis %d: sigma=%7.3f   direction %s"%(k+1,np.sqrt(lam[k]),np.round(E[:,k],3)))
d2=lambda V:np.einsum('ij,jk,ik->i',V-c,Si,V-c)
dd,ds=d2(D),d2(A)
### a dark track that is inside 2 sigma in EVERY variable on its own, yet far out in d2
zD=(D-c)/sg
ok=np.all(abs(zD)<2,axis=1); j=np.argmax(np.where(ok,dd,-1))
print("\nworked example: dark track #%d"%j)
for i in range(4): print("   %-12s v=%+8.3f   (v-c)/sigma = %+5.2f"%(NM[i],D[j,i],zD[j,i]))
print("   naive sum of the four squares  = %.2f"%(zD[j]**2).sum())
print("   true d2 (with correlations)   = %.2f   -> beyond the %.0f%% contour of a gaussian beam"%(dd[j],100*np.mean(ds<dd[j])))
np.save("dkstudy/explain_example.npy",np.r_[D[j],dd[j]])
### u_y and u_x: the locus calibration
Py=locus.calib_profile(A,3,1,np.arange(20,48,0.5)); Px=locus.calib_profile(A,2,0,np.arange(-12,4,0.25))
uy=locus.resid(D[j:j+1],3,1,Py)[0]; ux=locus.resid(D[j:j+1],2,0,Px)[0]
my=np.interp(D[j,3],Py[0],Py[1]); wy=np.interp(D[j,3],Py[0],Py[2]); mx=np.interp(D[j,2],Px[0],Px[1]); wx=np.interp(D[j,2],Px[0],Px[2])
print("   u_y: at thyz=%.2f the beam's yD median is %+.2f, local width %.2f -> u_y = (%+.2f - %+.2f)/%.2f = %+.2f"%(D[j,3],my,wy,D[j,1],my,wy,uy))
print("   u_x: at thxz=%.2f the beam's xD median is %+.2f, local width %.3f -> u_x = (%+.2f - %+.2f)/%.3f = %+.2f"%(D[j,2],mx,wx,D[j,0],mx,wx,ux))
