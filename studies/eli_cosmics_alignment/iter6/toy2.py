from toy import *; import sys; M=sys.modules["toy"]
from opt import mode
from scipy.optimize import brentq
hl=lambda x: 13.6*np.sqrt(x)*(1+.038*np.log(x)); x=brentq(lambda x: hl(x+1.6/178.7+.1/360)**2-3*hl(x)**2,1e-3,.03); print("base x/X0 if the strip is 1.6 mm FR4 and R=3: %.4f, K %.2f"%(x,hl(x)))
M.Cnow=[Cg(k[:,hc["z"]],np.where(k[:,hc["py"]]>=432,3.,1.)) for k in T]; M.th2=th2*(1100/700)**2
def toyc(K,R,s,e):
    for k in T: k[:,hc["ex"]]=e[0]; k[:,hc["ey"]]=e[1]
    return M.toy(K,R,0,s,nrep=1)
c=toyc(1.49,3,(.0042,.0048),(.0042,.0048)); a=np.load(H+"/fig.npz")["after"]
for nm,v in (("toy",c),("data after",a)): print(nm,"mode all %.2f single %.2f cross %.2f"%(mode(v),mode(v[TY<2]),mode(v[TY==2])),sh(v))
