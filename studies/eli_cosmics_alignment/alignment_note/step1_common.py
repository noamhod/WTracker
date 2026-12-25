### 15 Dec: the 2.2 GeV round (config_2200MeV_final.txt via common_2200.py); before: config_step1_iteration4.txt of the 2.4 GeV round
from common_2200 import *
from iminuit import Minuit
set_constants(("1",4))   ### step-1 conditions: the in-stave constants of its iteration 4, no stave move, no tilts
sets=S1
### the input sample of every step-1 fit (the windows actually used, from the chi2 range of the stored tracks: iteration 2 used <3, not the <2 of its config comment)
IN={(0,0):"HT20*stave0_refALPIDE_4/*20chisq60*",(0,1):"HT20*stave1_refALPIDE_9/*30chisq80*",(1,0):"HT20*stave0_refALPIDE_4/*iter0_4chisq12*",(1,1):"HT20*stave1_refALPIDE_9/*iter0_chisq3*",
    (2,0):"HT50*stave0_refALPIDE_4/*iter1_chisq3*",(2,1):"HT50*stave1_refALPIDE_9/*iter1_chisq3*",(3,0):"HT100*stave0_refALPIDE_4/*iter2_chisq3*",(3,1):"HT100*stave1_refALPIDE_9/*iter2_chisq3*",
    (4,0):"HT100*stave0_refALPIDE_4/*iter3_chisq2*",(4,1):"HT100*stave1_refALPIDE_9/*iter3_chisq2*"}
WIN={(0,0):"20--60",(0,1):"30--80",(1,0):"4--12",(1,1):"$<3$",(2,0):"$<3$",(2,1):"$<3$",(3,0):"$<3$",(3,1):"$<3$",(4,0):"$<2$",(4,1):"$<2$"}
HT={0:(20,3),1:(20,3),2:(50,8),3:(100,9),4:(100,9)}
def load(pat): return [e["track"] for e in pickle.load(open(glob.glob(A+pat+".pkl")[0] if not pat.startswith("/") else glob.glob(pat)[0],"rb"))]
FINS=PLOT+"HT100_minpairs9_singlestaves/*final_nocuts_singlestave_alltrks.pkl"   ### the single-stave tracks of the final reco, no chi2 cut
def data(t):
    c=[t.trkcls[q] for q in t.detectors]
    return (list(t.detectors),np.array([[k.xTnoGmm,k.yTnoGmm,k.zTnoGmm,utils.clserr_x(k),utils.clserr_y(k),mle_fit.plane_xX0(k.y)] for k in c]),mle_fit.MSLayers(c))
