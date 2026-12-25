### a cut that follows the signal's CURVED locus instead of a straight-axis ellipse:
###   u = (v - median_signal(angle)) / width_signal(angle)
### in the y plane (yD vs thy, the chromatic banana) and the x plane (xD vs thx).
### calibrated on a signal run; Run940 borrows Run943's calibration (same magnets).
import numpy as np
def calib_profile(A,ix,iy,edges,minn=30):
    c=[];m=[];w=[]
    for a,b in zip(edges[:-1],edges[1:]):
        k=(A[:,ix]>=a)&(A[:,ix]<b)
        if(k.sum()<minn): continue
        v=A[k,iy]; c.append(0.5*(a+b)); m.append(np.median(v)); w.append(0.5*(np.percentile(v,84)-np.percentile(v,16)))
    return np.array(c),np.array(m),np.array(w)
def resid(A,ix,iy,P):
    c,m,w=P
    ### interpolate inside, hold the end values outside the calibrated range
    return (A[:,iy]-np.interp(A[:,ix],c,m))/np.interp(A[:,ix],c,w)
