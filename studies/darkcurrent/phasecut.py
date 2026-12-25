### a phase-space cut: is this track consistent with the BEAM of this run?
### the four straight-track parameters at the first plane, (x0, thx, y0, thy), and a Mahalanobis
### distance with the run's own robust covariance. the distance is invariant under the linear map
### x(z) = x0 + thx*(z-z0), so it finds each run's waist by itself - no per-run waist plane needed,
### and a run whose butterfly pinch sits off the chip (949) just gets a wider ellipse.
### Run940 has no beam, so it borrows the calibration of Run943: same dipole, same XCOR.
import math,numpy as np

def vec(t):
    return np.array([t["r0"][0], t["thx"]*1e3, t["r0"][1], t["thy"]*1e3])

### robust centre and covariance: median start, then iterate keeping the d2<chi2_4(99%) core so
### the dark-current and combinatorial tails of a signal run do not inflate the beam ellipse
def calib(T,niter=5,keep=13.28):
    V = np.array([vec(t) for t in T])
    c = np.median(V,axis=0); S = np.cov(V.T)
    for _ in range(niter):
        D = V-c; d2 = np.einsum('ij,jk,ik->i',D,np.linalg.inv(S),D)
        core = V[d2<keep]
        c = core.mean(axis=0); S = np.cov(core.T)
        ### truncating a 4D gaussian at d2<k shrinks each variance by F6(k)/F4(k), which is
        ### 0.9709 at the 99% point (scipy.stats.chi2) - undo it so the ellipse is the beam's own
        S = S/0.9709
    return c,np.linalg.inv(S)

def d2(t,c,Si):
    D = vec(t)-c
    return float(D@Si@D)

### the likelihood ratio between two gaussian ellipses - the optimal discriminant when the two
### populations have DIFFERENT shapes, which the dark current does: it focuses 450 mm upstream of
### the tracker, so its (x0,thx) ellipse is tilted while the beam's is upright.
###   llr = log N(v; beam) - log N(v; dark) = -d2_beam/2 + d2_dark/2 - log(|S_b|/|S_d|)/2
def llr(t,cb,Sib,cd,Sid,ldet):
    return -0.5*d2(t,cb,Sib)+0.5*d2(t,cd,Sid)-0.5*ldet

def logdet_ratio(Sib,Sid):
    ### log(|S_b|/|S_d|) from the inverses: |S| = 1/|S^-1|
    return float(np.log(np.linalg.det(Sid))-np.log(np.linalg.det(Sib)))
