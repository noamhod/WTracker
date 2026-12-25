### the candidate cut sets, built per run. each signal run calibrates its OWN beam ellipse on its
### baseline-selected tracks; Run940 has no beam and borrows Run943's (same dipole, same XCOR).
import sys
sys.path.append('dkstudy'); sys.path.append('.')
import table,compare,phasecut

BASE = {"c2min":0.2,"c2max":0.7,"maxcls":4}
_CAL = {}
def calibration(var,run,cfg,calvar=None):
    ref = 943 if(run==940) else run
    cv = calvar or var
    k = (cv,ref)
    if(k not in _CAL):
        _CAL[k] = phasecut.calib(compare.tracks(table.feats(cv,ref),BASE,table.butterfly(ref,cfg)))
    return _CAL[k]

def dipole_aperture(cfg):
    x0,x1,y0,y1 = cfg["xDipoleExitMin"],cfg["xDipoleExitMax"],cfg["yDipoleExitMin"],cfg["yDipoleExitMax"]
    return lambda t: x0<=t["rD"][0]<=x1 and y0<t["rD"][1]<=y1

def make(name,run,cfg,var,calvar=None):
    c = dict(BASE)
    ex = []
    if("wide" in name):     c.update(c2min=0.0,c2max=3.0,maxcls=99)
    if("aper" in name):     ex.append(dipole_aperture(cfg))
    for tag,D in (("ps95",9.49),("ps90",7.78),("ps80",5.99),("ps68",4.72)):
        if(tag in name):
            cc,Si = calibration(var,run,cfg,calvar)
            ex.append(lambda t,cc=cc,Si=Si,D=D: phasecut.d2(t,cc,Si)<D)
    c["extra"] = ex
    return c
