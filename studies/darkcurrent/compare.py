### side-by-side distributions of the selected tracks, plus the beam envelope vs z.
import sys,pickle,math,statistics as st
sys.path.append('dkstudy'); sys.path.append('.')
import evaluate

def q(v,p):
    v = sorted(v); return v[min(len(v)-1,max(0,int(p*len(v))))]

def tracks(F,cuts,B):
    return [t for E in F["events"] for t in evaluate.select_event(E,cuts,B)]

### lab x (and y) of the straight track at plane z
def at_z(t,z,ax):
    r0 = t["r0"]; th = t["thx"] if(ax==0) else t["thy"]
    return r0[ax]+math.tan(th)*(z-r0[2])

### robust width: half the 16-84 interval, so a few outliers do not dominate
def rwidth(v):
    return 0.5*(q(v,0.84)-q(v,0.16))

def envelope(T,ax,zs):
    return [(z,rwidth([at_z(t,z,ax) for t in T])) for z in zs]

VARS = [("thx [mrad]",lambda t:t["thx"]*1e3),("thy [mrad]",lambda t:t["thy"]*1e3),
        ("r0x [mm]",lambda t:t["r0"][0]),("r0y [mm]",lambda t:t["r0"][1]),
        ("rDx [mm]",lambda t:t["rD"][0]),("rDy [mm]",lambda t:t["rD"][1]),
        ("chi2/dof",lambda t:t["c2"]),("maxcls",lambda t:t["maxcls"]),
        ("<cls n>",lambda t:sum(c[3] for c in t["cl"].values())/len(t["cl"])),
        ("nint",lambda t:t["nint"])]

def summary(name,T):
    print(f"=== {name}   N={len(T)}")
    for nm,f in VARS:
        v = [f(t) for t in T]
        if(not v): continue
        print("   %-11s med=%+9.3f  q16=%+9.3f q84=%+9.3f  w=%8.3f   q02=%+9.3f q98=%+9.3f"%(
            nm,st.median(v),q(v,.16),q(v,.84),rwidth(v),q(v,.02),q(v,.98)))
