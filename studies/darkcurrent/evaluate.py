### reproduces pickle_analyzer's selection order on the compact records:
###   success -> maxcls -> chi2/dof window -> geo acceptance (+ any extra track cut)
###   -> best chi2 per tunnel -> shared-cluster removal -> butterfly
### the extra cuts sit with the geo acceptance, which is where spot/strip live in the real code,
### i.e. BEFORE the tunnel and shared-cluster resolution.
import math,re,ast,pickle,numpy as np

### the per-run butterflies, read out of the multirun fitter so they can never drift from it
def load_butterflies(path="scripts/alignment_fitter_multirun.py"):
    src = open(path).read()
    i = src.index("\nbutterfly = {")+1
    depth = 0
    for j in range(i,len(src)):
        if(src[j]=="{"): depth += 1
        elif(src[j]=="}"):
            depth -= 1
            if(depth==0): break
    ns = {"np":np}
    exec(src[i:j+1],ns)
    return ns["butterfly"]

### Run940's butterfly is the one in its own config
def btrfly_from_cfg(cfg):
    return {"X0":cfg["cut_RoI_btrfly_xcenter"],"Y0":cfg["cut_RoI_btrfly_ycenter"],
            "b":cfg["cut_RoI_btrfly_shrt_radius"],"t":cfg["cut_RoI_btrfly_theta_deg"]*math.pi/180.,
            "c":cfg["cut_RoI_btrfly_theta_curv"]}

def in_btrfly(trk,B):
    if(B is None or B["b"]<0 or B["c"]<0): return True
    ct,st = math.cos(B["t"]),math.sin(B["t"])
    for det,c in trk["cl"].items():
        dx = c[1]-B["X0"][det]; dy = c[2]-B["Y0"][det]
        xp =  dx*ct+dy*st; yp = -dx*st+dy*ct
        if(abs(yp)>B["b"]*math.sqrt(1+(xp/B["c"])**2)): return False
    return True

def best_per_tunnel(trks):
    best = {}
    for i,t in enumerate(trks):
        k = t["tnl"]
        if(k not in best or trks[best[k]]["c2"]>t["c2"]): best[k] = i
    keep = set(best.values())
    return [t for i,t in enumerate(trks) if i in keep]

def remove_shared(trks):
    best = {}
    for i,t in enumerate(trks):
        for det,c in t["cl"].items():
            k = (det,c[0])
            if(k not in best or trks[best[k]]["c2"]>t["c2"]): best[k] = i
    return [t for i,t in enumerate(trks) if all(best[(det,c[0])]==i for det,c in t["cl"].items())]

### cuts: dict. extra = list of f(trk)->bool applied with the geo acceptance
def select_event(E,cuts,B):
    acc = []
    for t in E["trk"]:
        if(not t["ok"]): continue
        if(t["maxcls"]>cuts.get("maxcls",4)): continue
        if(t["c2"]<cuts["c2min"] or t["c2"]>cuts["c2max"]): continue
        if(cuts.get("geo",True) and not t["geo"]): continue
        if(not all(f(t) for f in cuts.get("extra",[]))): continue
        acc.append(t)
    if(cuts.get("tunnel",True)): acc = best_per_tunnel(acc)
    if(cuts.get("shared",True)): acc = remove_shared(acc)
    if(cuts.get("btrfly",True)): acc = [t for t in acc if in_btrfly(t,B)]
    return acc

def rate(F,cuts,B):
    ns = 0; ng = len(F["events"])
    for E in F["events"]: ns += len(select_event(E,cuts,B))
    return ns,ng,(ns/ng if ng else float("nan"))
