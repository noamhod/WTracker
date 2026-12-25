### the figure of merit: tracks/trigger per run for a baseline and a candidate cut set.
### Run940 uses the butterfly in its own config; the signal runs use the multirun fitter's.
import sys,os,pickle,math
sys.path.append('dkstudy'); sys.path.append('.')
import evaluate
SIG = [943,945,949,951,954,955,956,958]
_BF = None
def butterfly(run,cfg940):
    global _BF
    if(run==940): return evaluate.btrfly_from_cfg(cfg940)
    if(_BF is None): _BF = evaluate.load_butterflies()
    return _BF[run]

_FC = {}
def feats(var,run):
    k = (var,run)
    if(k not in _FC):
        fn = f"dkstudy/feat/{var}_{run}.pkl"
        _FC[k] = pickle.load(open(fn,'rb')) if(os.path.isfile(fn)) else None
    return _FC[k]

def row(F,cuts,B):
    ns,ng,r = evaluate.rate(F,cuts,B)
    return ns,ng,r,(math.sqrt(ns)/ng if ng else 0.)

def table(var,base,cand,cfg940,runs=None,title=""):
    runs = runs or [940]+SIG
    print(f"=== {title}   [{var}]")
    print("   %-5s %7s  %-20s %-20s %s"%("run","trig","baseline /trig","candidate /trig","kept"))
    out = {}
    for r in runs:
        F = feats(var,r)
        if(F is None): print("   %-5d   (no features)"%r); continue
        B = butterfly(r,cfg940)
        nb,ng,rb,eb = row(F,base,B); nc,_,rc,ec = row(F,cand,B)
        kept = (nc/nb if nb else float('nan'))
        out[r] = (rb,rc,kept,nb,nc,ng)
        tag = "  <-- DARK" if(r==940) else ""
        print("   %-5d %7d  %8.4f +/- %-8.4f %8.4f +/- %-8.4f %6.1f%%%s"%(r,ng,rb,eb,rc,ec,100*kept,tag))
    return out
