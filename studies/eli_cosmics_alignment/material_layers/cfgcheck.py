import sys,glob,io,contextlib,importlib.util,json,os
sys.path.insert(0,".")
def load(path,name):
    sp=importlib.util.spec_from_loader(name,importlib.machinery.SourceFileLoader(name,path)); m=importlib.util.module_from_spec(sp); sp.loader.exec_module(m); return m
import importlib.machinery
which=sys.argv[1]; out={}
for f in sorted(glob.glob("conf/*.txt")):
    pid=os.fork() if False else None
    m=load(which,"cfgmod")
    b=io.StringIO()
    try:
        with contextlib.redirect_stdout(b): mp=m.Config(f,True).map
        out[f]={k:repr(v) for k,v in mp.items()}
        out[f]["_warn"]=[l for l in b.getvalue().split("\n") if l.startswith("WARNING: fit_material")]
    except BaseException as e: out[f]={"_err":f"{type(e).__name__}: {str(e)[:90]}"}
json.dump(out,open(sys.argv[2],"w"))
