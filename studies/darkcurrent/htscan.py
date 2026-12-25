### dark/signal vs HT binning: Run940 (full) against Run943 (same first 2000 triggers at every HT)
import sys,os
sys.path.append('dkstudy'); sys.path.append('.')
import evaluate,table,cutsets
from tracker_lib import config
config.Config('dkstudy/conf/HT1250_940.txt'); cfg=config.Config().map
HTS = [1000,1250,1500,2000,2500]
B940 = table.butterfly(940,cfg); B943 = table.butterfly(943,cfg)
rows = []
for H in HTS:
    Fd = table.feats(f"HT{H}",940); Fs = table.feats(f"HT{H}c",943)
    if(Fd is None or Fs is None): continue
    out = [H]
    for s in ("base","ps90","wide+aper+ps90"):
        ### the beam ellipse is recalibrated at each HT on that HT's own Run943
        cd = cutsets.make(s,940,cfg,f"HT{H}",calvar=f"HT{H}c")
        cs = cutsets.make(s,943,cfg,f"HT{H}c")
        d = evaluate.rate(Fd,cd,B940); g = evaluate.rate(Fs,cs,B943)
        out += [d[2],g[2],d[0]]
    rows.append(out)
ref = {r[0]:r for r in rows}.get(1250)
print("%-7s | %-34s | %-34s | %s"%("HT","baseline: dark  signal  d/s","ps90: dark  signal  d/s","wide+aper+ps90: dark signal d/s"))
for r in rows:
    line = "HT%-5d"%r[0]
    for k in range(3):
        d,g,n = r[1+3*k],r[2+3*k],r[3+3*k]
        line += " | %7.4f(%4d) %7.3f %6.4f"%(d,n,g,d/g)
    print(line)
if(ref):
    print("\nrelative to HT1250 (dark kept / signal kept):")
    for r in rows:
        line = "HT%-5d"%r[0]
        for k in range(3):
            line += " | dark %5.1f%% sig %5.1f%% -> d/s x%.2f"%(100*r[1+3*k]/ref[1+3*k],100*r[2+3*k]/ref[2+3*k],(r[1+3*k]/r[2+3*k])/(ref[1+3*k]/ref[2+3*k]))
        print(line)
