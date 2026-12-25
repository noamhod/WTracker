### biased vs leverage-corrected vs unbiased pulls, per chip and per cluster width, from the flat arrays
import sys, numpy as np
d = np.load(sys.argv[1])
H, T = d["hits"], d["trks"]
hc = {n:i for i,n in enumerate(d["hitcols"])}; tc = {n:i for i,n in enumerate(d["trkcols"])}
def col(n): return H[:,hc[n]]
itrk = col("itrk").astype(int)
order = np.argsort(itrk, kind="stable")
H = H[order]; itrk = itrk[order]
starts = np.r_[0, np.nonzero(np.diff(itrk))[0]+1]; ends = np.r_[starts[1:], len(itrk)]

def wls(z, v, e):
    w = 1/e**2; S = w.sum(); Sz = (w*z).sum(); Szz = (w*z*z).sum(); D = S*Szz-Sz**2
    b = (S*(w*z*v).sum()-Sz*(w*v).sum())/D; a = ((w*v).sum()-b*Sz)/S
    return a, b, S, Sz, Szz, D

out = {k:[] for k in ["chip","stave","nh","cross","ax","r","e","h","ru","eu","csz","slope","trk"]}
for s,e in zip(starts, ends):
    z = H[s:e,hc["z"]]; n = e-s
    stv = H[s:e,hc["stave"]]; cross = len(set(stv))>1
    for ax,ecol,szcol in (("x","ex","ny"),("y","ey","nx")):   ### lab x error comes from pixel rows (ny), lab y from columns (nx)
        v = H[s:e,hc[ax]]; er = H[s:e,hc[ecol]]
        a,b,S,Sz,Szz,D = wls(z,v,er)
        r = v-(a+b*z)
        w = 1/er**2
        h = w*(Szz-2*z*Sz+z*z*S)/D            ### leverage of each hit in the weighted line fit
        for i in range(n):
            m = np.arange(n)!=i
            if(m.sum()<2): continue
            a2,b2,S2,Sz2,Szz2,D2 = wls(z[m],v[m],er[m])
            pred = a2+b2*z[i]
            vtrk = (Szz2-2*z[i]*Sz2+z[i]**2*S2)/D2   ### variance of the leave-one-out line at z_i
            out["chip"].append(H[s+i,hc["chip"]]); out["stave"].append(stv[i]); out["nh"].append(n); out["cross"].append(cross)
            out["ax"].append(0 if ax=="x" else 1); out["r"].append(r[i]); out["e"].append(er[i]); out["h"].append(h[i])
            out["ru"].append(v[i]-pred); out["eu"].append(np.sqrt(er[i]**2+vtrk)); out["csz"].append(H[s+i,hc[szcol]])
            out["slope"].append(b); out["trk"].append(itrk[s])
O = {k:np.array(v) for k,v in out.items()}
np.savez(sys.argv[2], **O)

def rsig(x):   ### robust width: 1.4826*MAD, and a 2.5-sigma clipped rms
    x = x[np.isfinite(x)]
    if(len(x)<10): return np.nan,np.nan
    mad = 1.4826*np.median(np.abs(x-np.median(x)))
    c = x.copy()
    for _ in range(10):
        m,sd = np.mean(c),np.std(c); c2 = x[np.abs(x-m)<2.5*sd]
        if(len(c2)==len(c)): break
        c = c2
    return mad, np.std(c)/0.9545**0.5*1.0  ### clipped rms (approx. sigma of the core)
print(f"tracks {len(starts)}; hits per track: " + str(dict(zip(*np.unique(ends-starts,return_counts=True)))))
print(f"cross-stave tracks: {len(set(O['trk'][O['cross']]))}")
print("\n=== per axis, all hits (robust sigma = 1.4826*MAD) ===")
print(f"{'':4s} {'N':>6s} {'r/e (biased pull)':>18s} {'<sqrt(1-h)>':>12s} {'r/(e*sqrt(1-h))':>16s} {'ru/eu (unbiased)':>17s}  {'sig r [um]':>10s} {'<e> [um]':>9s}")
for ax in (0,1):
    m = (O["ax"]==ax)
    print(f"{'xy'[ax]:4s} {m.sum():6d} {rsig(O['r'][m]/O['e'][m])[0]:18.3f} {np.mean(np.sqrt(1-O['h'][m])):12.3f} {rsig(O['r'][m]/(O['e'][m]*np.sqrt(1-O['h'][m])))[0]:16.3f} {rsig(O['ru'][m]/O['eu'][m])[0]:17.3f}  {1e3*rsig(O['r'][m])[0]:10.2f} {1e3*np.mean(O['e'][m]):9.2f}")
print("\n=== per chip, single-stave 5-hit tracks (robust sigma) ===")
print(f"{'chip':>4s} {'ax':>2s} {'N':>5s} {'biased pull':>11s} {'<sqrt(1-h)>':>11s} {'lev-corr pull':>13s} {'unbiased pull':>13s} {'sig_ru[um]':>10s} {'<eu>[um]':>9s} {'<e>[um]':>8s}")
for ch in range(10):
    for ax in (0,1):
        m = (O["chip"]==ch)&(O["ax"]==ax)&(~O["cross"])&(O["nh"]==5)
        if(m.sum()<20): continue
        print(f"{ch:4d} {'xy'[ax]:>2s} {m.sum():5d} {rsig(O['r'][m]/O['e'][m])[0]:11.3f} {np.mean(np.sqrt(1-O['h'][m])):11.3f} {rsig(O['r'][m]/(O['e'][m]*np.sqrt(1-O['h'][m])))[0]:13.3f} {rsig(O['ru'][m]/O['eu'][m])[0]:13.3f} {1e3*rsig(O['ru'][m])[0]:10.2f} {1e3*np.mean(O['eu'][m]):9.2f} {1e3*np.mean(O['e'][m]):8.2f}")
print("\n=== by cluster width along the axis (all single-stave 5-hit tracks) ===")
for ax in (0,1):
    for cs in (1,2,3,4):
        m = (O["ax"]==ax)&(~O["cross"])&(O["nh"]==5)&((O["csz"]==cs) if cs<4 else (O["csz"]>=4))
        if(m.sum()<20): continue
        print(f"{'xy'[ax]} width {cs}{'+' if cs==4 else ' '} N={m.sum():5d}  <e>={1e3*np.mean(O['e'][m]):5.2f} um  lev-corr pull={rsig(O['r'][m]/(O['e'][m]*np.sqrt(1-O['h'][m])))[0]:.3f}  unbiased pull={rsig(O['ru'][m]/O['eu'][m])[0]:.3f}")
