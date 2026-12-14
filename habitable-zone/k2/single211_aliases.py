"""Conditional alias checks for the public single and the 26.67 d signal.

No new experiments. A compatible repeat would require independent evidence.
"""
import json

import numpy as np
import pandas as pd
from scipy.signal import find_peaks

from single211_history import OUT, E, P, D, G, setup, freeze, shape, CAD, phi


PROFILE = json.loads((OUT / "profile.json").read_bytes())["adopted"]
T, WIDTH, RAMP, AMP = PROFILE
SAMPLE_STEP = CAD / 4


def project(a, name, centers, sigma, w=WIDTH, g=RAMP):
    """Matched fit, with a line fitted jointly and symmetric wing clipping."""
    f = a["names"][name]
    t = a["t"]
    live = a["ok"] & np.isfinite(t+f) & (abs(phi(t)) > .20) & (abs(t-T) > .31)
    t, f = t[live], f[live]
    bound = max(.25, min(.47, 2.7*w))
    ix = np.searchsorted(t, centers)[:,None] + np.arange(-26,26)
    ix = np.clip(ix, 0, len(t)-1)
    x = t[ix] - centers[:,None]
    y = f[ix]
    grid = (abs(x) < bound) & (np.diff(ix,axis=1,prepend=-1)>0)
    h = shape(x, w, g)
    oot = grid & (abs(x) > .61*w + .50*CAD)

    def remove_trend(z, use):
        n = np.maximum(use.sum(1),1.)
        dx = x - (x*use).sum(1)[:,None]/n[:,None]
        dc = (z*use).sum(1)/n
        tilt = (z*dx*use).sum(1)/np.maximum(1.e-8,(dx**2*use).sum(1))
        return z - dc[:,None] - tilt[:,None]*dx

    wing = oot.copy()
    for _ in range(2):
        r = remove_trend(y,wing)
        obs = np.where(wing,abs(r),np.inf)
        mid = np.maximum(0,wing.sum(1)//2)
        obs = np.take_along_axis(np.sort(obs,axis=1),mid[:,None],axis=1)[:,0]
        sd = np.maximum(sigma,1.4826*obs)
        wing = oot & (abs(r) < 5*sd[:,None])
    use = grid & (~oot | wing)
    dy = remove_trend(y,use)
    dh = remove_trend(h,use)
    info = np.sum(dh*dh*use,axis=1)
    den = np.maximum(1.e-9,info)
    depth = -np.sum(dy*dh*use,axis=1)/den
    err = sd/np.sqrt(den)
    dof = np.maximum(1,use.sum(1)-3)
    chi = np.sum(use*(dy+depth[:,None]*dh)**2,axis=1)/(dof*sd**2)
    support = np.sum(h*use,axis=1)*CAD/w
    ok = ((wing & (x < 0)).sum(1) >= 5) & ((wing & (x > 0)).sum(1) >= 5)
    ok &= (support >= .35) & (((h>.20)&use).sum(1)>=2) & (info>.25)
    return pd.DataFrame(dict(t=centers, good=ok, depth=depth, error=err, z=depth/err, support=support, reduced_chi=chi))


def actual(a, name, center, noise, width=WIDTH, ingress=RAMP):
    return project(a, name, np.array([center]), noise, width, ingress).iloc[0]


def all_epochs(data, period, zero):
    for c,a in data.items():
        lo, hi = np.nanmin(a["t"]), np.nanmax(a["t"])
        for n in range(int(np.ceil((lo-zero)/period)), int(np.floor((hi-zero)/period))+1):
            tc = zero + period*n
            if abs(tc-T)<.31 or abs(phi(tc))<.20:
                continue
            yield c, n, tc


def aliases(data, sigmas):
    rows, points = [], []
    cases = [("same_secondary", T, P, WIDTH, RAMP), ("old_44", T, 44.41756094833334, WIDTH, RAMP)]
    for m in range(2,61):
        period = P/m
        delta = abs((T-E+.5*period)%period - .5*period)
        if delta < .16:
            cases.append((f"same_primary_div{m}", E, period, D, G))
    for den in (1,2,3,4,5):
        for num in range(den+1, min(9*den+1,19)):
            if np.gcd(num,den)==1:
                cases.append((f"outer_{num}_{den}", T, P*num/den, WIDTH, RAMP))
    for label, zero, period, width, ingress in cases:
        events = list(all_epochs(data,period,zero))
        alias_gap = abs((T-zero+.5*period)%period-.5*period)
        for name in ("FCOR", "K2SFF", "PDC"):
            by_channel = []
            for c,a in data.items():
                chosen = [(n,t)for cc,n,t in events if cc==c]
                if not chosen:
                    continue
                score = project(a, name, np.array([t for n,t in chosen]), sigmas[c,name], width, ingress)
                score["cycle"] = [n for n,t in chosen]
                score["campaign"] = c
                score["label"] = label
                score["source"] = name
                by_channel.append(score)
            q = pd.concat(by_channel) if by_channel else pd.DataFrame()
            if len(q):
                points.append(q)
                q = q[q.good]
            prop = dict(label=label, source=name, period=period, offset_d=alias_gap, expected=len(events), covered=len(q))
            if len(q):
                inv = 1. / q.error**2
                err = inv.sum()**-.5
                d = np.average(q.depth,weights=inv)
                prop.update(depth=d, error=err, z=d/err, max_z=q.z.max(), min_z=q.z.min())
            rows.append(prop)
    pd.DataFrame(rows).to_csv(OUT/"alias_summary.csv",index=False)
    import gzip
    (OUT/"alias_windows.csv.gz").write_bytes(gzip.compress(pd.concat(points).to_csv(index=False,float_format="%.10g").encode(),mtime=0))
    q = pd.DataFrame(rows)
    print(q[(q.source=="FCOR") & ((~q.label.str.startswith("outer")) | (q.period<120))].iloc[:11].round(3).to_string(index=False))


def blindish(data, sigmas):
    results = []
    peak_table = []
    for c,a in data.items():
        centers = np.arange(np.nanmin(a["t"]), np.nanmax(a["t"]), SAMPLE_STEP)
        x = pd.DataFrame(dict(campaign=c, t=centers))
        for source in ("FCOR", "K2SFF", "PDC"):
            d = pd.concat([project(a, source, b, sigmas[c,source]) for b in np.array_split(centers,16)],ignore_index=True)
            for k in ("good", "depth", "error", "z", "support", "reduced_chi"):
                x[source+"_"+k] = d[k]
        for sign in (1,-1):
            measurements = np.stack([x[k+"_z"]for k in ("FCOR","K2SFF","PDC")]) * sign
            ok = np.stack([x[k+"_good"] & (x[k+"_reduced_chi"]<3.) for k in ("FCOR","K2SFF","PDC")]).all(0)
            z = np.where(ok,np.median(measurements,axis=0),-1.e5)
            test = (z>=4.) & (measurements[0]>=4.) & (measurements[1]>=3.) & (measurements[2]>=1.)
            # Broad depth gate for an eclipse with the same geometry.
            test &= x.FCOR_depth.to_numpy()*sign > .50*AMP
            idx = find_peaks(z, distance=int(.36/SAMPLE_STEP))[0]
            idx = idx[z[idx]>-1.e4]
            idx = idx[np.argsort(-z[idx])]
            keep = idx[:10]
            out = x.iloc[keep].copy()
            out["sign"], out["median_z"], out["pass_diagnostic"] = sign,z[keep],test[keep]
            peak_table.append(out)
            results.append(dict(campaign=c, sign=sign, centers=len(x), usable=int(ok.sum()),
                                high_centers=int(test.sum()), peak=float(np.max(z)), n_peaks=len(keep)))
    summary = pd.DataFrame(results)
    summary.to_csv(OUT/"scan_summary.csv",index=False)
    pd.concat(peak_table).to_csv(OUT/"scan_top.csv",index=False)
    print(summary.round(2).to_string(index=False))


def main():
    noise, inflation = freeze()
    data = setup()
    sigma = {(c,s): noise[c,s,0]["sd"] * inflation[c,s,False]
             for c in data for s in ("FCOR","K2SFF","PDC")}
    aliases(data,sigma)
    blindish(data,sigma)


if __name__ == "__main__":
    main()
