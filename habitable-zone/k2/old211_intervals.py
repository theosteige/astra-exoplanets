"""Check aliases of the three-event interpretation and the candidate at 20.852 d.

These tests mask the eight timings of the original 26.67-day signal. No
measurements outside the three already opened K2 campaigns are used.
"""
import numpy as np
import pandas as pd

from single211_aliases import project, E, P, T, freeze, setup, OUT, phi


def main():
    sig, inflation = freeze()
    data = setup()
    profile = pd.read_csv(OUT / "three_profiles.csv").iloc[0]
    t = profile.c5
    p = profile.period
    known = np.array([profile.c5,profile.c16,profile.c18])
    extra = []
    # Integer divisors, exact published candidate, and all other viable
    # cycle assignments over periods at least 15 d, allowing 0.20 d residual.
    for divisor in range(1,51):
        extra.append((f"divisor_{divisor}", t, p/divisor))
    extra.append(("C16_20.85238417", 3281.110189, 20.85238417))
    extra.append(("C5_44.417561", t, 44.41756094833334))
    for n in range(1,76):
        a = (known[2]-known[0])/n
        r = abs((known[1]-known[0]+a*.5)%a-a*.5)
        if n % 15 and r < .20:
            extra.append((f"cycles_{n}",t,a))
    rows = []
    all_windows = []
    for label, zero, period in extra:
        for method in ["FCOR","K2SFF","PDC"]:
            vals = []
            for c,z in data.items():
                lo, hi = np.nanmin(z["t"]), np.nanmax(z["t"])
                n = np.arange(np.ceil((lo-zero)/period), np.floor((hi-zero)/period)+1, dtype=int)
                centers = zero+n*period
                keep = (abs(phi(centers))>.30) & (np.min(abs(centers[:,None]-known),axis=1)>.31)
                if not keep.any():
                    continue
                s = sig[c,method,0]["sd"]*inflation[c,method,False]
                trials = project(z,method,centers[keep],s,profile.duration,profile.ingress)
                trials["campaign"] = c
                trials["cycle"] = n[keep]
                trials["source"] = method
                trials["label"] = label
                all_windows.append(trials)
                vals.append(trials)
            q = pd.concat(vals) if vals else pd.DataFrame()
            tested = q[q.good] if len(q) else q
            result = dict(label=label,zero=zero,period=period,method=method,
                          n_expected=len(q),n_covered=len(tested))
            if len(tested):
                weight = 1./tested.error**2
                d = np.average(tested.depth,weights=weight)
                err = weight.sum()**-.5
                result.update(depth=d,se=err,z=d/err,max_z=tested.z.max(),min_z=tested.z.min())
                robust = tested[tested.reduced_chi<3.]
                if len(robust):
                    weight = 1./robust.error**2
                    result.update(robust_n=len(robust),robust_d=np.average(robust.depth,weights=weight),
                                  robust_err=weight.sum()**-.5)
            rows.append(result)
    rec = pd.DataFrame(rows)
    rec.to_csv(OUT/"three_aliases.csv",index=False)
    import gzip
    (OUT/"three_alias_events.csv.gz").write_bytes(gzip.compress(
        pd.concat(all_windows).to_csv(index=False,float_format="%.10g").encode(),mtime=0))
    print(rec[(rec.method=="FCOR") & rec.label.isin(["divisor_1","divisor_2","divisor_3","divisor_4","divisor_5",
                                                    "C16_20.85238417", "C5_44.417561"])].round(3).to_string(index=False))
    print("other", [x for x in extra if x[0].startswith("cycles")])


if __name__ == "__main__":
    main()
