"""Post-selection alignment diagnostic conditioned on the published C5 event.

Cyclic shifts retain within-campaign peak spacing and peak scores. They do
not reproduce the original discovery funnel or model physical systematics.
"""
from math import gcd
import numpy as np
import pandas as pd
from single211_history import OUT, setup
from old211_pixels import OUTER
from single211_aliases import T


def ratios(supports, floor):
    ans=[]
    for j in range(1,1+int((supports[16][1]-T)/floor)):
        for k in range(j+1,1+int((supports[18][1]-T)/floor)):
            if gcd(j,k)!=1:
                continue
            lo=max(floor,(supports[16][0]-T-.20)/j,(supports[18][0]-T-.20)/k)
            hi=min((supports[16][1]-T+.20)/j,(supports[18][1]-T+.20)/k)
            if lo<=hi:
                ans.append((j,k))
    return ans


def best(ratios, x, y, floor):
    # For two delays x and y and integer cycle counts j and k, the minimum
    # possible larger timing residual is achieved at P=(x+y)/(j+k).
    out=np.full(x.shape[0],np.inf)
    for j,k in ratios:
        rhs=(x[:,:,None]+y[:,None,:])/(j+k)
        rhs=np.maximum(rhs,floor)
        diff=np.maximum(abs(x[:,:,None]-j*rhs), abs(y[:,None,:]-k*rhs))
        out=np.minimum(out,np.min(diff,axis=(1,2)))
    return out


def main():
    data=setup()
    support={c:(np.nanmin(a["t"]),np.nanmax(a["t"])) for c,a in data.items()}
    grid=pd.read_csv(OUT/"scan_top.csv")
    peaks = {c:g for c,g in grid[grid.pass_diagnostic].groupby("campaign")}
    n=16384
    rng=np.random.default_rng(211904757)
    nulls=[]
    log=[]
    offsets={c:rng.uniform(size=(n,1)) for c in (16,18)}
    for sign in ("dip","bright","both","top_three_each_sign"):
        table={}
        for c in [16,18]:
            if sign=="top_three_each_sign":
                q=grid[grid.campaign==c].groupby("sign").head(3)
            elif sign=="both":
                q=peaks[c]
            else:
                q=peaks[c][peaks[c].sign==(1 if sign=="dip" else -1)]
            v=q.t.to_numpy()
            start,end=support[c]
            w=(v-start)/(end-start)
            shifts=((offsets[c]+w)%1)*(end-start)+start
            table[c]=np.vstack([v,shifts])-T
        for floor in (30.,62.):
            pairs=ratios(support,floor)
            a,b=table[16],table[18]
            row=dict(variant=sign,minimum_period=floor,n16=a.shape[1],n18=b.shape[1],coprime_pairs=len(pairs))
            if not a.size or not b.size:
                nulls.append(row)
                continue
            delay=best(pairs,a,b,floor)
            if sign=="dip":
                for j,k in pairs:
                    period=max(floor,(a[0,0]+b[0,0])/(j+k))
                    err=max(abs(a[0,0]-j*period),abs(b[0,0]-k*period))
                    log.append(dict(minimum_period=floor,c16=j,c18=k,period=period,discrepancy_d=err))
            nulls.append(dict(**row,uniform_shifts=n,actual_d=delay[0],
                              as_close=np.sum(delay[1:]<=delay[0]),within_05=np.sum(delay[1:]<=.05),
                              within_10=np.sum(delay[1:]<=.10),within_20=np.sum(delay[1:]<=.20)))
    pd.DataFrame(log).to_csv(OUTER/"timing_pairs.csv",index=False)
    table=pd.DataFrame(nulls)
    table.to_csv(OUTER/"phase_shifts.csv",index=False)
    print(table.round(4).to_string(index=False))


if __name__=="__main__":
    main()
