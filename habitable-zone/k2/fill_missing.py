"""Depth-prediction audit, including periods which passed despite zero-weight events."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from fill_ensemble import HERE,read,emit,A,D,offline,sha,CAD,mad
from fill_access import authorize,roster,k2,OUT
from imaged_kernel import template


def run(digest):
    authorize(digest)
    data=read(OUT/'diagnostics.csv')
    rows=[];samples=[]
    for epic,g in data[data.stress_pass].groupby('epic'):
        r,=roster()[2].loc[lambda x:x.epic.eq(epic)].itertuples()
        c=r.campaign
        assert (epic,c)in [('211407372',5),('212663784',6)]
        p=A/r.folder/f'{epic}_{c}.npz'
        assert sha(p.read_bytes())==r.FCOR_npz
        with np.load(p,allow_pickle=False)as z:t=z['t'];y=z['f'];q=z['q'].astype(int)
        keep=(q&(1130799|8192|2048))==0
        for h in g.itertuples():
            for n in range(int(np.ceil((t[0]-h.epoch)/h.period)),1+int(np.floor((t[-1]-h.epoch)/h.period))):
                tc=h.epoch+n*h.period
                model=template(t,h.period,tc,h.duration,CAD)
                side=keep&(abs(t-tc)<.55)&(abs(t-tc)>.14)
                if sum(side)<8:continue
                norm=np.median(y[side])
                u=h.sign*(1.-y/norm)*1.e6
                coef=np.polyfit(t[side]-tc,u[side],1)
                residual=u-np.polyval(coef,t-tc)
                err=max(1.,mad(residual[side]))
                sel=(model>.01)&(abs(t-tc)<.12)
                tag=dict(epic=epic,campaign=c,index=h.index,sign=h.sign,period=h.period,tc=tc)
                for k in np.where((abs(t-tc)<.10))[0]:
                    samples.append(dict(**tag,time=t[k],quality=q[k],retained=keep[k],relative_depth=u[k],linear_ppm=residual[k],
                         model_shape=model[k],expected_depth=model[k]*h.depth,noise=err))
                for kind,mask in [('registered',keep),('unflagged',q==0),('allow_outlier',(q==0)|(q==2**24))]:
                    valid=sel&mask
                    m=model[valid]
                    if len(m)==0:continue
                    shift=residual[valid]@m/(m@m)
                    se=err/np.linalg.norm(m)
                    rows.append(dict(**tag,kind=kind,n=sum(valid),support=max(m),depth=shift,error=se,predicted=h.depth,
                       scatter=err,excess=(h.depth-shift)/np.hypot(se,h.err)))
    w=pd.DataFrame(rows)
    emit(HERE/'clock_missing.csv',w)
    emit(HERE/'clock_samples.csv',pd.DataFrame(samples))
    print(w[w.kind.eq('unflagged')].iloc[[0,1,-4,-3,-2,-1]].round(4).to_string(index=False))


if __name__=='__main__':run(sys.argv[1])
