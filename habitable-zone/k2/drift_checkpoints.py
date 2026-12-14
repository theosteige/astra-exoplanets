"""Exploratory common-time, sample influence and mask diagnostics on signed groups."""
import sys
from pathlib import Path
from types import SimpleNamespace as NS
from collections import defaultdict
import numpy as np
import pandas as pd
from imaged_events import local_fit
from drift_audit import authorize,tables,PLAN,OUT,read,emit,pieces,measurements,CAD,STEP,phase
from coherent_kernel import kernel


def direct(s,t,d):
    if s is None:return np.nan
    out=np.zeros(4)
    f=kernel().filter(s.t.ctypes.data,s.y.ctypes.data,len(s.t),s.sig,t,1,STEP,d,CAD,out.ctypes.data)
    assert f==1
    h,w,area,scatter=out
    if area<.55 or w<=0. or scatter>=4.5:return np.nan
    return h*w/max(1.,scatter/1.34)


def check(digest):
    authorize(digest)
    index=tables()[0]
    q=read(OUT/'correlated.csv')
    keys=q[q.leading].copy()
    centers=[]
    for h in keys.itertuples():
        for k,t in enumerate(map(float,h.epoch_list.split())):
            centers.append(NS(epic=h.epic,group=h.group,sign=h.sign,tc=t,d=h.d,p=h.p,camp=5 if t<3000. else 18,k=k))
    print('Signed periods/events',len(q),len(keys),len(centers),flush=True)
    items=[]
    for r in index.itertuples():
        visits,windows=measurements(r)
        baseline=dict(pieces(visits))
        gps=tables()[2]
        for z in centers:
            s=baseline[z.camp]
            vals=dict(epic=z.epic,peer=r.epic,group=z.group,camp=z.camp,k=z.k,tc=z.tc,p=z.p,d=z.d,sign=z.sign,
                      same_channel=gps[z.epic,z.camp].channel==gps[r.epic,z.camp].channel,
                      z_direct=z.sign*direct(s,z.tc,z.d))
            if z.epic==r.epic and s is not None:
                sel=abs(s.t-z.tc)<.5*z.d
                compare=local_fit(s.t,s.y,CAD,z.tc,z.d,z.p,z.sign,[])
                vals.update(compare)
                vals['joint_core']=int(sel.sum())
                vals['med_eff']=np.median(s.neff[sel])if sel.any()else np.nan
                vals['far']=np.max(s.extrap[sel])if sel.any()else np.nan
                vals['proxy']=s.sig
                vals['mismatch']=np.nanmin([abs(phase(z.tc,a.period,a.epoch))if np.isfinite(a.period)else abs(z.tc-a.epoch)
                                            for a in windows]or [np.nan])
                vals['min_delay']=np.min(abs(s.t-z.tc))
                hi=abs(s.t-z.tc)<1.15*z.d
                change=np.hypot(np.diff(s.u[hi]),np.diff(s.v[hi]))
                vals['max_jump']=np.max(change,initial=0.)
                vals['extreme_position']=np.max(abs(s.u[sel]),initial=0.)/max(.001,np.nanquantile(abs(s.u),.99))
            items.append(vals)
    records=pd.DataFrame(items)
    fields=['epic','group','camp','k','tc']
    peers=records[records.epic!=records.peer].copy()
    same=peers[peers.same_channel]
    def stats(h):
        a=h.groupby(fields,as_index=False).agg(n=('z_direct','count'),median=('z_direct','median'),mean=('z_direct','mean'),
            high=('z_direct',lambda v:(v>3.).sum()),low=('z_direct',lambda v:(v<-3.).sum()))
        return a
    values=records[records.epic==records.peer].copy().drop(columns=['peer','same_channel'])
    for label,df in [('field',peers),('channel',same)]:
        a=stats(df).rename(columns=lambda v:v if v in fields else label+'_'+v)
        values=values.merge(a,on=fields,how='left',validate='one_to_one')
    emit(OUT/'simultaneous.csv.gz',records[['epic','peer','group','camp','k','tc','sign','p','d','same_channel','z_direct']])
    emit(OUT/'core.csv',values)
    z=values[values.sign==1]
    print(z[['epic','group','tc','quad_snr','quad_depth','quad_worst','mismatch','max_jump','field_median','field_high','field_low']].round(3).to_string(index=False),flush=True)


if __name__=='__main__':check(sys.argv[1])
