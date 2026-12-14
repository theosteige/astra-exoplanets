"""Unfitted cadence coverage and robust local flux summaries for all inspected dimmings."""
from collections import defaultdict
from pathlib import Path
import sys,math
import numpy as np
import pandas as pd
from gap_projection import load
from block19_kernel import phase,shape,CAD,mad
from blockedge import split
from fold_rotation import remove


def inspect(v,blocks,ordinal,epoch,period,reference):
    holes,_=split(blocks)
    D=v['duration'];sg=v['sign']
    for a,((t,y),(pre,post)) in enumerate(zip(blocks,holes)):
        mask=(abs(phase(t,period,epoch))>D+.5*CAD)&(abs(phase(t,period,epoch+period*.5))>D+.5*CAD)
        short,drift,info=remove(t,y,mask)
        sig=mad(np.diff(drift)[np.diff(t)<1.5*CAD])/np.sqrt(2.)
        for i in range(math.ceil((t[0]-epoch)/period),math.floor((t[-1]-epoch)/period)+1):
            tc=epoch+i*period
            dt=t-tc;h=shape(dt,D)
            panel=abs(dt)<.18
            inner=h>.08
            near=abs(dt)<max(.36,4.*D)
            baseline=near&(abs(dt)>D+CAD)
            row=dict(epic=v['epic'],rank=v['rank'],sign=sg,order=ordinal,reference=reference,
                     period=period,epoch=epoch,cycle=i,arm='LR'[a],center=tc,duration=D,
                     sigma=sig,rotation=info['short_period'],available=int(panel.sum()),
                     min_abs=abs(dt).min(),before=np.sum(baseline&(dt<0)),after=np.sum(baseline&(dt>0)),
                     observed_area=h.sum()*CAD/(.87*D),inside=inner.sum(),adjacent=(inner&(pre|post)).sum(),
                     min_dt=dt[dt<0].max()if (dt<0).any()else np.nan,
                     max_dt=dt[dt>0].min()if (dt>0).any()else np.nan)
            points=[]
            if panel.any()and row['before']>=3 and row['after']>=3:
                base=np.polyfit(dt[baseline],drift[baseline],1)
                r=-sg*(drift-np.polyval(base,dt))/sig
                row['direct_z']=r@h/(h@h)**.5 if h@h>0 else np.nan
                if reference:
                    for j in np.flatnonzero(panel):
                        points.append(dict(epic=v['epic'],rank=v['rank'],sign=sg,arm=row['arm'],cycle=i,center=tc,
                            bkjd=t[j],offset=dt[j]/CAD,flux=y[j],drift=drift[j],scaled=r[j],template=h[j],
                            before_gap=pre[j],after_gap=post[j]))
            yield row,points


def run(area):
    src,audit=load(area)
    obs=[];detail=[]
    for v in audit.table('support').to_dict('records'):
        if not v['review']or v['sign']!=1:continue
        inv,arms=src.masked(int(v['epic']))
        common=v['epic']=='245940514'
        orders=range(1,9) if common else (1,)
        for order in orders:
            p=v['period']*(4. if common else 1.)/order
            primary=(order==4 if common else order==1)
            for r,rows in inspect(v,arms,order,v['epoch'],p,primary):
                assert r['center']<inv['left']-.25 or r['center']>inv['right']+.25
                obs.append(r);detail.extend(rows)
    if obs:
        f=pd.DataFrame(obs)
        src.emit(src.RESULTS/'cadence_coverage.csv',f)
        src.emit(src.RESULTS/'nearby_flux.csv.gz',pd.DataFrame(detail))
        print(f[f.reference][['epic','center','available','min_dt','max_dt','inside','adjacent','observed_area','direct_z']].round(5).to_string(index=False))


if __name__=='__main__':run(sys.argv[1])
