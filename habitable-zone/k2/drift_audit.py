"""Post-search summaries and sign-mirrored stress checks using only the registered visits."""
from pathlib import Path
from functools import lru_cache
from collections import defaultdict
import sys
import numpy as np
import pandas as pd
from drift_search import authorize,measurements,pieces,tables,fixed
from drift_inventory import emit,read,OUT,PLAN,sha
from drift_access import store
from imaged_kernel import phase,CAD,template,width,profile,STEP
from drift_plan import CAL


def extra_control():
    _,ctl,_,windows=tables()
    r,=ctl[ctl.epic=='210897587'].itertuples()
    obs,blocks=measurements(r)
    records=[]
    for mode in ('main','wide','tight','pdc'):
        v=pieces(obs,mode,True)
        for w in blocks:
            if w.role!='catalog':continue
            assert w.default==0.
            for sign in (1,-1):
                records.append(dict(epic=r.epic,planet=w.source,mode=mode,sign=sign,period=w.period,
                    epoch=w.epoch,duration=w.duration,**fixed(v,w.period,w.epoch,w.duration,sign)))
    out=pd.DataFrame(records)
    emit(OUT/'control_extra.csv',out)
    print(out[(out.sign==1)&(out['mode']=='main')][['planet','period','z','n']].round(3).to_string(index=False))


def centers(a,b,e,p):
    return [e+k*p for k in range(int(np.ceil((a-e)/p)),int(np.floor((b-e)/p))+1)]


def joined():
    d=read(OUT/'diagnostics.csv.gz')
    e=read(OUT/'events.csv.gz')
    x=tables()[0]
    exact=['epic','sign','p','first','d']
    mm=e[(e['mode']=='main')&e.usable].groupby(exact)
    common=[]
    records=[]
    for v in d[d.robust].itertuples():
        r,=x[x.epic==v.epic].itertuples()
        z=mm.get_group((v.epic,v.sign,v.period,v.epoch,v.duration)).sort_values('tc')
        assert len(z)==v.main_n
        grouped=tuple(z.tc);key=(v.epic,v.sign)
        match=None
        for j,(stored,mark,ds)in enumerate(common):
            if key!=stored:continue
            overlap=np.mean(np.min(abs(z.tc.to_numpy()[:,None]-np.array(mark)),axis=1)<.65*max(ds,v.duration))
            if overlap>=.75 and len(z)>=.75*len(mark):match=j;break
        if match is None:
            match=len(common);common.append((key,grouped,v.duration))
        forecast=centers(*CAL[16],v.epoch,v.period)
        repeat=sum(len(centers(*CAL[k],v.epoch,v.period))for k in(5,18))
        q=np.array(z.z)
        share=max(q*q)/(q@q)
        strongest=z.loc[z.z.idxmax()]
        records.append(dict(epic=v.epic,tid=r.tid,role=r.role,sign=v.sign,group=match,rank=v.order,p=v.period,t=v.epoch,
            d=v.duration,n=v.main_n,expected=repeat,anchor=strongest.tc,max_share=share,
            main=v.main_z,wide=v.wide_z,tight=v.tight_z,pdc=v.pdc_z,
            z5=v.main_z5,z18=v.main_z18,drop=v.main_drop,minimum=v.main_floor,
            area_radius=v.radius,flux=v.flux,circ=v.ratio,nominal_hz=r.prv<=v.period<=r.pem,
            stable=v.main_stable,reset=v.main_reset,return_count=len(forecast),
            weakest=min(v.main_z,v.wide_z,v.tight_z,v.pdc_z),epoch_list=' '.join(f'{a:.5f}'for a in grouped),
            strengths=' '.join(f'{a:.2f}'for a in q),forecast=' '.join(f'{a:.5f}'for a in forecast)))
    if not records:raise ValueError('No robust review clocks')
    z=pd.DataFrame(records)
    z['aliases']=z.groupby('group').group.transform('size')
    z['stress']=np.minimum.reduce([z.main,z.wide+.6,z.tight+1.5,z.pdc+3.])+np.minimum(z['drop'],6.)*.3-2.*z.reset
    z=z.sort_values('stress',ascending=False)
    z['leading']=~z.group.duplicated()
    emit(OUT/'correlated.csv',z)
    s=z[z.leading].sort_values('stress',ascending=False)
    print('All clocks and event groups',z.groupby('sign').size().to_dict(),s.groupby('sign').size().to_dict(),flush=True)
    print(s[['epic','sign','p','d','n','expected','aliases','main','wide','tight','pdc','drop','area_radius','nominal_hz','return_count','epoch_list']].round(4).head(25).to_string(index=False),flush=True)
    return z


def report():
    inn=read(OUT/'known.csv')
    s=inn[(inn['mode']=='main')&(inn.sign==1)]
    print('Controls above 5',sum(s.z>=5),len(s),flush=True)
    a=read(OUT/'outcome.csv')
    print(a.groupby(['role','sign'])[['tested','review','robust']].sum(),flush=True)
    if (OUT/'injections.csv').exists():
        g=read(OUT/'injections.csv')
        print(g.groupby(['role','sign']).agg(n=('epic','size'),median_z=('z','median'),median_ratio=('throughput','median'),
            fixed5=('z',lambda q:(q>=5).sum()),blind=('blind','sum'),match=('matched','sum'),review=('review','sum')).round(3),flush=True)


if __name__=='__main__':
    authorize(sys.argv[1])
    if '--extra'in sys.argv:extra_control()
    if '--summary'in sys.argv:joined();report()
