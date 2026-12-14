"""Stellar scale tests, discovery ranges, exact positive controls and allowed paths."""
import numpy as np
import pandas as pd
from pathlib import Path
from rank_k2 import bounds
from serendip_plan import loc,cached,CONTROL,CALENDAR,bkjd
from serendip_power import sensitivity
from triplet_guards import verify,SCOPE,ROOT,PARENT
from block19_catalog import emit,read,pin
RUN=ROOT
CONTROL_STARS=tuple(CONTROL)
T_REF=2727.084072727272

def scales(x):
    rows=[]
    for w in x.itertuples():
        scenarios=[('MK',w.t,w.r),('tic_teff',w.Teff,w.r)]
        if str(w.epic)=='211332457':
            r98=1.9515-.352*9.8+.0168*9.8**2
            scenarios += [('clamp2600',2600.,w.r),('survey',T_REF,w.r),('clamp_MK',T_REF,r98),
                          ('warm',2850.,w.r),('cool_reference',w.teff,w.r)]
        for tag,t,r in scenarios:
            lum=r*r*(t/5772.)**4
            a=dict(epic=w.epic,label=tag,teff=t,r=r,mass=w.mass,lum=lum,MK=w.absK,
                   K13_domain=2600.<=t<=7200.,R15_MK_domain=4.6<w.absK<9.8,
                   R15_T_domain=2700.<t<4100.,discovery_range=(t>=2600.))
            for name,s in zip(('prv','prg','pmg','pem'),bounds(t)):
                a[name]=365.256*(lum/s)**.75/w.mass**.5
            rows.append(a)
    return pd.DataFrame(rows)


def plan():
    g=verify();x=g[g.epic.isin(SCOPE)].copy()
    assert list(x.epic)==list(SCOPE)
    scale=scales(x)
    emit(ROOT/'bracket.csv',scale)
    print(scale[['epic','label','teff','r','lum','prv','prg','pmg','pem','K13_domain']].round(5).to_string(index=False))
    rows=[];noise=read(PARENT/'noise.csv')
    for w in x.itertuples():
        a=scale[scale.epic==w.epic].copy();use=a[a.discovery_range]
        ref=a[a.label==('survey'if w.epic=='211332457'else'MK')].iloc[0]
        # Search the union. Durations scale with M, R and period, independent of the chosen flux prior.
        lo=use.prv.min();hi=use.pem.max()
        d=1.815*w.r*(ref.prg/w.mass)**(1./3.)
        for tag,blend in [('measured',w.flux13),('zero',0.),('wide',w.flux24+max(0.,w.flux36-w.flux24)/4.)]:
            row=w._replace(dur_h=d,prg=ref.prg,prv=lo,pem=hi,blend=blend)
            s=sensitivity(row,noise)
            s.update(blend=blend,case=tag)
            rows.append(s)
        for name,val in dict(prv=lo,pem=hi,prg=ref.prg,pmg=ref.pmg,t=ref.teff,lum=ref.lum,dur_h=d).items():
            x.loc[x.epic==w.epic,name]=val
        assert (w.train,w.test)==SCOPE[w.epic]
    power=pd.DataFrame(rows)
    emit(ROOT/'forecast.csv',power)
    print(power[['epic','case','blend','k_fcor','nobs','ntest','pair10','pair16','pair25','stress25']].round(3).to_string(index=False))
    x=x.merge(power[power.case=='measured'].drop(columns=['blend','case']),on='epic')
    x['tier']=np.where(x.epic.eq('211332457'),'late_M','mid_M')
    x['role']='discovery';x['later']='reserved';x['external_use']='forbidden'
    x['ra']=x.ra00;x['dec']=x.dec00
    names='epic tid Gaia source_id tm_name ra dec ra16 dec16 pmra pmdec G mag tm t mass r lum prv prg pmg pem dur_h blend k_fcor nearest min_dg plx eplx ruwe train test tier role later external_use pair10 pair16 pair25 single25'.split()
    emit(ROOT/'sample.csv',x[names])
    for name in ('clocks.csv','known.csv'):pin(ROOT/name,(PARENT/name).read_bytes())
    v=read(PARENT/'products.csv')
    v=v[v.role.eq('positive_control')];assert len(v)==5
    products=[]
    for w in x.itertuples():
        e=int(w.epic);c=w.train
        lo,hi=map(bkjd,CALENDAR[c])
        products.append(dict(epic=w.epic,tid=w.tid,campaign=c,role=w.role,lower_bkjd=lo-2.,upper_bkjd=hi+2.,**loc(e,c)))
    emit(ROOT/'products.csv',pd.concat([v,pd.DataFrame(products)],ignore_index=True))

if __name__=='__main__':plan()
