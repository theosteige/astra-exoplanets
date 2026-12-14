"""Generate the K2-only ecliptic split from the signed static snapshots."""
from pathlib import Path
from types import SimpleNamespace as NS
import json
import numpy as np,pandas as pd
from scipy.stats import qmc,binom
from scipy.special import ndtri
from imaged_power import k2span,count,DATES,bkjd
from serendip_power import span
from serendip_plan import loc,cached,CONTROL
from triplet_plan import scales
from left19_astro import RUN,identify,query
from left19_guards import check
from rank_k2 import bounds
from acquire import sha,A
from block19_catalog import read,emit,pin

PARENT=Path('design/triplet')
THESIS=(246049351,12)
SCOPE=(3,12)
CAND='https://riull.ull.es/xmlui/bitstream/handle/915/24297/491505_1260670.pdf?sequence=1#page=106'

def noise(G):
    c=read(Path('design/serendip/noise.csv'))
    return np.exp(np.interp(G,c.g,np.log(c['median'])))

def power(r,adjust):
    a,b=map(int,r.campaigns.split())
    lo=max(2.5,r.prv*1.01);hi=.99*r.pem
    u=qmc.Sobol(9,scramble=True,seed=int(r.epic)).random_base2(14)
    p=lo*(hi/lo)**u[:,0];phase=p*u[:,1];impact=.94*u[:,2]
    dep=1.e6/(109.076*r.r)**2/(1.+(r.contratio if np.isfinite(r.contratio)else .2))
    duration=1.815*r.r*(p/r.m)**(1./3.)*np.sqrt(1.-impact**2)/24.
    def calendar(i):
        if i==19:return [(3536.51806924,3543.77302294)]
        if i in (2,15):return span(i)
        return k2span(i)
    N0,N1=[count(calendar(c),phase,p,duration)for c in (a,b)]
    n0=binom.ppf(u[:,3],N0,.86);n1=binom.ppf(u[:,4],N1,.89)
    base=noise(r.GAIAmag)
    adj=adjust.get('C'+str(a),1.0);adj2=adjust.get('C'+str(b),1.0)
    std=np.exp(.27*ndtri(u[:,5]))
    z=dep*np.sqrt(duration*24.*.68/.49)/(base*1.14*std)
    z0=z*np.sqrt(n0)/adj*np.exp(.29*ndtri(u[:,6]))
    z1=z*np.sqrt(n1)/adj2*np.exp(.38*ndtri(u[:,7]))
    prop=.00465047*r.r/(r.m*(p/365.256)**2)**(1./3.)
    out=dict(epic=r.epic,noise_first=base*adj,noise_reserve=base*adj2,dep1=dep,
       raw_both=np.mean((N0>=2)&(N1>0)),one=np.mean(n1>0),multi=np.mean(n0>=3),median_n0=np.median(n0))
    for key,rad in [('10',1.),('16',1.6),('25',2.5)]:
        zf=z0*rad**2;zr=z1*rad**2
        passes=(zf>=8.)&(zr>=4.5)&(n0>=2)
        out['q'+key]=np.mean(passes)
        out['d'+key]=np.mean((zf>=8.)&(n0>=2))
        out['weighted'+key]=np.mean(prop*passes)
        out['strict'+key]=np.mean((zf>=9.)&(zr>=6.)&(n0>=3))
        out['stress'+key]=np.mean((zf>=12.)&(zr>=6.75)&(n0>=2))
    return out

def adjusted():
    q=read(RUN/'calibration.csv')
    assert q.groupby('mission').size().to_dict()=={'C12':143,'C19':40}
    assert np.allclose(q.ratio,q.sigma_used/q.baseline)
    assert not set(q.epic)&set(read(RUN/'directions.csv').epic)
    return {k:max(.90,float(v))for k,v in q.groupby('mission').ratio.median().items()}

def selection():
    # Full reproducibility starts from static assessments and the historical
    # guarded metadata, never from a light curve.
    x=read(RUN/'power.csv');d=read(RUN/'directions.csv')
    y=x[x.worth&~x.training_avoid&(x.remaining>=315.)].copy()
    assert set(y.epic)==set(d.epic)and len(d)==38
    a=adjusted()
    for w in y.itertuples():
        if w.epic=='204489514':continue
        for k,v in power(w,a).items():
            if k!='epic':assert np.isclose(v,getattr(w,k),rtol=1.e-10,atol=1.e-6),(w.epic,k,v,getattr(w,k))
    q=read(RUN/'static.csv')
    z=q[q.resolved&q.field&q.star&q.astrom].copy()
    assert len(z)==32 and z.train.value_counts().to_dict()=={12:31,3:1}
    assert z.test.eq(19).all() and not z.epic.isin({'204489514','246023512','246049351'}).any()
    return z

def samefield():
    e,c=THESIS
    m=json.loads((A/'tail19'/f'{e}_{c}.json').read_bytes())
    k=read(Path('findings/tail19/inventory.csv'))
    d=k[k.epic==str(e)].iloc[0]
    assert m['fcor_sha']==d.fcor_sha and m['sff_sha']==d.sff_sha
    assert m['url_fcor']==loc(e,c)['FCOR'] and m['url_sff']==loc(e,c)['SFF']
    s=read(Path('design/tail19/sample.csv'))
    w=s.loc[s.epic.eq(str(e))].iloc[0]
    v=dict(epic=e,tid=int(w.tid),campaign=c,r=w.r,mass=w.m,prg=w.prg,dur_h=w.hz_hours,lum=w.L,
           role='previously reported signal, two reductions only',clock=CAND,period=4.333,epoch_bkjd=2906.757,
           duration=.073,allowed=['FCOR','SFF'],PDC='forbidden',receipt=m)
    pin(RUN/'field_control.json',(json.dumps(v,indent=2)+'\n').encode())

def plan():
    check()
    emit(RUN/'static.csv',identify(*query(False)))
    x=selection()
    scale=scales(x);emit(RUN/'bracket.csv',scale)
    trials=[];a=adjusted()
    for w in x.itertuples():
        s=scale[(scale.epic==w.epic)&scale.discovery_range]
        assert len(s)==2 and s.R15_MK_domain.all()
        x.loc[x.epic==w.epic,'prv']=s.prv.min()
        x.loc[x.epic==w.epic,'pem']=s.pem.max()
        for case,b in [('inner13',w.flux13),('wide',w.flux24+.25*max(0.,w.flux36-w.flux24)),('zero',0.)]:
            for v in s.itertuples():
                r=NS(epic=w.epic,GAIAmag=w.G,r=w.r,m=w.mass,campaigns=w.visits,contratio=b,prv=v.prv,pem=v.pem)
                out=power(r,a);out.update(case=case,label=v.label,blend=b)
                trials.append(out)
    p=pd.DataFrame(trials)
    emit(RUN/'forecast.csv',p)
    print(p.groupby(['case','label'])[['q10','q16','q25','weighted16','weighted25']].sum().round(5))
    f=p[p.case.eq('inner13')&p.label.eq('MK')].copy()
    cols=['epic','noise_first','noise_reserve','one','multi','q10','q16','q25','weighted16','weighted25']
    x=x.drop(columns=['q16','q25','weighted16','weighted25']).merge(f[cols],on='epic',validate='one_to_one')
    x['tier']=np.where(x.r<.145,'late_M','mid_M')
    x['role']='discovery';x['later']='reserved';x['external_use']='forbidden'
    x['ra']=x.ra00;x['dec']=x.dec00
    names='epic tid Gaia source_id tm_name ra dec ra16 dec16 pmra pmdec G mag tm t mass r lum prv prg pmg pem dur_h blend nearest min_dg plx eplx ruwe train test tier role later external_use'.split()+cols[1:]
    emit(RUN/'sample.csv',x[names])
    for name in ('clocks.csv','known.csv'):pin(RUN/name,(PARENT/name).read_bytes())
    v=read(PARENT/'products.csv')
    v=v[v.role.eq('positive_control')];assert len(v)==5
    products=[]
    for w in x.itertuples():
        e=int(w.epic);c=w.train;assert c in SCOPE
        lo,hi=map(bkjd,DATES[c])
        products.append(dict(epic=w.epic,tid=w.tid,campaign=c,role=w.role,lower_bkjd=lo-2.,upper_bkjd=hi+2.,**loc(e,c)))
    emit(RUN/'products.csv',pd.concat([v,pd.DataFrame(products)],ignore_index=True))
    if not (RUN/'field_control.json').exists():samefield()
    print('SHA',sha((RUN/'sample.csv').read_bytes()),sha((RUN/'products.csv').read_bytes()))

if __name__=='__main__':plan()
