"""Forecast sensitivity using only static properties and two spent K2 noise ledgers."""
from pathlib import Path
import json,sys
import numpy as np
import pandas as pd
from scipy.special import ndtri
from scipy.stats import qmc,binom
from imaged_power import bkjd,count
from rank_k2 import bounds
from block19_catalog import read
from serendip_guard import RUN
from serendip_astro import raw

DATES={2:('20140823','20141113'),4:('20150207','20150423'),
       5:('20150427','20150710'),6:('20150714','20150930'),13:('20170308','20170527'),
       15:('20170823','20171119'),16:('20171207','20180225'),17:('20180302','20180508'),18:('20180513','20180702')}
PLAN='https://keplergo.github.io/KeplerScienceWebsite/data-products.html'

def empirical():
    # Independent of all shortlisted stars. Use the two existing summary
    # tables regardless of apparent periodicity or detection significance.
    rows=[]
    for group in ('coherent','singlefold'):
        inv=pd.read_csv('findings/'+group+'/inventory.csv')
        meta=pd.read_csv('design/'+group+'/sample.csv')
        rows.append(inv.merge(meta[['epic','tid']],on='epic',validate='many_to_one'))
    z=pd.concat(rows,ignore_index=True)
    assert not z.duplicated(['epic','campaign']).any()
    s=pd.concat([pd.read_csv('design/'+n)for n in ('stellar.csv','latek/tic.csv')]).drop_duplicates('ID')
    x=z.merge(s[['ID','GAIAmag','Teff']],left_on='tid',right_on='ID')
    s=x[x.n_shared.ge(1200)&x.GAIAmag.between(11.5,20.5)&x.sigma_fcor.gt(0.)&x.sigma_sff.gt(0.)].copy()
    s['bin']=s.GAIAmag.round().astype(int)
    f=s.groupby('bin')
    q=pd.DataFrame(dict(n=f.size(),g=f.GAIAmag.median(),low=f.sigma_fcor.quantile(.16),median=f.sigma_fcor.median(),
                        high=f.sigma_fcor.quantile(.84),sff=f.sigma_sff.median())).reset_index()
    return q,set(z.epic.astype(str))

def hz(q,f):
    q['plx']=q.plx_raw-(q.bias.fillna(0.)if 'bias'in q else 0.)
    q['absK']=q.Kmag+5.*np.log10(q.plx.where(q.plx>0.)/100.)
    k=q.absK
    q['r']=1.9515-.3520*k+.0168*k**2
    q['mass']=10**np.polynomial.polynomial.polyval(k-7.5,[-.642,-.208,-.000843,.00787,.000142,-.000213])
    grid=np.asarray(json.loads(Path('design/nearby/sources.json').read_bytes())['temperature']['MK_Teff'])
    q['t_mk']=np.interp(k,*grid.T)
    q['t']=np.where(k.lt(5.15),q.Teff,q.t_mk)
    q['lum']=q.r**2*(q.t/5772.)**4
    for field,s in zip(('prv','prg','pmg','pem'),bounds(q.t)):
        q[field]=365.256*(q.lum/s)**.75/np.sqrt(q.mass)
    q['dur_h']=1.815*q.r*(q.prg/q.mass)**(1./3.)
    contamination=[]
    for a in q.itertuples():
        c=f[(f.epic==a.epic)&(f.source_id!=a.source_id)].copy()
        ra,dec=(a.ra175,a.dec175)if 'ra175'in q else(a.ra2016,a.dec2016)
        c['d']=np.hypot((c.ra-ra)*3600*np.cos(np.deg2rad(dec)),(c.dec-dec)*3600)
        c['frac']=10.**(-.4*(c.phot_g_mean_mag-a.G))
        contamination.append(dict(epic=a.epic,flux8=c.loc[c.d<=8.,'frac'].sum(),
               flux13=c.loc[c.d<=13.,'frac'].sum(),flux24=c.loc[c.d<=24.,'frac'].sum(),flux36=c.loc[c.d<=36.,'frac'].sum(),
               near_bright=c.loc[c.frac>.1,'d'].min(),near_all=c.d.min()))
    z=q.merge(pd.DataFrame(contamination),on='epic')
    z['blend']=z.flux13
    z['star']=z.absK.between(4.60,9.85)&z.t.between(2600.,4300.)&z.color.between(1.4,4.9)&(z.eplx<z.plx*.09)&(abs(z.Teff-z.t).fillna(0.)<320.)
    z['astrom']=z.resolved&z.ruwe.lt(1.4)&(z.sep<.7)
    if 'ipd'in z:z['astrom']&=z.ipd.le(3)&~z.unreliable_g&~z.unreliable_astrometry
    z['field']=z.near_all.fillna(100.).gt(4.)&z.flux13.lt(.09)&z.flux24.lt(1.)&z.flux36.lt(8.)
    z['train']=z.visits.str.split().str[0].astype(int)
    z['test']=z.visits.str.split().str[-1].astype(int)
    return z

def span(c):
    a,b=map(bkjd,DATES[int(c)])
    return [(a+1.,b-1.)]

def sensitivity(r,noise):
    base=np.exp(np.interp(r.G,noise.g,np.log(noise['median'])))
    sff=np.exp(np.interp(r.G,noise.g,np.log(noise.sff)))
    a=qmc.Sobol(8,scramble=True,seed=int(r.epic)).random_base2(14)
    lo=max(2.5,1.01*r.prv);hi=min(145.,.99*r.pem)
    if hi<=lo:return dict(epic=r.epic,k_fcor=base,k_sff=sff)
    p=lo*(hi/lo)**a[:,0]
    ph=p*a[:,1]
    d=1.815*r.r*(p/r.mass)**(1./3.)*np.sqrt(1.-(.94*a[:,2])**2)/24.
    full=[count(span(c),ph,p,d)for c in (r.train,r.test)]
    n1,n2=[binom.ppf(a[:,j+3],n,.85)for j,n in enumerate(full)]
    d1=1.e6/(109.076*r.r)**2/(1.+r.blend)
    # 0.7 is a matched-energy factor covering LC smearing, ingress and
    # in-event gaps. A noise inflation is applied separately below.
    shared=np.exp(.27*ndtri(a[:,5]))
    z=d1*np.sqrt(d*24.*.7/.49)/base/shared
    z1,z2=[z*np.sqrt(n)*np.exp(.30*ndtri(a[:,j+6]))/1.15 for j,n in enumerate([n1,n2])]
    out=dict(epic=r.epic,lower=lo,upper=hi,k_fcor=base,k_sff=sff,depth1=d1,
          both=np.mean((full[0]>=1)&(full[1]>=1)),multi=np.mean((n1>=3)&(n2>=1)),
          paired=np.mean((n1>=2)&(n2>=1)),nobs=np.median(n1),ntest=np.median(n2))
    for key,rad in [('10',1.),('16',1.6),('20',2.),('25',2.5)]:
        a1=z1*rad**2;a2=z2*rad**2
        out['train'+key]=np.mean((a1>=8.)&(n1>=2))
        out['test'+key]=np.mean(a2>=4.)
        out['multi'+key]=np.mean((a1>=8.)&(n1>=3)&(a2>=4.))
        out['pair'+key]=np.mean((a1>=8.)&(n1>=2)&(a2>=4.))
        out['stress'+key]=np.mean((a1>=8.*1.5)&(n1>=2)&(a2>=4.*1.5))
        out['single'+key]=np.mean((a1>=9.)&(n1==1)&(a2>=8.))
    return out

def compute():
    k,disjoint=empirical();q,f=raw()
    assert not set(q.epic)&disjoint
    z=hz(q,f)
    y=pd.DataFrame([sensitivity(r,k)for r in z.itertuples()])
    x=z.merge(y,on='epic')
    x['clean']=x.astrom&x.field&x.star
    x['high']=x.clean&(x.pair16.ge(.035)|x.pair25.ge(.20))
    x['secondary']=x.clean&~x.high&(x.pair25.ge(.025)|x.single25.ge(.10))
    return k,x

if __name__=='__main__':
    RUN.mkdir(parents=True,exist_ok=True)
    k,x=compute();key='power4' if '--dr4'in sys.argv else 'power3'
    k.to_csv(RUN/'noise.csv',index=False,float_format='%.14g')
    x.to_csv(RUN/(key+'.csv'),index=False,float_format='%.14g')
    print(k.round(1).to_string(index=False))
    print(x.groupby(['primary'])[['star','astrom','field','clean','high','secondary']].sum())
    columns='epic tid visits G r t prv k_fcor nearest min_dg ruwe multi16 pair16 pair25 stress25 single25 high'.split()
    print(x[x.high|x.secondary].sort_values(['high','pair16','pair25'],ascending=False)[columns].round(3).to_string(index=False))
    print('Excluded',x[~x.clean].sort_values('pair16',ascending=False)[['epic','G','pair16','pair25','star','astrom','field']].head(7).round(2).to_string(index=False))
