"""Estimate K2-only recovery from nominal calendar and prior spent control noise."""
from pathlib import Path
import sys,json,gzip
import numpy as np,pandas as pd
from scipy.stats import qmc,binom
from scipy.spatial import cKDTree
from scipy.special import ndtri
from imaged_power import k2span,count
from serendip_power import span
from latek_candidates import sph
from acquire import sha
D=Path('tmp/left')
c=pd.read_csv('design/serendip/noise.csv')

def noise(G):
    return np.exp(np.interp(G,c.g,np.log(c['median'])))

def ref():
    fs=[]
    for p in sorted(Path('design/host_inventory').glob('tic_*.json.gz')):
        fs+=json.loads(gzip.decompress(p.read_bytes()))['data']
    x=pd.DataFrame(fs).drop_duplicates('ID')
    out=[]
    for mission,fn,sv in (('C12','tail19','sigma_fcor'),('C19','return19','sigma')):
        stars=pd.read_csv('design/'+fn+'/sample.csv')
        pop=pd.read_csv('findings/'+fn+('/inventory.csv'if fn=='tail19'else '/comparisons.csv'))
        y=pop.merge(stars[['epic','tid']],on='epic').merge(x[['ID','GAIAmag']],left_on='tid',right_on='ID')
        if mission=='C12':y=y[y.campaign==12]
        y['baseline']=noise(y.GAIAmag)
        y['ratio']=y[sv]/y.baseline
        y['sigma_used']=y[sv];y['mission']=mission
        out.append(y[['mission','epic','tid','GAIAmag','baseline','ratio','sigma_used']])
        print('Training noise',mission,len(y),y.ratio.quantile([.16,.5,.84]).round(2).to_dict())
    z=pd.concat(out,ignore_index=True)
    z.to_csv(D/'calibration.csv',index=False)
    return {k:max(.90,float(q))for k,q in z.groupby('mission').ratio.median().items()}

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

def go():
    adjust=ref()
    x=pd.read_csv(D/'guarded.csv',dtype={'epic':str,'tid':str,'Gaia':str})
    a=pd.read_csv(D/'guard.csv')
    extra={'survey','hybrid','TESSprior','earlier','past_nearby','past_other_near','peers'}
    x['tess_only']=x.exclusions.fillna('').apply(lambda s:'|'.join(k for k in s.split('|')if k in extra-{'peers'}))
    x['residue']=x.exclusions.fillna('').apply(lambda s:'|'.join(k for k in s.split('|')if k not in extra))
    x['TESS_ID']=a.survey_duplicate|a.hybrid_duplicate|a.TESSprior_duplicate|a.earlier_duplicate|a.past_nearby_duplicate
    x['training_avoid']=x.tess_only.ne('')&~x.TESS_ID
    # Remove exact rows in purely static host inventory. Distinct rows still serve as guards.
    hosts=x.cohort.eq('hosts')
    x.loc[hosts&x.residue.eq('extra_inventory'),'residue']=''
    select=x.residue.eq('')&x.extra.isna()&x.idproof&x.alternate_product.isna()&(x.prior.isna()|hosts)
    x=x[select].copy()
    v=pd.DataFrame([power(r,adjust)for r in x.itertuples()])
    x=x.merge(v,on='epic')
    x['worth']=x.q16.ge(.010)|x.q25.ge(.015)
    x['ranked']=x.worth&~x.training_avoid
    x=x.sort_values(['ranked','weighted16','weighted25'],ascending=False).reset_index(drop=True)
    xyz=sph(x,'ra16','dec16')
    selected=[];result=[]
    for j,r in x.iterrows():
        if selected:
            sep=2*np.arcsin(np.linalg.norm(xyz[selected]-xyz[j],axis=1)/2)*206264.806247
            d=float((sep-x['pad'].iloc[selected].to_numpy()-r['pad']).min())
        else:d=1.e6
        if r.ranked and d>=315.:selected.append(j)
        result.append(d)
    x['remaining']=result;x['proposal']=x.index.isin(selected)
    x.to_csv(D/'power.csv',index=False,float_format='%.14g')
    z=x[x.proposal]
    print('Funnel',len(x),x.training_avoid.sum(),x.worth.sum(),len(z))
    print(z.groupby(['campaigns','TESS_ID'])[['q10','q16','q25','weighted16','weighted25']].agg(['size','sum']).to_string())
    print(x[x.TESS_ID|x.cohort.eq('hosts')].sort_values(['proposal','weighted16'],ascending=False)[['epic','tid','campaigns','GAIAmag','r','prv','dep1','q10','q16','q25','stress25','weighted16','proposal']].head(14).round(4).to_string(index=False))
    z[['epic','tid','Gaia','tm_name','ra16','dec16','pmra','pmdec','campaigns','prv','r','G','q16','q25','TESS_ID']].to_csv(D/'directions.csv',index=False,float_format='%.14g')
    print(sha((D/'directions.csv').read_bytes()))
if __name__=='__main__':go()
