"""Unconditioned geometric detection efficiency under static seasons and discovery scatter."""
from pathlib import Path
import json,sys,re
import numpy as np,pandas as pd
from scipy.spatial import cKDTree
from scipy.stats import qmc
from scipy.special import ndtri
from serendip_power import DATES,span
from singlefold_catalog import visits,KEYS
from nearby_catalog import guard
from rank_k2 import bounds
from imaged_power import count
BASE=Path('tmp/deep')
N=4096
u=qmc.Sobol(9,scramble=True,seed=846193).random_base2(12)
# A fixed scrambled sequence gives reproducible transit phase and noise draws.
A=ndtri(u[:,4])
B=ndtri(u[:,5])
C=ndtri(u[:,6])
AGE=(0.,15.,16.,17.5,18.5,27.)
def guards(a,root):
    # Prior K2 exposure map, no flux retrieval. Campaign-specific conflict guard.
    k=BASE/'returns.csv'
    if not k.is_file():
        c=visits(root);c.to_csv(k,index=False)
    v=pd.read_csv(k,dtype=str)
    # Cross-check all subsequent independently tested or explicitly retired star IDs.
    exposed={16:[211642289,211904757,211410771,211718187,211423671,211908826,211934092],17:[212456147,212621588,212609826,212744106],18:[211407372]}
    d=pd.read_csv('design/sample.csv',dtype=str)
    for c,ep in exposed.items():
        z=d[d.epic.isin([str(j)for j in ep])].copy()
        z['reasons']=str(c)+'_reserved'
        v=pd.concat([v,z[['epic','tid','Gaia','ra','dec','reasons']]],ignore_index=True)
    x=a.copy()
    x['kdist']=np.inf;x['kconflict']=False
    for c in (16,17,18):
        sel=a.test.eq(c)
        p=v[v.reasons.str.contains(str(c)+'_')].copy()
        t=a[sel]
        s,m,h=guard(t,p,KEYS,315.,years=AGE)
        x.loc[sel,'kdist']=s
        x.loc[sel,'kconflict']=h
        print('guard',c,len(p),sum(h),m.sum(),flush=True)
    # Static cross-match to other K2 allocations only. Our own sample is not excluded.
    others=[]
    for key in ('blocked','external','nearby','latek','serendip','triplet','left19','tail19','return19','m67','precision','fill','imaged','relay'):
        d=pd.read_csv('design/'+key+'/sample.csv',dtype=str)
        if 'ra'not in d:
            if 'ra16'not in d:continue
            d=d.rename(columns={'ra16':'ra','dec16':'dec'})
        others.append(d)
    for p in ('design/optics/analog.csv','findings/isolated/212621588/test_design/analog.csv','../outer/kbridge/eligible.csv'):
        others.append(pd.read_csv(p,dtype=str))
    z=pd.concat(others,ignore_index=True)
    s,m,h=guard(x,z,KEYS,315.,years=AGE)
    x['external_k2']=h;x['external_k2_sep']=s
    return x
def sim(r):
    # Campaign windows are rounded calendar bounds, trimmed at either end.
    z=dict(epic=r.epic)
    lo=max(2.5,r.prv*1.01);hi=min(145.,r.pem*.99)
    p=lo*(hi/lo)**u[:,0];f=p*u[:,1];b=.97*u[:,2]
    d=1.815*r.r*(p/r.mass)**(1./3.)*np.sqrt(1.-b*b)/24.
    dg=1.e6/(109.076*r.r)**2/(1.+r.blend)
    # Evaluate phases of independent repeated visits. Treat cadence availability as
    # a whole-event Bernoulli loss. Do not ingest timestamps from any later visit.
    rng=np.random.default_rng(int(r.epic))
    n=0.;t1=0.;t2=0.
    for c in map(int,r.train.split()):
        [(l,h)]=span(c)
        a=count([(l,h)],f,p,d).astype(int)
        j0=np.ceil((l+d*.5-f)/p)
        for j in range(a.max()):
            seen=(a>j)&(rng.random(N)<.84);tt=f+(j0+j)*p
            n=n+seen;t1=t1+seen*tt;t2=t2+seen*tt*tt
    [(l,h)]=span(r.test)
    m=rng.binomial(count([(l,h)],f,p,d).astype(int),.80)
    # Noise in ppm per long cadence, with variable transit profile and dilution.
    dm=max(8.,r.S)
    candidate=np.clip(dm/r.median_sff,.65,2.5)*r.median_fcor
    km=r.actual_fcor if np.isfinite(r.actual_fcor) else candidate
    new=km if r.has_ev else dm
    # Matched energy approximates exposure integration plus center-to-limb loss.
    energy=.67*np.minimum(1.,d/.035)
    q=dg*np.sqrt(d*energy/.020434)
    D=q/new*np.sqrt(n)*np.exp(.18*A)/1.28
    T0=q/np.sqrt(km*r.median_fcor)*np.exp(.48*B+.15*A)/1.28
    T=T0*np.sqrt(m)
    z.update(d1=dg,fc_est=km,d_used=new,n2=((n>=2)&(m>=2)).mean(),n3=((n>=3)&(m>=2)).mean(),post2=(m>=2).mean(),w_med=np.median(d)*24.)
    # Crude 1 sigma timing propagation for a single linear ephemeris. Ignore
    # cycle count alternatives and account for the residual shift search in T.
    good=n>=2.
    variance=np.maximum(0.,(t2-t1*t1/np.maximum(n,1))/np.maximum(n,1))
    lever=np.sqrt(1.+((l+h)*.5-t1/np.maximum(n,1))**2/np.maximum(variance,.01))
    for k,rad in (('10',1.),('16',1.6),('25',2.5)):
        DD,TT,TS=D*rad**2,T*rad**2,T0*rad**2
        sig=lever*np.sqrt(d*.020434/2.)/np.maximum(DD,1.)
        limit=np.sqrt(25.+2.*np.log(1.+4.*sig/d))
        avail=good&(m>=2)&(TS>=2.5)&(TT>=limit)
        complete=avail&(DD>=8.)&(n>=3.)
        z['q'+k]=complete.mean()
        z['single'+k]=((n>=3.)&(m>=1)&(TT>=limit)&(DD>=8.)).mean()
        z['strong'+k]=(complete&(DD>=12.)&(TT>=1.5*limit)&(TS>=3.75)).mean()
        z['boost'+k]=(avail&(n>=3.)&(DD*dm/max(1.,new)>=8.)).mean()
        z['weaker'+k]=(avail&(n>=3.)&(DD>=6.)&(DD<8.)).mean()
        z['gain'+k]=(avail&(n>=3.)&(DD*new/km>=8.)).mean()
        z['teff'+k]=np.mean(complete*(r.r*.0046505/(r.mass*(p/365.256)**2)**(1./3.)))
        z['timed'+k]=np.mean(complete&(sig<.25))
    return z
def main():
    x=pd.read_csv(BASE/'primary.csv',dtype={'epic':str,'tid':str,'Gaia':str,'train':str})
    x=guards(x,Path('..'))
    x['catalog']=x['flags'].isna()&x.source.isin(['TIC','triage_MK'])&(x.plx>0.)&(x.eplx/x.plx<.11)&x.Kmag.notna()&x.C.between(1.4,4.9)&(x.blend<.15)&x.G.between(9.,19.5)
    x['clean']=x.catalog&~x.kconflict&~x.external_k2
    x.to_csv(BASE/'counts.csv',index=False)
    print(x.groupby(['group'])[['catalog','kconflict','external_k2','clean']].sum(),flush=True)
    z=x[x.catalog].copy()
    u=pd.DataFrame([sim(r)for r in z.itertuples()])
    m=z.merge(u,on='epic')
    m.to_csv(BASE/'power.csv',index=False)
    a=m[m.clean].copy()
    print('clear',len(a),flush=True)
    b=a.groupby('group')
    print(b[['q10','q16','q25','strong16','strong25','gain16','single16','teff16','timed16','weaker16']].sum().round(3).to_string(),flush=True)
    s=a[(a.q16>.08)|(a.q25>.25)]
    print('power',len(s));print(s.groupby('group').size())
    print(s.sort_values('q16',ascending=False)[['epic','group','train','test','G','r','prv','blend','S','fc_est','q10','q16','q25']].head(16).round(3).to_string(index=False))
if __name__=='__main__':main()
