"""Geometry-only TESS follow-up estimates. No visit files, clocks, photometry or pixel requests."""
import json
from pathlib import Path
import numpy as np,pandas as pd
from scipy.special import ndtri
from scipy.stats import qmc
from block19_catalog import emit
from imaged_power import count,bkjd
from deep_catalog import R,F
source=Path('design/fill')
plan=json.loads((source/'model.json').read_bytes())
limits=json.loads((source/'schedule.json').read_bytes())['sectors']
Q=F/'geometry'
def windows(s,pad):
    t=np.array([j['tjd']for j in limits[str(s)]['times']]).reshape((-1,2))+2167.
    return [(a+pad,b-pad)for a,b in t if b>a+2.*pad]
def predict(r):
    u=qmc.Sobol(8,scramble=True,seed=int(r.epic)).random_base2(12)
    s0,s1,s2,s3=[ndtri(u[:,j])for j in (4,5,6,7)]
    p=(lo:=max(2.55,r.prv*1.01))*(min(145.,r.pem*.99)/lo)**u[:,0]
    phi=p*u[:,1]
    d=1.815*r.r*(p/r.mass)**(1./3.)*np.sqrt(1.-(.97*u[:,2])**2)/24.
    k=1.e6/(109.076*r.r)**2/(1.+r.blend)
    q=k*np.sqrt(.67*np.minimum(1.,d/.035)*d/.020434)
    rng=np.random.default_rng(r.epic)
    # Use only static scheduling data for both first visits and potential returns.
    def span(c):
        a,b=map(bkjd,plan['k2_calendar'][str(c)])
        return [(a+1.,b-1.)]
    n=sum(rng.binomial(count(span(c),phi,p,d).astype(int),.84)for c in r.train.split())
    m=rng.binomial(count(span(r.test),phi,p,d).astype(int),.8)
    z1=q/r.d_used*np.sqrt(n)*np.exp(.18*s0)/1.28
    z2=q/np.sqrt(r.fc_est*r.median_fcor)*np.exp(.48*s1+.15*s0)/1.28
    b=np.abs(np.rad2deg(np.arcsin(np.sin(np.deg2rad(r.dec16))*np.sin(np.deg2rad(27.12825))+
                  np.cos(np.deg2rad(r.dec16))*np.cos(np.deg2rad(27.12825))*np.cos(np.deg2rad(r.ra16-192.85948)))))
    tm=r.Tmag-14.
    sectors=sorted(map(int,r.geom.split()))if type(r.geom)==str else []
    for scenario,pad,scale in [('nominal',.4,1.),('stress',.95,1.3)]:
        total=np.zeros(len(p));nt=np.zeros(len(p));days=0.;ntwo=np.zeros(len(p))
        for s in sectors:
            ranges=windows(s,pad)
            a=count(ranges,phi,p,d)
            sig=np.exp(np.dot([1.,tm,max(0.,tm)**2,b<22.,b<12.,s>=27,r.dec16<-50.],plan['early_noise_beta']))
            if s>55:sig/=np.sqrt(plan['late_noise_weight'])
            total+=a/(sig*scale)**2;nt+=a
            days+=sum(v-u for u,v in ranges)
            if str(s)in str(r.short).split():ntwo+=a
        zs=k*np.sqrt(total*d*24.*.70)*np.exp(-.30*s2-.22*s3)
        for rad in (1.,1.6,2.5):
            a,b_k,c=z1*rad**2,z2*rad**2,zs*rad**2
            D=(a>=8.)&(n>=3);K=(b_k>=2.5)&(b_k*np.sqrt(m)>=5.)&(m>=2);T=(c>=5.)&(nt>=2)
            tight=(a>=8.)&(n>=3.)&(b_k*np.sqrt(m)>=5.)&(m>=1)&(c>=4.)&(nt>=1)
            yield dict(epic=r.epic,group=r.group,test=r.test,scenario=scenario,radius=rad,sectors=len(sectors),days=days,
                  geom_multiple=np.mean(nt>=2),high_count_conditional=np.mean(T),geometry_short=np.mean(ntwo>0),
                  K2_D=np.mean(D),K2_repeat=np.mean(D&K),TESS_D=np.mean(D&T),added=np.mean(D&~K&T),
                  either=np.mean(D&(K|T)),all_three=np.mean(D&K&T),one_return_each=np.mean(tight),
                  planet_prior_bonus=np.mean(D*~K*T*(r.r*.0046505/(r.mass*(p/365.256)**2)**(1./3.))))
def main():
    a=pd.read_csv(R/'audit'/'guarded.csv.gz',dtype={'train':str,'geom':str,'short':str}).query('clear')
    assert len(a)==109
    g=pd.DataFrame([b for r in a.itertuples()for b in predict(r)])
    emit(Q/'expected.csv',g)
    cols='K2_D K2_repeat TESS_D added either all_three one_return_each planet_prior_bonus'.split()
    z=g.groupby(['scenario','radius'])[cols].sum().reset_index()
    emit(Q/'summary.csv',z)
    print(z.round(3).to_string(index=False))
if __name__=='__main__':main()
