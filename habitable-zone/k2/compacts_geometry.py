"""Post-search power envelopes from existing score tables and nominal K2 date intervals only.

They are forecasts conditional on a real transit and Gaussian noise. They use
no sample dates, gaps, centroids, motion, quality or flux of any return visit.
The nearest template is diagnostic, not any future adjudication algorithm.
"""
import json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.signal import correlate
from scipy.special import ndtr,ndtri
from block19_catalog import emit
from imaged_power import bkjd
from search import CAD
F=Path('findings/compacts')
S=F/'context'
PLAN=json.loads(Path('design/fill/model.json').read_bytes())['k2_calendar']
TARGETS=(212596094,212790999)
def autocorr(T):
    # Uniformly average a cadence-integrated trapezoid over the unknown
    # sub-cadence phase, with 13.5% ingress and egress.
    dx=CAD/256.
    k=np.arange(-np.ceil((T+CAD)/dx),np.ceil((T+CAD)/dx)+1)*dx
    raw=np.clip((T/2.-np.abs(k))/(.135*T),0.,1.)
    model=np.convolve(raw,np.ones(256)/256.,mode='same')
    a=correlate(model,model,method='fft')[len(k)-1:]
    return np.arange(len(a))*dx,a/a[0]
def scope(q,test):
    loc=pd.read_csv(F/'events.csv.gz')
    p=loc[(loc.epic==q.epic)&(loc.sign==q.sign)&loc['rank'].eq(q.rank)&loc.stream.eq('protected')]
    e=np.maximum(.15,q.protected_depth*np.sqrt(p['info'].to_numpy()))
    u=np.hypot(max(.16*CAD,.028*q.duration),np.sqrt(.5*CAD*q.duration)/e)
    X=np.column_stack((np.ones(len(p)),p.cycle))
    cov=np.linalg.inv(X.T@(X/u[:,None]**2))
    l,h=map(bkjd,PLAN[str(int(test))])
    n=np.arange(int(np.floor((l-q.epoch)/q.period)),int(np.ceil((h-q.epoch)/q.period))+1)
    centers=q.epoch+n*q.period
    in_range=(centers>=l+1.+q.duration/2.)&(centers<=h-1.-q.duration/2.)
    A=np.column_stack((np.ones(len(n)),n))
    var=np.sum((A@cov)*A,axis=1)
    out=dict(epic=q.epic,sign=q.sign,rank=q.rank,period=q.period,epoch=q.epoch,duration=q.duration,
             depth=q.protected_depth,err=q.protected_error,n_D=q.protected_n,test=test,nominal_start=l,nominal_end=h,
             cov00=cov[0,0],cov01=cov[0,1],cov11=cov[1,1],pd_sigma=np.sqrt(cov[1,1]))
    prior=[dict(**out,cycle=i,center=t,sigma_d=np.sqrt(v),interior=bool(b))for i,t,v,b in zip(n,centers,var,in_range)]
    # Integrate over the extrapolated common shift and remaining correlated
    # period error. The first parameter is the offset at the central cycle.
    n=n[in_range]; mid=np.mean(n)
    m=np.array([[1.,mid],[0.,1.]])
    c=m@cov@m.T
    s=np.sqrt(c[0,0]);grad=c[0,1]/c[0,0];cond=np.sqrt(max(c[1,1]-c[0,1]*grad,0.))
    dt=min(CAD*.9,q.duration/3.)
    nt=int(np.ceil(3.5*s/dt));bins=2*nt+1
    grid=np.linspace(-5.,5.,12001)*s
    step=np.rint(grid/dt).clip(-nt,nt)*dt
    a0=np.exp(-.5*(grid/s)**2);a0/=sum(a0)
    h,w=np.polynomial.hermite.hermgauss(7)
    slope=grad*grid[None,:]+np.sqrt(2.)*cond*h[:,None]
    weights=w[:,None]*a0[None,:]/np.sqrt(np.pi)
    x,y=autocorr(q.duration)
    corr=np.stack([np.interp(np.abs(grid[None,:]-step[None,:]+(i-mid)*slope),x,y,right=0.)for i in n])
    rows=[]
    for count in sorted({len(n),len(n)-1}):
        if count<2:continue
        responses=[corr.mean(axis=0)] if count==len(n)else [np.delete(corr,k,axis=0).mean(axis=0)for k in range(len(n))]
        for depth_ratio,noise in ((1.,1.),(.70,1.),(1.,1.35),(.70,1.35)):
            power0=q.protected_z*np.sqrt(count/q.protected_n)*depth_ratio/noise
            for signs_groups in (2,4,60,478):
                z=float(-ndtri(.01/(signs_groups*bins)))
                probs=[np.sum(weights*ndtr(power0*a-z))for a in responses]
                rows.append(dict(**out,nominal_full=len(n),assumed_count=count,sigma_d=s,slope_cond_d=cond,
                  spacing_d=dt,bins=bins,groups_signs=signs_groups,depth_ratio=depth_ratio,noise_ratio=noise,
                  ideal_z=power0,threshold=z,mean_nearest_z=power0*np.mean([np.sum(weights*a)for a in responses]),
                  mean_cross=float(np.mean(probs)),low_cross=min(probs),high_cross=max(probs)))
    return rows,prior
def main():
    d=pd.read_csv(F/'tests.csv.gz')
    g=pd.read_csv('design/compacts/sample.csv').set_index('epic')
    rows=[];prior=[]
    for e in TARGETS:
        q=next(d[(d.epic==e)&d.sign.eq(1)&d['rank'].eq(1)].itertuples())
        p,t=scope(q,g.loc[e,'test']); rows.extend(p);prior.extend(t)
    a=pd.DataFrame(prior);v=pd.DataFrame(rows)
    emit(S/'power.csv',v);emit(S/'nominal.csv',a)
    print(a[['epic','cycle','center','sigma_d','interior']].round(5).to_string(index=False))
    print(v[v.groups_signs.eq(60)][['epic','assumed_count','sigma_d','bins','depth_ratio','noise_ratio','ideal_z','threshold','mean_cross']].round(4).to_string(index=False))
if __name__=='__main__':main()
