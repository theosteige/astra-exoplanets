"""Forward integrations of HIP 8152 transit timings, independently checked with IAS15.
Original TESS times are BTJD. Elements are osculating astrocentric coordinates at START.
No separate mass detection is assumed from this diagnostic.
"""
import numpy as np,pandas as pd
from pathlib import Path
from scipy.special import logsumexp,softmax
from scipy.optimize import brentq
import ttvfast, rebound,sys,time
from hip_timing import BASE,get,OUT
from functools import lru_cache
import json
DEST=OUT/'dynamics'
DEST.mkdir(exist_ok=True)
G=0.00029591220828559104
Mearth=3.00348962e-6
Rsun=.00465046726
START=1375.
END=5555.
PHOT_END=4338.
ORDER=['short','b','c','long']
NOMASS=dict(short=2.2,b=7.1,c=9.,long=7.9)
MERR=dict(short=1.0,b=1.25,c=1.55,long=2.15)
def linear(k,n):
    return BASE[k][0]+BASE[k][1]*n
@lru_cache(None)
def obs(k):
    d,z=get(k)
    return d,z
@lru_cache(None)
def project(k):
    d,_=obs(k)
    n=d.cycle.to_numpy()
    W=1./np.maximum(d.sigma.to_numpy(),2.5)**2
    n0=round((START-BASE[k][0])/BASE[k][1])
    X=np.column_stack([np.ones(len(n)),n-n0])
    U=np.linalg.solve((X.T*W)@X,X.T*W)
    return n0,n,X,U
def mf_at(f,e):
    E=2.*np.arctan2(np.sqrt(1.-e)*np.sin(.5*f),np.sqrt(1.+e)*np.cos(.5*f))
    return E-e*np.sin(E)
def params(keys,masses,ev,offsets,ms=.838,rs=.958):
    planets=[];s=ms
    for i,k in enumerate(keys):
        n0=project(k)[0]
        e0,p0,_,b,_=BASE[k]
        t0=e0+p0*n0+offsets[i,0]
        p=p0+offsets[i,1]
        h,j=ev[i];e=np.hypot(h,j);w=np.arctan2(j,h)
        m=masses[i]*Mearth;s=ms+m
        ar=np.cbrt(G*s*(p/(2.*np.pi))**2)/(rs*Rsun)
        inc=np.arccos(b/ar*(1.+j)/(1.-e*e))
        M=mf_at(.5*np.pi-w,e)+2.*np.pi*(START-t0)/p
        planets.append(ttvfast.models.Planet(m,p,e,np.rad2deg(inc),0.,np.rad2deg(w),np.rad2deg(M)%360.))
    return planets
def integrate(planets,ms,dt=.23,end=END,rv=None):
    vals=ttvfast.models.planets_to_params(ms,planets,G)
    tr,vr=ttvfast._ttvfast_fn(vals,dt,START,end,len(planets),1,len(rv) if rv is not None else 0,rv)
    tr=np.asarray(tr,dtype=float)
    return tr[:,tr[2]>0.],None if vr is None else np.asarray(vr)*149597870700./86400.
def predict(keys,masses,ev,ms=.838,rs=.958,dt=.23,end=END,rv=None,nit=5):
    # Find osculating periods whose average timing slopes in the observing windows
    # reproduce the fitted transit ephemerides. Refitting the epoch and period is
    # necessary before assessing departures from a linear timing model.
    eps=np.zeros((len(keys),2));pout={}
    for n in range(nit):
        planets=params(keys,masses,ev,eps,ms,rs)
        tr,vr=integrate(planets,ms,dt,end,rv)
        corrections=[];error=0.
        for i,k in enumerate(keys):
            n0,need,X,U=project(k)
            t=tr[2,tr[0]==i]
            e0,p0=BASE[k][:2]
            step=np.rint((t-e0)/p0).astype(int)
            if not len(step) or not (np.diff(step)==1).all() or need.min()<step.min() or need.max()>step.max():return None
            ids=need-step[0]
            r=t-(e0+step*p0)
            u=U@r[ids]
            corrections.append(u)
            error=max(error,np.max(abs(X@u))*1440.)
            # Exact final projection protects the comparison from changes in linear ephemeris.
            v=r-u[0]-u[1]*(step-n0)
            pout[k]=dict(cycle=step,dt=v*1440.,dtobs=v[ids]*1440.,tnum=t)
        if error<.008:break
        if n<nit-1:eps-=np.array(corrections)
    return dict(keys=keys,planets=planets,out=pout,rv=vr,shift=eps,error=error,nit=n+1,Ms=ms,Rs=rs)
def sim(model):
    s=rebound.Simulation()
    s.units=('day','AU','Msun')
    assert abs(s.G-G)<1.e-14
    s.add(m=model['Ms'])
    for x in model['planets']:
        s.add(primary=s.particles[0],m=x.mass,P=x.period,e=x.eccentricity,inc=np.radians(x.inclination),Omega=np.radians(x.longnode),omega=np.radians(x.argument),M=np.radians(x.mean_anomaly))
    s.move_to_com();s.t=START
    return s
def verify(model,rv,dt=.23):
    s=sim(model);s.integrator='ias15'
    todo=[]
    for i,k in enumerate(model['keys']):
        q=model['out'][k]
        for n,t in zip(q['cycle'],q['tnum']):
            if n in project(k)[1] or (k=='long' and n in [2,12,23]):todo.append((t,i+1,k,n))
    for j,t in enumerate(rv):todo.append((t,0,'star',j))
    rows=[]
    for t,j,k,n in sorted(todo):
        if j==0:
            s.integrate(t)
            # Positive radial velocity = receding. Observer toward positive z.
            r=-s.particles[0].vz*149597870700./86400.
            v=model['rv'][n]
            rows.append(dict(label=k,cycle=n,t_ref=t,rv_ref=v,rv_ias15=r,delta_ms=v-r))
            continue
        def projected_deriv(t1):
            s.integrate(t1)
            p=s.particles[j]-s.particles[0]
            assert p.z>0.
            return p.x*p.vx+p.y*p.vy
        exact=brentq(projected_deriv,t-.03,t+.03,xtol=1.e-10)
        rows.append(dict(label=k,cycle=n,t_ref=t,t_ias15=exact,delta_sec=(t-exact)*86400.))
    a=pd.DataFrame(rows)
    return a
def nominal():
    rows=[];allv=[];collect=[]
    for branch,keys in [('base',['b','c']),('inner',['short','b','c']),('outer',['b','c','long']),('both',ORDER),('testecc',ORDER)]:
        rv=list(np.linspace(1690.,2950.,11))
        ev=np.zeros((len(keys),2)) if branch!='testecc' else np.array([[.04,.02],[.02,-.04],[-.01,.036],[.008,-.037]])
        mu=np.array([NOMASS[k] for k in keys])
        tic=time.time();s=predict(keys,mu,ev,rv=rv)
        print(branch,round(time.time()-tic,4),'s. iter',s['nit'],'remaining error minutes',round(s['error'],5))
        ver=verify(s,rv);ver['model']=branch;allv.append(ver)
        print('vs IAS15 max sec',round(ver.delta_sec.abs().max(),4),'max m/s',round(ver.delta_ms.abs().max(),5))
        for k in keys:
            a=s['out'][k]
            ts=pd.DataFrame(dict(branch=branch,label=k,cycle=a['cycle'],time=linear(k,a['cycle'])+a['dt']/1440.,oc=a['dt']))
            collect.append(ts)
            d=obs(k)[0].copy()
            d['pred']=a['dtobs'];d['branch']=branch
            rows.append(d[['sec','cycle','label','dt','sigma','pred','branch']])
            print(k,'obs-range (min)',np.round([a['dtobs'].min(),a['dtobs'].max()],2),'all',np.round([a['dt'].min(),a['dt'].max()],2))
    pd.concat(allv).to_csv(DEST/'nbody_integrator_check.csv',index=False)
    pd.concat(collect).to_csv(DEST/'nbody_linearized.csv',index=False)
    pd.concat(rows).to_csv(DEST/'nbody_observed.csv',index=False)
if __name__=='__main__':nominal()
