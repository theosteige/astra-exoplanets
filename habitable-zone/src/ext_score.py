"""Fixed-clock tests with the entire K2 ephemeris and deterministic phase controls.

Epoch zero for positive controls is taken directly from the NASA PS table.
Only K2-based ephemerides enter the science block. No fit to TESS timings.
"""
import numpy as np
import pandas as pd
from ext_tess_pixels import PRED,HERE,TIC,jobs,local,fields,OBS,save,json
from mixed_review import shape
from scipy.special import logsumexp
from dataclasses import dataclass
import sys
from functools import lru_cache
ROT=.44344162
SAMPLES=1024
OFFSETS={'all':PRED,'guard1':PRED.parent/'camera/guard1_posterior.csv','guard2':PRED.parent/'camera/guard2_posterior.csv'}
def scatter(x):
    return 1.4826022185*np.median(np.abs(x-np.median(x)))
@lru_cache(None)
def posterior(condition='all'):
    a=pd.read_csv(OFFSETS[condition])
    assert a.columns.tolist()==['epoch_bkjd','period_d','duration_d','ingress_fraction','depth_ppm']
    z=a.to_numpy().T
    z[0]-=2167.
    assert np.all(np.isfinite(z))and np.min(z[2:])>0 and np.max(z[3])<.5
    return z
def fixed(x):
    return np.array([x['btjd'],x['period'],x['duration_hours']/24.,.16,x['depth_ppm']])[:,None]
def predict(z,j):
    return z[0]+j*z[1]
def specific(z,j,dt,ex,tc):
    xi=(dt[None,:]+(tc-predict(z,j))[:,None])/z[2,:,None]
    return shape(xi,ex/z[2,:,None],z[3,:,None])*z[4,:,None]
class Clock:
    """Integrate intact draws once, then interpolate the mean at 12 s spacing."""
    def __init__(self,z):
        self.z=z
        self.epoch=np.median(z[0]);self.period=np.median(z[1])
        self.mean_duration=np.mean(z[2]);self.area=np.mean(z[2]*(1.-z[3])*z[4])
        self.half=max(.090,min(.158,self.mean_duration*1.31))
        self.width=max(.215,2.52*self.mean_duration)
    @lru_cache(None)
    def epoch_j(self,j):
        return float(np.median(predict(self.z,j)))
    @lru_cache(None)
    def evaluate(self,j,ex):
        # The same function and interpolation grid are used at all offsets.
        g=np.arange(-int(np.ceil(self.half*7200)),int(np.ceil(self.half*7200))+1)/7200.
        tc=self.epoch_j(j)
        if self.z.shape[1]>1:
            f=np.concatenate([specific(self.z,j,k,ex,tc).mean(axis=0)for k in np.array_split(g,12)])
        else:
            f=specific(self.z,j,g,ex,tc).ravel()
        return g,f
def scheme(clock,curves,delta=0.):
    p=clock.period;b=clock.epoch+delta
    for sec,c in curves.items():
        t=c['t']
        for j in range(int(np.ceil((t[0]-b-.12)/p)),int(np.floor((t[-1]-b+.12)/p))+1):
            tc=clock.epoch_j(j)+delta
            yield sec,c,j,tc
def baseline(c,tc,clock,stream='prf',order=3,local=True):
    t=c['t'];a,b=np.searchsorted(t,[tc-2.12,tc+2.12])
    x=t[a:b]-tc;ex=float(c['exp'][0])
    ok=(abs(x)>clock.half)&np.isfinite(c[stream][a:b])
    core=abs(x)<clock.width
    left=sum((x< -clock.half)&core);right=sum((x>clock.half)&core)
    if ok.sum()<70 or min(left,right)<3 or (abs(x)<.041).sum()<2:return
    wave=np.outer(x,2*np.pi*np.arange(1,order+1)/ROT)
    B=np.column_stack([np.ones_like(x),x,np.cos(wave),np.sin(wave)])
    y=(c[stream][a:b].astype('d')-1.)*1.e6
    mask=ok.copy()
    # Iterative symmetric clipping is restricted to the baseline.
    for rep in range(3):
        U=B[mask,:]
        if len(U)<55 or np.linalg.cond(U.T@U)>1.e6:return
        coef=np.linalg.solve(U.T@U,U.T@y[mask])
        res=y-B@coef
        if rep<2:
            scale=max(.5,scatter(res[mask]))
            mask=ok&(np.abs(res-np.median(res[mask]))<4.5*scale)
    delta=np.diff(res)[(np.diff(x)<1.45*ex)&mask[1:]&mask[:-1]]
    if len(delta)<26:return
    noise=max(.5,scatter(delta)/np.sqrt(2.),scatter(res[mask]))
    # A symmetric local affine projection removes any residual slow trend.
    # No event sample or shoulder is removed or replaced based on its value.
    r=res[core];dt=x[core]
    if local:
        trend=np.column_stack([np.ones(len(dt)),dt])
        Q=np.linalg.qr(trend,mode='reduced')[0]
    else:Q=np.empty((len(dt),0))
    return dt,r,ex,noise,Q,np.flatnonzero(core)+a
def trial(clock,curves,delta=0.,stream='prf',order=3,local=True,detail=False,points=None):
    events=[]
    draws=clock.z.shape[1]
    if detail:numer=np.zeros(draws);weight=np.zeros(draws)
    for sec,c,j,tc in scheme(clock,curves,delta):
        fit=baseline(c,tc,clock,stream,order,local)
        if fit is None:continue
        dt,r,ex,noise,Q,index=fit
        xp,mp=clock.evaluate(j,ex)
        model=np.interp(dt,xp,mp,left=0.,right=0.)
        coverage=float(model.sum()*ex/clock.area)
        if coverage<.55:continue
        s=model-Q@(Q.T@model)
        info=float((s@s)/noise**2)
        value=float(-(s@r)/noise**2)
        if not info>1.e-8:continue
        events.append(dict(sector=int(sec),cycle=int(j),btjd=float(tc),coverage=coverage,
                           count=int(sum(model>.05*mp.max())),noise=float(noise),value=value,information=info,
                           z=float(value/np.sqrt(info)),scale=value/info,scale_error=info**-.5))
        if detail:
            # One set of joint draws, no independent timing adjustment per visit.
            M=specific(clock.z,j,dt,ex,clock.epoch_j(j))
            M-=M@Q@Q.T
            numer-=M@r/noise**2
            weight+=np.einsum('ij,ij->i',M,M)/noise**2
        if points is not None:
            rr=r-Q@(Q.T@r)
            for i,w in enumerate(index):
                points.append(dict(sector=int(sec),cycle=int(j),cadence=int(c['cadence'][w]),btjd=float(c['t'][w]),
                           dt_minutes=dt[i]*1440.,exposure_s=ex*86400.,predicted_loss_ppm=model[i],projected_loss_ppm=s[i],
                           detrended_ppm=r[i],projected_flux_ppm=rr[i],sigma_ppm=noise,contribution=-s[i]*r[i]/noise**2))
    n=len(events)
    if not n:return dict(n=0,information=0.,events=[])
    m=sum(r['value']for r in events);w=sum(r['information']for r in events)
    z=m/w**.5;scale=m/w
    out=dict(n=n,positive=sum(r['value']>0 for r in events),information=w,z=z,expected_z=w**.5,
          scale=scale,error=w**-.5,depth=scale*float(np.mean(clock.z[4])),depth_error=float(np.mean(clock.z[4]))/np.sqrt(w),
          chi=sum((r['value']-scale*r['information'])**2/r['information']for r in events)/max(1,n-1),
          leave_out=min((m-r['value'])/np.sqrt(max(w-r['information'],1.e-20))for r in events) if n>1 else None,events=events)
    if detail:
        for sg,key in ((1,'predictive_ln_ratio'),(-1,'bright_ln_ratio')):
            out[key]=float(logsumexp(sg*numer-.5*weight)-np.log(len(numer)))
        out['expected_draw_snr']=np.quantile(np.sqrt(weight),[.16,.5,.84]).tolist()
    return out
def contrasts(clock,curves,base,n=SAMPLES):
    results=[];p=clock.period
    phases=np.arange(-n//2,n//2,dtype=float)*p/n
    selection=[('uniform',u)for u in phases if abs(u)>max(.20,2.*clock.mean_duration)]
    selection.extend(('rotation',i*ROT)for i in range(-int(.5*p/ROT),int(.5*p/ROT)+1)if i!=0)
    for kind,u in selection:
        z=trial(clock,curves,delta=u)
        comparable=(z['n']>=max(2,base['n']-1)and .48*base['information']<=z['information']<=1.72*base['information'])
        results.append(dict(kind=kind,dt=u,n=z['n'],z=z.get('z',np.nan),information=z['information'],comparable=comparable))
    df=pd.DataFrame(results)
    stats={}
    if base['n']:
        for kind in ['uniform','rotation']:
            usable=df.loc[(df.kind==kind)&df.comparable,'z'].to_numpy()
            if len(usable):
                z=base['z']
                stats[kind]=dict(n=len(usable),p=float((1+sum(usable>=z))/(len(usable)+1)),
                    mirrored_p=float((1+sum(usable<=-z))/(len(usable)+1)),bright_p=float((1+sum(usable<=z))/(len(usable)+1)),
                    center=float(np.median(usable)),spread=float(scatter(usable)),maximum=float(usable.max()),minimum=float(usable.min()))
    return stats,df
def load_control(k):
    vals={}
    assert k in OBS
    for r in jobs():
        if r['tic']!=k:continue
        assert r['role']=='control'
        with np.load(local(r).with_suffix('.npz'))as a:
            vals[r['sector']]={key:a[key]for key in ['prf','small','static','t','exp','cadence']}
    return vals
def testing(x,curves,clock,calibration=SAMPLES,points=None):
    primary=trial(clock,curves,detail=True,points=points)
    aux={'static':trial(clock,curves,stream='static'),'small':trial(clock,curves,stream='small'),
        'harmonic1':trial(clock,curves,order=1),'harmonic5':trial(clock,curves,order=5),'long_baseline':trial(clock,curves,local=False)}
    control,shifts=contrasts(clock,curves,primary,n=calibration)
    return dict(tic=x['tic'],label=x['label'],primary=primary,sensitivity=aux,controls=control),shifts
def bench():
    results=[]
    for x in fields():
        if x['role']!='control':continue
        curves=load_control(x['tic'])
        c=Clock(fixed(x))
        z,_=testing(x,curves,c,calibration=144)
        results.append(z)
        p=z['primary']
        print(x['label'],p['n'],p.get('positive'),np.round([p.get('z',0.),p.get('expected_z',0.),p.get('scale',0.),
            z['sensitivity']['static'].get('z',0.),z['sensitivity']['small'].get('z',0.)],2),z['controls'].get('uniform',{}),flush=True)
    save(HERE/'benchmarks.json',(json.dumps(results,allow_nan=False,indent=2)+'\n').encode())
if __name__=='__main__':bench()
