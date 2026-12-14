"""Diagnostics on discovery points only. Compare repeated events with nearby
rotation cycles and with a harmonic model fitted without the predicted events.

An unusually similar ratio of periods alone is not grounds to veto a transit.
Each depth uses fixed trapezoids at the fitted cadence. A local constant and
linear trend are removed from both template and data. Test the fit also with
both signs of pixel-equivalent fractional injections into the same time series.
"""
from revisit_data import HERE,load
from astropy.timeseries import LombScargle
import numpy as np
import pandas as pd
import json,sys
from pathlib import Path

def waveform(x,d,ing):
    return np.clip((.5-np.abs(x)/d)/ing,0.,1.)

def short_period(y,t,mask):
    # Search 1.2 hours through 5 d on out-of-dip point measurements in each sector.
    q=abs(y-np.median(y))<6*np.median(abs(y-np.median(y)))
    q&=mask
    ls=LombScargle(t[q],y[q])
    f,p=ls.autopower(minimum_frequency=.2,maximum_frequency=20.,samples_per_peak=15)
    a=p.argmax();fr=f[a]
    sub=fr+np.linspace(-.003,.003,101)
    sub=sub[sub>0]
    return 1/sub[ls.power(sub).argmax()],p[a]

def local(t,y,ct,d,ing):
    x=t-ct
    q=abs(x)<3.5*d
    u=x[q]/d
    if (u<-.6).sum()<5 or (u>.6).sum()<5 or (abs(u)<.45).sum()<3:return np.nan,np.nan
    h=waveform(x[q],d,ing)
    y=y[q]
    outer=abs(u)>.62
    # Reject only far outlying baseline samples.
    s=max(1.,1.4826*np.median(abs(y[outer]-np.median(y[outer]))))
    keep=~outer|(abs(y-np.median(y[outer]))<5*s)
    B=np.column_stack([np.ones(len(u)),u])[keep]
    h=h[keep]-B@np.linalg.lstsq(B,h[keep],rcond=None)[0]
    return -y[keep]@h/(h@h),s/np.sqrt(h@h)

def rmodel(t,y,ct,per,sel,h,span):
    # Oscillation with slowly changing amplitude. No candidate times enter the fit.
    xx=(t-ct)/span
    z=(t-ct)*2*np.pi/per
    b=[np.ones(len(t)),xx]
    for m in range(1,h+1):
        for w in [np.cos(m*z),np.sin(m*z)]:b.extend([w,w*xx])
    B=np.column_stack(b)
    good=sel&(abs(xx)<=1.)
    for _ in range(3):
        c=np.linalg.lstsq(B[good],y[good],rcond=None)[0]
        e=y-B@c
        sig=max(1.,1.4826*np.median(abs(e[good]-np.median(e[good]))))
        good &= abs(e)<5*sig
    return B@c

def audit(tic):
    a,=(HERE/'native'/str(tic)).glob('1_*/primary.json')
    j=json.loads(a.read_text())['metrics']
    P=j['period']; b=j['btjd']; d=j['hours']/24.;ing=j['ingress']
    ev=[];gen=[];twins=[]
    for m,t,p,s,e in load(tic):
        sec=m['SECTOR']
        phase=(t-b+P/2)%P-P/2
        sel=abs(phase)>1.15*d
        per,power=short_period(p,t,sel)
        gen.append(dict(tic=tic,sector=sec,period=P,fast_period=per,fractional_power=power,ratio=P/per))
        for z,f in [('pdc',p),('sap',s)]:
            y=(f/np.median(f)-1)*1.e6
            for n in range(int(np.ceil((min(t)-b)/P)),int(np.floor((max(t)-b)/P))+1):
                ct=b+n*P
                if (abs(t-ct)<d*.45).sum()<3:continue
                w=waveform(t-ct,d,ing)
                for model,h,span in [('raw',0,0.),('one',1,4.),('three',3,5.),('six',6,7.)]:
                    corr=rmodel(t,y,ct,per,sel,h,span)if h else np.zeros_like(y)
                    # Injected pulse, positive or negative, is identically zero on every fit sample.
                    assert not np.any(w[sel])
                    dep,err=local(t,y-corr,ct,d,ing)
                    lift=local(t,y-corr+w*j['dep'],ct,d,ing)[0]
                    fall=local(t,y-corr-w*j['dep'],ct,d,ing)[0]
                    ev.append(dict(tic=tic,sector=sec,cycle=n,series=z,model=model,tc=ct,
                      depth_ppm=dep,formal=err,inject_gain=(fall-lift)/(2*j['dep'])))
                for k in range(-10,11):
                    if k==0:continue
                    near=ct+k*per
                    if abs((near-b+P/2)%P-P/2)<4*d or abs(near-ct)<5*d:continue
                    dep,err=local(t,y,near,d,ing)
                    if not np.isfinite(dep):continue
                    twins.append(dict(tic=tic,sector=sec,cycle=n,series=z,skip=k,tc=near,raw_depth=dep,formal=err))
    dest=HERE/'modulation'/str(tic)
    dest.mkdir(exist_ok=True,parents=True)
    for name,tab in zip(['recurrent','cycles','neighbors'],[gen,ev,twins]):
        data=pd.DataFrame(tab)
        f=dest/(name+'.csv');buf=data.to_csv(index=False,float_format='%.10g').encode()
        if f.exists():assert f.read_bytes()==buf
        else:f.write_bytes(buf)
    df=pd.DataFrame(ev)
    print(tic,'fast',np.round([np.median([g[k] for g in gen])for k in ['fast_period','fractional_power','ratio']],5),
          'mean equal-event depth',df.query('series=="pdc"').groupby('model').depth_ppm.mean().round(1).to_dict(),flush=True)
if __name__=='__main__':
    for k in sys.argv[1:]:audit(int(k))

