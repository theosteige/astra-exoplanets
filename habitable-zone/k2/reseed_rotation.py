"""Post-selection activity and power diagnostics on spent visits only."""
from pathlib import Path
from types import SimpleNamespace as NS
import sys,math,json
import numpy as np
import pandas as pd
from scipy.stats import norm
from scipy.special import logsumexp
from astropy.timeseries import LombScargle
from reseed_contrast import old,PRIOR,authorize,inputs,FOLD,sha,persist
from fold_aperture import protected
from fold_rotation import remove
from fold_stability import angles,assess,phase_twin
from joint import shape,win,CAD
from search import mad,phase

ELIGIBLE=(211642289,211757404,211886612)
SPAN=(3261.,3338.)  # Rough calendar bounds, no C16 products.


def candidates(e):
    assert e in ELIGIBLE
    leaders=pd.read_csv(FOLD/'leaders.csv')
    cases=[dict(epic=e,source='reseed',sign=v.sign,p=v.period,d=v.duration,first=v.first)
           for v in leaders[(leaders.epic==e)&(leaders.events=='many')].itertuples()]
    assert len(cases)==2 and {v['sign']for v in cases}=={1,-1}
    if e==211642289:
        prior=pd.read_csv('findings/coherent/leaders.csv')
        w=prior[(prior.epic==e)&(prior.sign==1)].iloc[0]
        cases.append(dict(epic=e,source='coherent',sign=1,p=w.p,d=w.d,first=w['first']))
    return cases


def preparation(e,visits,trials,stat):
    out={}
    for mode,series in visits.items():
        for c,(t,y,sig)in series.items():
            assert c in (5,18)
            use=protected(t,trials)
            assert sum(use)>900
            steady,drift,k=remove(t,y,use)
            # Also estimate modulation without first fitting a five-day spline.
            scale=max(sig,mad(y[use]))
            h=np.clip(y[use]-np.median(y[use]),-4.5*scale,4.5*scale)
            f,p=LombScargle(t[use],h).autopower(minimum_frequency=1./55.,maximum_frequency=5.,
                         samples_per_peak=20,method='fast')
            I=np.argmax(p)
            stat.append(dict(epic=e,campaign=c,mode=mode,whole_period=1./f[I],whole_power=p[I],
                            bright5=sum(drift>5*sig),dim5=sum(drift<-5*sig),N=len(t),**k))
            out.setdefault(mode,{})[c]=(t,y,sig,None)
            out.setdefault(mode+'_rotation',{})[c]=(t,drift,sig,None)
            if mode=='FCOR':
                v,q=phase_twin(t,drift,use,k['short_period'])
                out.setdefault(mode+'_twin',{})[c]=(t,v,sig,q)
    return out


def windows(v,data):
    p,d,e=v['p'],v['d'],v['first']
    frames=[]
    for c,(t,y,sig,q)in data.items():
        for idx in range(math.ceil((t[0]-e)*2/p),math.floor((t[-1]-e)*2/p)+1):
            j=.5*idx;tc=e+j*p
            if sum(abs(t-tc)<.76*d)<2:continue
            w=win(t,y*v['sign'],sig,tc,d,1,3.65)
            if not w:continue
            w.c=c;w.j=j;w.tc=tc
            w.rot_eff=float(np.median(q[abs(t-tc)<.7*d]))if q is not None else np.nan
            frames.append(w)
    return frames


def forecast_proxy(v,draws,rows,host):
    # This proxy assumes usable coverage in all predicted windows. It copies
    # discovery-window errors, without counting any same-photon streams twice.
    epoch,p,d,g,depth=np.median(draws,axis=0)
    nlo=math.ceil((SPAN[0]-epoch)*2/p)
    nhi=math.floor((SPAN[1]-epoch)*2/p)
    count=sum(j%2==0 for j in range(nlo,nhi+1));half=nhi-nlo+1-count
    use=[m for m in rows if not m['extra']and m['support']>.45]
    if not use:return {}
    noise=np.median([m['err']for m in use])
    sn=draws[:,4]/noise*np.sqrt(count)
    radius=host.r*109.076*np.sqrt(draws[:,4]/1.e6)
    ratio=24.*draws[:,2]/(host.dur_h*(draws[:,1]/host.prg)**(1./3.))
    return dict(count=count,half_count=half,proxy_err=noise,proxy_z=np.median(sn),
                fixed_phase_power=np.mean(norm.cdf(sn-norm.isf(.003/5.))),
                ratio=np.median(ratio),radius=np.median(radius),draw_radius16=np.mean(radius<=1.6),
                draw_radius25=np.mean(radius<=2.5))


def run(seal):
    stars=authorize(seal);old.authorize(PRIOR)
    scan=json.loads((FOLD/'scan.json').read_bytes())
    assert scan['lock']==seal and sha((FOLD/'leaders.csv').read_bytes())==scan['files']['leaders.csv']
    receipts=[];stat=[];measures=[];events=[];params=[]
    for e in ELIGIBLE:
        trials=candidates(e)
        series=preparation(e,inputs(e,receipts),trials,stat)
        for v in trials:
            grid={k:windows(v,raw)for k,raw in series.items()}
            ref,ess=angles(v,grid['FCOR'],15,1024)
            for k,frames in grid.items():
                tag=dict(**v,mode=k)
                stats,rows=assess(frames,ref)
                events.extend(dict(**tag,**m)for m in rows)
                measures.append(dict(**tag,**stats,**forecast_proxy(v,ref,rows,stars[e])))
                if sum(w.j%1==0 for w in frames)<3:continue
                draws,n=(ref,ess)if k=='FCOR'else angles(v,frames,14,1024)
                for key,y in zip(('epoch','period','duration','ingress','depth'),draws.T):
                    q=np.quantile(y,[.16,.5,.84])
                    params.append(dict(**tag,parameter=key,ess=n,q16=q[0],median=q[1],q84=q[2]))
    assert len(receipts)==18 and len(stat)==18
    persist('periods.csv',stat)
    persist('rotation.csv',measures)
    persist('rotation_events.csv.gz',events)
    persist('rotation_parameters.csv',params)
    print(len(measures),'signed tests',len(events),'windows',flush=True)


if __name__=='__main__':run(sys.argv[1])
