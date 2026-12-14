"""Conditional timing and optimistic power, using C12 and static calendars only."""
from datetime import date
from pathlib import Path
import gzip
import numpy as np
import pandas as pd
from scipy.special import logsumexp,log_ndtr
from scipy.stats import qmc,truncnorm
from recurrence_prior import frame,LABELS
from sparse_event_kernel import geometry
from tail19_aliases import allow,SEAL,regular,inputs,pin,FOLD,OUT
from tail19_data import DEST
from joint import CAD,shape

CASES=(246296954,245953583)
ROOT=FOLD/'power'
C19=(3536.51806924,3543.77302294)
TESS={42:('2021-08-20','2021-09-16'),70:('2023-09-20','2023-10-15'),92:('2025-05-07','2025-06-03')}
MODES={'FCOR':(1,1024),'quadratic':(2,512),'SFF':(1,512)}


def save(name,rows):
    b=pd.DataFrame(rows).to_csv(index=False,lineterminator='\n',float_format='%.14g').encode()
    p=ROOT/(name+'.csv')
    if name.startswith('draws_'):p=p.with_suffix('.csv.gz');b=gzip.compress(b,mtime=0,compresslevel=6)
    pin(p,b)


def inference(r,v,seq,mode):
    degree,n=MODES[mode]
    _,t,y,s=seq[:4]
    seed=r.epic+list(MODES).index(mode)
    grid=qmc.Sobol(5,scramble=True,seed=seed).random_base2(16)
    d=v.d;ep=v['first'];j=int(v.cycles)
    left=(grid[:,0]-.5)*1.12*d;right=(grid[:,1]-.5)*1.12*d
    epoch=ep+left;period=v.p+(right-left)/j
    h=.035+.315*grid[:,2];width=d*.57*(1.60/.57)**grid[:,3]
    den=np.full(len(epoch),1./4500.**2);num=np.zeros(len(epoch))
    logs=[]
    for col in range(j+1):
        tc=ep+v.p*col
        fr=frame(t,y,s,tc,d,degree)
        if fr is None:raise RuntimeError('Unsupported discovery baseline '+str((r.epic,mode,col)))
        x,K,ky,white,red=fr
        dt=(1.-col/j)*left+(col/j)*right
        z=shape(x[None,:]-dt[:,None],width[:,None],h[:,None])
        den+=np.einsum('ij,ij->i',z,z@K)
        num-=z@ky
        logs.append(dict(epic=r.epic,mode=mode,cycle=col,tc=tc,white=white,red=red,n=len(x)))
    sig=den**(-.5);score=sig*num
    depth=truncnorm.ppf(grid[:,4],-score,np.inf,loc=num/den,scale=sig)
    ratio,geo=geometry(period,width,r,depth)
    prior=np.log(geo)-(8./3.)*np.log(period/v.p)
    ll=.5*score**2+log_ndtr(score)+np.log(2.*sig/4500.)
    w=np.exp(ll+prior-logsumexp(ll+prior))
    stat=dict(epic=r.epic,mode=mode,ess=1./(w@w),conditional_ln=logsumexp(ll+prior)-logsumexp(prior))
    rng=np.random.default_rng(seed)
    chosen=np.searchsorted(np.cumsum(w),(np.arange(n)+rng.uniform())/n)
    draws=np.column_stack([epoch,period,width,h,depth])[chosen]
    return draws,stat,logs


def forecast(x,mid):
    e,p=x[:,0],x[:,1]
    n=round((mid-np.median(e))/np.median(p))
    return n,e+n*p


def calendar(e,x,tm,foot):
    times=np.arange(355)*CAD+C19[0]+.5*CAD
    n,pred=forecast(x,np.mean(C19))
    y=shape(times[None,:]-pred[:,None],x[:,2,None],x[:,3,None])*x[:,4,None]
    in19=(pred>C19[0])&(pred<C19[1])
    q=np.quantile(pred,[.025,.5,.975])
    logs=[dict(epic=e,archive='C19',cycle=n,available=in19.mean(),low=q[0],mid=q[1],high=q[2],sd=pred.std())]
    tess_snr2=np.zeros(len(x))
    for sector in foot:
        a,b=[(date.fromisoformat(text)-date(2009,1,1)).days-.5 for text in TESS[sector]]
        b+=1.
        n,pred=forecast(x,(a+b)/2.)
        obs=np.zeros(len(x),int)
        # Include adjacent opportunities when a period approaches one sector.
        for j in (-1,0,1):
            epochs=pred+j*x[:,1]
            obs+=(epochs>=a)&(epochs<=b)
        rate=10.**((20.44-tm)/2.5)
        ideal=1.e-6*x[:,4]*np.sqrt(rate*x[:,2]*86400.*(1.-4.*x[:,3]/3.))
        tess_snr2+=ideal**2*obs
        q=np.quantile(pred,[.025,.5,.975])
        logs.append(dict(epic=e,archive='S'+str(sector),cycle=n,available=(obs>0).mean(),
                         low=q[0],mid=q[1],high=q[2],sd=pred.std(),ideal_z_median=np.median(ideal*np.sqrt(obs))))
    logs.append(dict(epic=e,archive='all_TESS',available=(tess_snr2>0).mean(),ideal_z_median=np.median(np.sqrt(tess_snr2)),
                     ideal_z_above3=(tess_snr2>9.).mean(),ideal_z_above5=(tess_snr2>25.).mean()))
    return y,logs


def power(y,sigma,e):
    # Known baseline, independent Gaussian noise and the full nominal cadence window.
    # This is a planning scenario. Both archives remain sealed.
    rng=np.random.default_rng(e+4370033)
    n=8192
    noise=rng.standard_normal((2*n,y.shape[1]))
    injected=y[rng.integers(len(y),size=n)]
    for factor in (.8,1.,1.5,2.):
        sig=factor*sigma
        signals=y/sig
        unit=np.sum(signals**2,axis=1)**.5
        raw=noise.copy();raw[n:]+=injected/sig
        norms=-.5*unit**2
        score=[]
        for offset in range(0,2*n,512):
            projections=raw[offset:offset+512]@signals.T
            score.append(logsumexp(projections+norms,axis=1)-np.log(len(y)))
        stat=np.concatenate(score)
        cut=np.quantile(stat[:n],.995)
        yield dict(epic=e,n=n,sigma=sig,factor=factor,z_median=np.median(unit),z_above3=(unit>3.).mean(),
                   z_above5=(unit>5.).mean(),q995=cut,detection=(stat[n:]>cut).mean(),ln100=(stat[n:]>np.log(100.)).mean(),
                   ln100_null=(stat[:n]>np.log(100.)).mean(),noise_median=np.median(stat[:n]),true_median=np.median(stat[n:]))


def run():
    cases=allow(SEAL)
    z=pd.read_csv(OUT/'leaders.csv')
    m=pd.read_csv(DEST/'sample.csv')
    foot=pd.read_csv('design/host_inventory/footprints.csv.gz')
    stats=[];events=[];summ=[];times=[];power_rows=[]
    for e in CASES:
        star=cases[e][0];assert star.train==(12,)
        v=z[(z.epic==e)&(z.sign==1)].iloc[0]
        _,a,b,_=inputs(e,12)
        (_,a,b),_=regular(star,a,b)
        sets=[]
        for mode in MODES:
            draws,stat,log=inference(star,v,b[0]if mode=='SFF'else a[0],mode)
            stats.append(stat);events.extend(log)
            sets.append(pd.DataFrame(draws,columns=LABELS).assign(source=mode))
        total=pd.concat(sets,ignore_index=True)
        x=total[LABELS].to_numpy();assert x.shape==(2048,5)
        save('draws_'+str(e),total)
        y,logs=calendar(e,x,m[m.epic==e].Tmag.item(),list(foot[foot.epic==e].sector))
        times.extend(logs)
        for k,col in zip(LABELS,x.T):
            q=np.quantile(col,[.025,.5,.975])
            summ.append(dict(epic=e,key=k,low=q[0],median=q[1],high=q[2],sd=col.std()))
        power_rows.extend(power(y,a[0][3],e))
    for name,rows in [('fits',stats),('discovery_windows',events),('parameters',summ),('schedule',times),('power',power_rows)]:
        save(name,rows)
        if name!='discovery_windows':print(pd.DataFrame(rows).round(5).to_string(index=False),flush=True)


if __name__=='__main__':run()
