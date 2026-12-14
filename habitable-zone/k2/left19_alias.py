"""C12-only. Fixed epoch. Test harmonics without using the orbit scored in training."""
import sys,json
from pathlib import Path
import numpy as np,pandas as pd
from scipy.ndimage import median_filter
from scipy.optimize import minimize_scalar
from astropy.timeseries import LombScargle
from types import SimpleNamespace as NS
import left19_stress as s
from left19_counts import OUT,sha
from search import mad,phase,CAD
from imaged_kernel import template
from block19_catalog import emit,pin
from serendip_search import stats
E=246404954
BASE='93d1108c9cd9eae6a1b023a9e39017dafa8ab10c3871a348976e5401a6d9b388'
LOCK=OUT/'alias_seal.json'

def seal():
    assert sha(s.receipt())==BASE and (OUT/s.FILENAME).read_bytes()==s.receipt()
    files=['left19_alias.py',str(OUT/s.FILENAME),*[str(OUT/(a+'.csv.gz'))for a in ('variant','event','peer','injected','rotation','shift')]]
    return (json.dumps({p:sha(Path(p).read_bytes())for p in files},indent=2)+'\n').encode()

def peak(t,y,p,n):
    # Maximize the one-harmonic fit within 4% of each proposed clock.
    f=n/p;ls=LombScargle(t,y)
    ff=np.linspace(.96*f,1.04*f,201)
    z=ls.power(ff,method='cython')
    j=np.argmax(z);r=(ff[max(0,j-1)],ff[min(len(ff)-1,j+1)])
    fit=minimize_scalar(lambda x:-float(ls.power(float(x))),method='bounded',bounds=r,options={'xatol':1.e-9})
    freq=fit.x
    return dict(frequency=freq,period=1./freq,peak_power=-fit.fun,fixed_power=float(ls.power(f)),drift=(freq-f)*np.ptp(t),days_drift=(freq/f-1.)*np.ptp(t))

def fit(t,y,use,tc,freq,H):
    # Fit 1–4 harmonics by robust local linear regression. Train only on *other*
    # whole planetary cycles. Gaussian temporal kernel is fixed before evaluation.
    x=(t-tc)/12.;a=2.*np.pi*freq*(t-tc)
    X=np.column_stack([np.ones(len(t)),x]+[g(a*j)for j in range(1,H+1)for g in(np.sin,np.cos)])
    X=X[use];y=y[use];w=np.exp(-.5*x[use]**2)
    w0=w.copy()
    for _ in range(5):
        c=np.linalg.lstsq(X.T@(w[:,None]*X),X.T@(w*y),rcond=1.e-12)[0]
        residual=y-X@c
        w=w0/np.sqrt(1.+(residual/max(50.,1.8*mad(residual)))**4)
    return c[2:]

def apply(t,tc,freq,c):
    a=2.*np.pi*freq*(t-tc)
    return np.column_stack([g(a*j)for j in range(1,len(c)//2+1)for g in(np.sin,np.cos)])@c

def split(t,y,x,product):
    p=x.period;e=x.epoch;d=x.duration
    cycle=np.rint((t-e)/p).astype(int)
    # High-pass train vectors only at a complete outer-cycle granularity.
    # No filter draws on the held-out orbit, even at block edges.
    new=np.empty_like(y)
    for j in np.unique(cycle):
        k=cycle==j;new[k]=y[k]-np.median(y[k])
    base=abs(phase(t,p,e))>d+.50*CAD
    pred={key:np.empty_like(y)for key in ('five','five_free','ten','ten_free','ten_fixed','twenty')}
    info=[]
    for j in np.unique(cycle):
        test=cycle==j;train=(~test)&base
        noise=max(10.,mad(new[train]))
        train&=abs(new)<5.*noise
        tc=e+j*p
        aliases={}
        for n in (5,10):
            b=peak(t[train],new[train],p,n)
            aliases[n]=b['frequency']
            info.append(dict(product=product,omit=j,N=int(test.sum()),train=int(train.sum()),multiple=n,**b))
        for key,f,H in [('five',aliases[10]/2.,4),('five_free',aliases[5],4),
                        ('ten',aliases[10],2),('ten_free',aliases[10],4),
                        ('ten_fixed',10./p,4),('twenty',aliases[10]*2.,2)]:
            c=fit(t,new,train,tc,f,H)
            pred[key][test]=apply(t[test],tc,f,c)
    return info,pred

def do():
    g,v=s.samples()
    s.RADIUS=dict(zip(g.epic,g.r))
    x=next(v[v.epic.eq(E)&v.sign.eq(1)&v.best].itertuples())
    assert x.trial==9
    lc=s.ld(E)
    inputs={'FCOR':lc.fc,'pointing':lc.u}
    for key,(t,y) in [('PDC',lc.z.pdc),('SFF',lc.z.ss)]:
        inputs[key]=NS(t=t,y=y,sig=s.scale(t,y))
    import collections
    out=collections.defaultdict(list)
    for prod,a in inputs.items():
        t,y=a.t,a.y
        info,pred=split(t,y,x,prod)
        out['alias_freq'].extend(info)
        for mode,remove in [('raw',np.zeros(len(t))),*list(pred.items())]:
            r=y-remove
            ser=NS(t=t,y=r,sig=s.scale(t,r))
            if mode in ('raw','five','ten','ten_free'):
                out['alias_series'].extend(dict(product=prod,mode=mode,t=ti,input_ppm=fi,model_ppm=mi,residual_ppm=ui)for ti,fi,mi,ui in zip(t,y,remove,r))
            for n in range(10):
                ep=x.epoch+x.period*n/10.
                tag=dict(product=prod,mode=mode,residue=n,noise=ser.sig)
                q=[s.mark(a,lc,x)for a in s.fixed(ser,x,1,epoch=ep)]
                out['alias_event'].extend(dict(**tag,**e)for e in q)
                for side in ('all','trim','tail','reset','drop2'):
                    if side=='drop2':a0=sorted(q,key=lambda v:-v['z'])[2:]
                    elif side=='all':a0=q
                    else:a0=[v for v in q if not v[side]]
                    out['alias_effect'].append(dict(**tag,case=side,**stats(a0)))
            if mode in ('raw','five','ten'):
                for sign in (-1,1):
                    for q in s.shifted(NS(fc=ser,u=None),x._replace(sign=sign)):
                        q.pop('mode')
                        out['alias_shift'].append(dict(product=prod,mode=mode,**q))
        # Matched recovery in the same sampled phase. Freeze the star's observed
        # comparison fit. These check signal loss in the residual estimator only.
        for sign in (-1,1):
            for f in (.1,.3,.5,.7,.9):
                ep=x.epoch+f*x.period
                h=template(t,x.period,ep,x.duration,CAD)
                for mode in ('five','ten'):
                    z=y-pred[mode]
                    b=NS(t=t,y=z,sig=s.scale(t,z))
                    d0=stats(s.fixed(b,x,sign,epoch=ep))
                    sim=NS(t=t,y=z-sign*x.depth*h,sig=b.sig)
                    d1=stats(s.fixed(sim,x,sign,epoch=ep))
                    out['alias_inject'].append(dict(product=prod,sign=sign,residue=f*10,mode=mode,base=d0['depth'],input_depth=x.depth,
                        transfer=(d1['depth']-d0['depth'])/x.depth,**d1))
        print('Scored',prod,len(t),flush=True)
    for name,a in out.items():emit(OUT/(name+'.csv.gz'),pd.DataFrame(a))

if __name__=='__main__':
    b=seal()
    if '--seal'in sys.argv:pin(LOCK,b);print(sha(b))
    else:
        assert sha(b)==sys.argv[1] and LOCK.read_bytes()==b
        do()
