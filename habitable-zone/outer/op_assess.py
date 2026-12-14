"""Power of the existing 70 internally reserved GJ411 NEID dates. No new date or science access."""
from op_register import read,write,A,dig
from pathlib import Path
import numpy as np
from collections import defaultdict
S=Path('neid4/plan/schedule.csv.gz')
def pairs(t,p):
    h=(t-2459000.)*2*np.pi/p
    return [np.sin(h),np.cos(h)]
def calc(t,p,strict):
    y=(t-t.mean())/365.25
    z=[np.ones_like(y),y,*[(t>2400000.5+k)*1. for k in (59740.,60130.,60492.)]]
    clocks=[12.9394,2946.,56.15,28.075]
    if strict:
        z.append(y*y);clocks.extend([215.,9.869,48.,24.,365.25,55.14])
    for k in clocks:z.extend(pairs(t,k))
    X=np.asarray(z).T
    u,w,_=np.linalg.svd(X,full_matrices=False);u=u[:,w>w.max()*1.e-9]
    a=(t[:,None]-2459000.)*2*np.pi/p
    b=np.stack([np.sin(a),np.cos(a)],axis=2).reshape(len(t),-1)
    r=(b-u@(u.T@b)).reshape(len(t),len(p),2)
    v=np.linspace(0.,np.pi,64,endpoint=False)
    q=np.linalg.norm(r@np.vstack([np.sin(v),np.cos(v)]),axis=0)
    return q
def run(save=True):
    t=np.array(sorted(float(r['jd'])for r in read(S)if r['star']=='GJ 411'and r['role']=='R'))
    assert len(t)==70 and np.diff(t).min()>.4
    p=1./np.linspace(1./25.77038445,1./105.9815462,2400)
    flags=np.ones(len(p),dtype=bool)
    for k in (12.9394,9.869,215.,2946.,48.,24.,56.15,28.075,55.14,79.7951,52.6555):
        for h in (1.,2.,.5):
            for yr in (-1.,0.,1.):
                f=abs(h/k+yr/365.25)
                flags&=abs(1./p-f)>max(.8/10000.,(.025 if 24.<=k<=56.15 else .003)*h/k)
    out=[]
    for mask in ('full','outside-vetoes'):
        periods=p if mask=='full'else p[flags]
        k=.08946*(365.25/periods)**(1./3.)/.3899**(2./3.)
        for stricter in [False,True]:
            q=calc(t,periods,stricter)
            for noise in [1.4,2.,2.5,3.]:
                for mass in (1.,3.,5.,8.,10.):
                    z=mass*k[:,None]*q/noise
                    p10,p50,p90=np.quantile(z,[.10,.50,.90])
                    out.append(dict(mask=mask,fraction=len(periods)/len(p),strict=int(stricter),noise=noise,mass=mass,phase10=p10,median=p50,phase90=p90,z4frac=np.mean(z>=4.),z5frac=np.mean(z>=5.)))
    if save:
        if (A/'time_lock.json').exists() or (A/'existing_power.csv').exists():raise ValueError('stored')
        write(A/'existing_power.csv',out)
    return out
if __name__=='__main__':
    for r in run():
        if r['mask']=='outside-vetoes'and r['strict']and r['mass']in(3.,5.,8.):print(r['noise'],r['mass'],*[round(r[k],2)for k in ('fraction','phase10','median','z4frac')])
