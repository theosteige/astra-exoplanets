"""Forecast a single correlated timing family for each of two prior exploratory misses."""
from interval17_guard import *
from types import SimpleNamespace as NS
from scipy.special import ndtr,ndtri,log_ndtr
from scipy.signal import correlate
import numpy as np
CAD=.02043348
ALPHA=.01
FAMILY=4
STRESS=60
ALL=239*2
@lru_cache(None)
def models():
    controls()
    orig=json.loads((F/'sha256.json').read_bytes())
    for p in ('tests.csv.gz','context/nominal.csv','inventory.csv','context/power.csv','events.csv.gz','context/margin.csv','ranks.csv.gz'):
        if (F/p).is_file():assert orig[str(F/p)]==digest(F/p)
    z=rows(F/'context/nominal.csv')
    u=rows(F/'tests.csv.gz')
    n=[a for a in u if int(a['epic'])in {int(q['epic'])for q in rows(OLD/'sample.csv')}]
    assert len(n)==239 and sum(a['sign']=='1'for a in n)==107 and sum(a['pass_every']=='True'and a['sign']=='1'for a in n)==0
    v=rows(F/'inventory.csv')
    specs=[]
    for e in TARGET:
        r,=[a for a in n if int(a['epic'])==e and a['sign']=='1'and a['rank']=='1']
        assert r['screen']==r['pass_every']=='False' and float(r['combined'])<5.15
        o=[a for a in z if int(a['epic'])==e and a['sign']=='1'and a['rank']=='1']
        x=o[0];assert len(o)==5 and x['test']=='17'
        for k,l in [('period','period'),('epoch','epoch'),('duration','duration'),('depth','protected_depth'),('err','protected_error')]:
            assert abs(float(r[l])-float(x[k]))<1.e-7
        q=NS(epic=e,**{a:float(x[a])for a in ('period','epoch','duration','depth','err','cov00','cov01','cov11','nominal_start','nominal_end')})
        q.cycles=np.array([int(a['cycle'])for a in o]);q.mid=int(q.cycles[2])
        assert sum(a['interior']=='True'for a in o)==3 and np.all(np.diff(q.cycles)==1)
        assert all(abs(q.epoch+int(a['cycle'])*q.period-float(a['center']))<1.e-7 for a in o)
        q.sigma=math.sqrt(q.cov00+2*q.mid*q.cov01+q.mid*q.mid*q.cov11)
        q.grad=(q.cov01+q.mid*q.cov11)/q.sigma**2
        q.cond=math.sqrt(max(0.,q.cov11-(q.sigma*q.grad)**2))
        q.step=min(CAD*.9,q.duration/3.);k=math.ceil(3.5*q.sigma/q.step)
        q.k=np.arange(-k,k+1);q.dt=q.k*q.step
        q.weight=ndtr((q.dt+.5*q.step)/q.sigma)-ndtr((q.dt-.5*q.step)/q.sigma)
        q.sigma_f6=float(fixed(v,'epic',e)['sigma_f']);q.sigma_s6=float(fixed(v,'epic',e)['sigma_s'])
        q.p0=float(r['protected_z']);q.n0=int(r['protected_n'])
        q.profile=float(r['shape_z']);q.combined=float(r['combined']);q.radius=float(r['R']);q.flux=float(r['flux'])
        assert len(q.k)==(69 if e==TARGET[0]else 73)
        assert q.weight.min()>0 and .999<q.weight.sum()<1.
        assert q.cond*2<CAD/20.
        specs.append(q)
    return dict(zip(TARGET,specs))
def expected(q,shift=None,cyc=None,base=0.):
    c=q.cycles if cyc is None else np.array(cyc)
    delta=q.dt if shift is None else np.atleast_1d(shift)
    return (q.epoch+base+q.period*c[None,:]+delta[:,None]*(1.+(c[None,:]-q.mid)*q.grad))
def predictions(q):
    t=expected(q)
    for i,(k,dt,w)in enumerate(zip(q.k,q.dt,q.weight)):
        for j,n in enumerate(q.cycles):
            yield dict(epic=q.epic,index=k,shift_d='%.14g'%dt,weight='%.14g'%w,period='%.15g'%(q.period+dt*q.grad),
                cycle=n,bkjd='%.12f'%t[i,j],nominal_interior=abs(n-q.mid)<=1,
                nominal_overlap=bool(q.nominal_start-.5*(q.duration+CAD)<t[i,j]<q.nominal_end+.5*(q.duration+CAD)),
                threshold_z='%.12g'%(-ndtri(ALPHA*w/FAMILY)),stress_z='%.12g'%(-ndtri(ALPHA*w/STRESS)))
def planning(q):
    # Prior-averaged power at only the nearest template, a Gaussian planning proxy.
    # Includes offsets outside the support as losses. No status data used.
    step=CAD/256
    t=(np.arange(-1300,1301))*step
    h=np.convolve(np.clip((.5*q.duration-abs(t))/(.135*q.duration),0.,1.),np.ones(256)/256.,mode='same')
    y=correlate(h,h,method='fft')[len(h)-1:];y/=y[0]
    a,b=np.polynomial.legendre.leggauss(28);x,w=np.polynomial.hermite.hermgauss(7)
    shift=q.dt[:,None]+a[None,:]*q.step/2.
    weight=b[None,:]*(.5*q.step/q.sigma)/np.sqrt(2.*np.pi)*np.exp(-.5*(shift/q.sigma)**2)
    assert abs(weight.sum()-q.weight.sum())<1.e-10
    C=[]
    for j in (-1.,0.,1.):
        delta=((shift-q.dt[:,None])*(1.+j*q.grad))[:,:,None]+j*math.sqrt(2.)*q.cond*x[None,None,:]
        C.append(np.interp(abs(delta),np.arange(len(y))*step,y,right=0.))
    weight=weight[:,:,None]*w[None,None,:]/math.sqrt(np.pi)
    for n,select in ((3,[(0,1,2)]),(2,[(0,1),(0,2),(1,2)])):
        for ratio,noise in ((1.,1.),(.7,1.),(1.,1.35),(.7,1.35)):
            z=q.p0*math.sqrt(n/q.n0)*ratio/noise
            for trials in (FAMILY,STRESS,ALL):
                th=-ndtri(ALPHA*q.weight/trials)[:,None,None]
                p=[float(np.sum(weight*ndtr(np.mean([C[k]for k in ix],axis=0)*z-th)))for ix in select]
                yield dict(epic=q.epic,interior=n,depth_fraction=ratio,noise_ratio=noise,trial_factor=trials,
                      nominal_z=round(z,5),central_requirement=round(float(th[len(q.k)//2,0,0]),5),mean_nearest_pass=round(float(np.mean(p)),5),
                      minimum=round(min(p),5),maximum=round(max(p),5))
def make():
    m=models();a=[];b=[];c=[]
    for e,q in m.items():
        a.append(dict(**{k:'%.15g'%v if isinstance(v,float)else v for k,v in vars(q).items()if np.ndim(v)==0},
                      bins=len(q.k),outside_mass='%.12g'%(1.-q.weight.sum()),anchor='C6 rank 1 formal miss'))
        b.extend(predictions(q));c.extend(planning(q))
        print(e,'hours',round(q.sigma*24,4),'conditional period s',round(q.cond*86400,3),'bins',len(q.k),
              'prior',float(q.weight.sum()),'centers',expected(q,[0.])[0])
        print([(r['interior'],r['trial_factor'],r['mean_nearest_pass'])for r in c if r['epic']==e and r['depth_fraction']==r['noise_ratio']==1.])
    write(R/'clocks.csv',a);write(R/'forecast.csv',b);write(R/'planning.csv',c)
if __name__=='__main__':make()
