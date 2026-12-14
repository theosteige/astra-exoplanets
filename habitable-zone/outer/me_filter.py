"""Fixed signed TESS contrast, attenuation and conditional sector permutations.
Use only full BJD TDB. Nothing in this module downloads observations.
"""
import numpy as np,math
from scipy.special import ndtr
from types import SimpleNamespace
from functools import lru_cache
from collections import Counter
NROT=65535
DAY=720.
def spread(x):return 1.4826022185*np.median(np.abs(x-np.median(x)))
def attenuation(h,sg,width):
    """Mean contrast for a Gaussian distribution of center errors, averaging
    the trapezoid and 120 s integration. h, sg and width are hours."""
    dur=h*np.linspace(.82+.18/17,1.18-.18/17,17)[:,None,None]
    kernel=np.array([-1.,0.,1.])[None,None,:]/60.
    def average(lo,hi):
        t=(lo+(hi-lo)*(np.arange(48)+.5)/48.)*width
        dt=t[None,:,None]+kernel
        z=ndtr((dt+.5*dur)/sg)-ndtr((dt-.5*dur)/sg)
        return (z@np.array([1.,4.,1.])).mean()/6.
    return max(.01,average(-.5,.5)-average(1.,2.))
def f_stats(t,y):
    # One isolated 10% excursion cannot move an hour-scale mean arbitrarily.
    # The wider limit preserves the deep brown-dwarf calibration eclipse.
    f=np.clip(1.e6*(y/np.median(y)-1.),-160000.,160000.)
    ii=np.diff(t)*DAY<1.8
    sigma=max(40.,spread(np.diff(f)[ii])/math.sqrt(2.)if ii.sum()>16 else spread(f))
    return SimpleNamespace(sy=np.r_[0.,np.cumsum(f)],sigma=sigma)
def setup(t,fl,raw):
    if len(t)<10:return None
    ref=t[0];x=t-ref;n=int(round(x[-1]*DAY))+1;cc=np.arange(n)/DAY
    return SimpleNamespace(ref=ref,n=n,cc=cc,x=x,st=np.r_[0.,np.cumsum(x)],p=f_stats(x,fl),s=f_stats(x,raw))
def filter_at(b,nb,method):
    w=nb/DAY;cc=b.cc;data=getattr(b,method)
    def window(l,r):
        i=np.searchsorted(b.x,cc+l*w);j=np.searchsorted(b.x,cc+r*w)
        n=j-i;v=1./np.maximum(n,1)
        return n,(b.st[j]-b.st[i])*v,(data.sy[j]-data.sy[i])*v
    n0,x0,y0=window(-.5,.5);nl,xl,yl=window(-2.,-1.);nr,xr,yr=window(1.,2.)
    g=(n0>=.70*nb)&(nl>=.60*nb)&(nr>=.60*nb)&(xl<x0)&(xr>x0)
    alpha=np.where(g,(xr-x0)/np.maximum(xr-xl,.5*w),.5)
    depth=alpha*yl+(1.-alpha)*yr-y0
    geom=np.sqrt(1./np.maximum(n0,1)+alpha**2/np.maximum(nl,1)+(1.-alpha)**2/np.maximum(nr,1))
    systematic=spread(depth[g]/geom[g])if sum(g)>=50 else np.inf
    s=max(systematic,data.sigma)
    wt=np.where(g,1./(s*geom)**2,0.)
    return SimpleNamespace(d=np.where(g,depth,0.),w=wt,n=n0,sigma=s,ability=int(sum(g)))
def shifts(tic,sector,n):
    # Every hypothesis on the same star and sector receives the same shift.
    # Real series retain their actual gaps, signs, flares and correlated noise.
    seed=np.random.SeedSequence([20261214,191,166,int(tic),int(sector)])
    return np.r_[0,np.random.Generator(np.random.PCG64(seed)).integers(0,n,size=NROT)]
def accum(size):
    return SimpleNamespace(w=np.zeros(size),u=np.zeros(size),maxw=np.zeros(size),n=np.zeros(size,dtype=np.int16),n2=np.zeros(size,dtype=np.int16))
def add(a,w,d):
    z=np.sqrt(w)*d
    a.w+=w;a.u+=w*d;np.maximum(a.maxw,w,out=a.maxw)
    a.n+=w>0.;a.n2+=z>=2.
def outcome(a):
    z=a.u/np.sqrt(np.maximum(a.w,1.e-26))
    ok=(a.n>=2)&(a.n2>=2)&(a.maxw<=.80*a.w)
    return np.where(ok,np.maximum(z,0.),0.)
def ephemerides(r,m,phase):
    t,p,h,c0,c1,c2,j=[float(r[k])for k in ['epoch_bjd','period','hour','v00','v01','v11','jitter_min']]
    k1=math.ceil((float(m['start_bjd'])-t)/p-phase)
    k2=math.floor((float(m['end_bjd'])-t)/p-phase)
    result=[]
    for n in range(k1,k2+1):
        k=n+phase;tc=t+k*p
        if not 2458250.<=tc<=2461650.:raise ValueError(('forecast outside lock',tc))
        sig=24.*math.sqrt(c0+2.*k*c1+k*k*c2+(j/1440.)**2)
        nb=int(max(6,round(math.hypot(h,2.35*sig)*30.)))
        result.append((n,tc,sig,nb))
    return result
def segment(b,m,plans,collectors,permute=True):
    # Only the primary signal in PDC enters the family test. SAP and an
    # offset of half a period are pre-specified diagnostics.
    off=shifts(m['tic'],m['sector'],b.n)if permute else np.zeros(1,int)
    jobs=[];events=[]
    for r in plans:
        tic=r['tic'];which=r['which'];s=int(r['sign']);h=float(r['hour'])
        for phase in [0.,.5]:
            for k,tc,sg,nb in ephemerides(r,m,phase):
                center=int(round((tc-b.ref)*DAY))
                ok=sg<=.70*h and 0<=center<b.n
                record=dict(which=which,tic=tic,sector=m['sector'],phase=phase,cycle=k,BJD_TDB=tc,sigma_h=sg,hours=nb/30.,inside=int(0<=center<b.n),precise=int(sg<=.70*h),alpha=attenuation(h,sg,nb/30.)if ok else 0.,p_d=0.,p_w=0.,p_z=0.,s_d=0.,s_w=0.,s_z=0.,n=0)
                events.append(record)
                if ok:jobs.append((nb,which,phase,center,s,record))
    # Work one filter width at a time. Memory is independent of the number of
    # different duration templates requested by one star.
    for nb in sorted(set(v[0]for v in jobs)):
        for mode in ['p','s']:
            fm=filter_at(b,nb,mode)
            for width,which,phase,center,s,rec in jobs:
                if width!=nb:continue
                A=rec['alpha'];w=fm.w[center]*A*A;d=fm.d[center]*s/A
                rec.update({mode+'_d':d,mode+'_w':w,mode+'_z':d*math.sqrt(w)})
                rec['n']=int(fm.n[center])
                if mode=='p' and phase==0.:
                    idx=(center+off)%b.n
                    add(collectors[which],fm.w[idx]*(A*A),fm.d[idx]*s/A)
    return events
def combine(rows,mode='p'):
    w,d,z,k=np.array([[v[mode+'_w'],v[mode+'_d'],v[mode+'_z'],v['cycle']]for v in rows if v[mode+'_w']>0.]or[[0.,0.,0.,0.]]).T
    W=w.sum();N=int(sum(w>0.))
    if not N:return dict(n=0,n2=0,n3=0,z=0.,depth=0.,err=0.,chi=0.,odd_z=0.,odd_valid=0,loo=0.,dominance=0.,top=0.,worst=0.)
    D=(w@d)/W;E=W**-.5
    odd=k.astype(int)%2==1;iv=int(odd.any()and not odd.all());oz=0.
    if iv:
        u=w[odd];v=w[~odd]
        oz=(u@d[odd]/u.sum()-v@d[~odd]/v.sum())/math.sqrt(1./u.sum()+1./v.sum())
    loo=float(min((D*W-w*d)/np.sqrt(np.maximum(W-w,1.e-26))))if N>1 else 0.
    return dict(n=N,n2=int(sum(z>=2.)),n3=int(sum(z>=3.)),z=D/E,depth=D,err=E,chi=(w@(d-D)**2)/max(1,N-1),odd_z=oz,odd_valid=iv,loo=loo,dominance=max(w)/W,top=max(z),worst=min(z))
