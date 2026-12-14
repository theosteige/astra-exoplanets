"""Second, discovery-only TGLC search. No network or observations beyond S55.

Estimate a regularized two-channel cross spectrum on each visit. Both
reductions contain the same photons. Impose one common, signed transit,
integrate the trapezoid through the native exposure and search all integer
aliases of weak pairs. The period search is approximate, with gaps screened
by coverage. Re-evaluate candidates on their irregular unfiltered time samples.
"""
import argparse,sys,time,hashlib,os
from functools import lru_cache
from concurrent.futures import ProcessPoolExecutor
import numpy as np,pandas as pd
from scipy.fft import rfft,irfft,next_fast_len
from scipy.ndimage import uniform_filter1d,maximum_filter1d
from scipy.signal import find_peaks
import frontier_discovery as fd,frontier_review as fr,frontier_injections as fi
from mixed_review import shape
from frontier_discovery import ms

C=fd.W/'coherent'
DT=1/288.
COLS=['order','source_id','tic','sign','kind','rank']+ms.KE+['rp','dr','flux']
def prepare(m,t,p,s,n,d0,mask=()):
    if len(t)<210:return
    sec=int(m['SECTOR'])
    assert 1<=sec<=55
    stamp=int(m['step'])
    assert stamp in (600,1800)
    dt=stamp/86400.
    ix=np.rint((t-t[0])/dt).astype(int)
    if ix.max()>5200 or ix.min()<0 or ix.max()<190:return
    for P,T,D in mask:n=np.where(np.abs(ms.delta(t,P,T))<D/24*.88,0.,n)
    w=np.bincount(ix,weights=n/stamp)
    ok=w>.49
    if np.sum(ok)<175 or np.sum(ok[1:]&ok[:-1])<110:return
    ref=np.median(t-ix*dt)
    def clean(y):
        bins=np.bincount(ix,weights=ms.center(y)*n/stamp)/np.maximum(.1,w)
        x,sd=ms.clean(bins,ok,int(np.clip(d0*11,.71,2.7)/dt)|1)
        cap=max(7.5*sd,3.75*ms.mad(x[ok]))
        return np.clip(x,-cap,cap)*ok,sd
    a,sa=clean(p)
    b,sb=clean(s)
    if not np.isfinite(sa+sb) or min(sa,sb)<1:return
    N=next_fast_len(len(a)+int(np.ceil(3/dt)),real=True)
    F=rfft(a,N)/sa
    G=rfft(b,N)/sb
    norm=float(ok.sum())
    # Clip leverage of isolated coherent lines on the broadband estimate,
    # handle those lines separately. Retain the real symmetric cross term.
    aa=np.abs(F)**2/norm
    bb=np.abs(G)**2/norm
    ab=(F.real*G.real+F.imag*G.imag)/norm
    rob=np.minimum(1.,16./np.maximum.reduce([aa,bb,np.ones_like(bb)]))
    def smooth(x,k):return uniform_filter1d(x,k,mode='reflect')
    def diag(x):
        return np.maximum.reduce([.86+0.*x,smooth(rob*x,43),.52*smooth(x,9),.09*maximum_filter1d(x,3)])
    A,B=diag(aa),diag(bb)
    # For low frequency lines choose only the broadband angle. Shrink
    # near-singular products to avoid a spurious precision gain.
    cor=smooth(rob*ab,43)/np.sqrt(np.maximum(.002,smooth(rob*aa,43)*smooth(rob*bb,43)))
    rho=np.clip(cor,-.91,.96)
    va=A*sa**2;vb=B*sb**2;cov=rho*np.sqrt(va*vb)
    alpha=np.clip((vb-cov)/(va+vb-2*cov),-.12,1.12)
    var=alpha**2*va+(1-alpha)**2*vb+2*alpha*(1-alpha)*cov
    f=np.arange(len(aa))/(N*dt)
    inv=-np.expm1(-(f*5.8*d0)**2)/var
    filt=irfft((F*sa*alpha+G*sb*(1-alpha))*inv,N)[:len(w)]
    return sec,dt,ref,ok,irfft(inv,N),filt

def one(q,d):
    sec,dt,ref,ok,acf,v=q
    k=round(dt/DT)
    assert k in (2,6)
    core=d/k
    e=int(np.ceil(.5*core))+1
    wing=int(np.ceil(2.4*core))
    i=np.arange(-e,e+1)
    # All k subphases of a five-minute absolute grid at native cadence.
    off=(round(ref/DT)-ref/DT+np.arange(k)-(k//2))/k
    t=ref+np.arange(len(v))[:,None]*dt+dt*off
    H=shape((i[None,:]-off[:,None])/core,1./core,.13)
    lag=acf[np.abs(i[:,None]-i)]
    response=np.einsum('ij,ij->i',H,H@lag)
    assert np.min(response)>0.
    def filt(y):return np.column_stack([np.correlate(y,h,mode='same')for h in H])
    coverage=np.clip(filt(ok.astype(float))/H.sum(axis=1),0.,1.)
    pad=np.pad(np.cumsum(np.r_[0.,ok]),(wing+1,wing+1),mode='edge')
    loc=np.arange(len(ok))+wing+1
    side=max(1,int(.67*core))
    left=pad[loc-side+1]-pad[loc-wing]
    right=pad[loc+wing+1]-pad[loc+side]
    good=(coverage>.66)&((np.minimum(left,right)>=max(1.,.71*core))[:,None])
    if good.sum()<60:return
    numer=-filt(v)
    z=numer/np.sqrt(response)
    bias=np.median(z[good])
    noise=max(.76,ms.mad(z[good]))
    scale=np.sqrt(coverage[good])/noise
    out=np.column_stack([t[good],(z[good]-bias)*scale,np.broadcast_to(np.sqrt(response),z.shape)[good]*scale,
                         coverage[good],np.full(good.sum(),sec)])
    return out

def scan(A,d,pmin,pmax,sg,cap):
    z=A[:,1]*sg
    ix=find_peaks(z,distance=max(2,round(.73*d)),height=1.70)[0]
    if len(ix)>cap:ix=np.sort(ix[np.argsort(z[ix])[-cap:]])
    if len(ix)<2:return []
    ix=np.ascontiguousarray(ix,'i4')
    out=np.empty((len(ix)*len(ix)*2,len(ms.KE)),'d')
    assert A.flags.c_contiguous and A.dtype==np.double and (np.diff(A[:,0])>0).all()
    n=ms.kernel()(A.ctypes.data,len(A),ix.ctypes.data,len(ix),pmin,pmax,sg,DT,d*DT,len(out),out.ctypes.data)
    if n<0:raise RuntimeError(n)
    return out[:n]

def search(r,data,cap=110):
    mask=ms.CONTROL_MASK.get(r.tic,())if r.tier=='check'else()
    q=[u for u in (prepare(*x,r.td/24.,mask)for x in data)if u is not None]
    if not q:return pd.DataFrame(columns=COLS)
    rows=[]
    for d in sorted({max(5,int(round(r.td/24/DT*k)))for k in [.445,.601,.787,1.,1.224,1.49,1.77]}):
        D=d*DT
        lo=max(r.hzmin,r.prg*(D*24/r.td/1.365)**3)
        hi=min(r.hzmax,r.prg*(D*24/r.td/.348)**3)
        if hi<=lo:continue
        blocks=[u for u in (one(z,d)for z in q)if u is not None]
        if not blocks:continue
        A=np.vstack(blocks)
        if (np.diff(A[:,0])<=0).any():
            # Use the better-weighted slot at rare sector boundaries.
            ii=np.lexsort((-A[:,2],np.rint(A[:,0]/DT)))
            a=A[ii]
            A=a[np.r_[True,np.diff(a[:,0])>DT/2]]
        for sg in (1,-1):
            x=scan(A,d,lo,hi,sg,cap)
            if not len(x):continue
            for part in [x[x[:,8]>2],x[x[:,8]==2]]:
                rows.extend([[sg]+list(b)for b in ms.thin(part,32)])
    if not rows:return pd.DataFrame(columns=COLS)
    x=np.asarray(rows);records=[]
    for sg in (1,-1):
        w=x[x[:,0]==sg,1:]
        for label,v,n in [('multi',w[w[:,8]>2],20),('two',w[w[:,8]==2],6)]:
            for k,y in enumerate(ms.thin(v,n)):
                records.append([r.order,r.source_id,r.tic,sg,label,k+1,*y])
    a=pd.DataFrame(records,columns=COLS[:-3])
    a['rp']=109.076*r.rad*np.sqrt(a.depth*1.e-6)
    a['dr']=a.D*24/r.td/(a.P/r.prg)**(1/3)
    a['flux']=r.lum/(r.mass**(2/3)*(a.P/365.256)**(4/3))
    return a

def inputs(r,vis):
    data,meta=fd.load(r.source_id,vis)
    tic=meta['tic'][0]if len(meta['tic'])==1 else 0
    assert not r.tic or r.tic==tic
    return r._replace(tic=tic),data,meta

def annotate(r,x):
    x=x.copy()
    for k in 'prv pem prg td mass rad tier'.split():x[k]=getattr(r,k)
    return x
def trial(arg):
    r,vis,cap=arg
    r,data,meta=inputs(r,vis)
    a=search(r,data,cap)
    assert len(a)<=52
    tests=fr.shortlist(annotate(r,a))if len(a)else []
    b=fr.all_diagnostics(tests,data)if len(tests)else []
    return a,b


def inject(arg):
    r,v,cap=arg
    r,data,m=inputs(r,v)
    par,ct=fi.design(r,data,1)
    out=[]
    for rad in fi.SIGNAL:
        dep=(rad/109.076/r.rad)**2
        for sign in (1,-1):
            o=dict(**par,radius=rad,sign=sign,order=r.order,tic=r.tic,source_id=r.source_id,
              tmag=r.tmag,injected_ppm=dep*1e6,found=0,reviewed=0)
            if par['ne']>=3 and par['ns']>=2:
                d=[]
                for h,t,p,s,n in data:
                    u=sign*dep*shape(ms.delta(t,par['P'],par['T'])/par['D'],np.maximum(n,1.)/86400./par['D'],.13)
                    d.append((h,t,p-np.median(p)*u,s-np.median(s)*u,n))
                a=search(r,d,cap)
                o.update(fi.match(a,par,ct,sign))
                if o['found']:
                    sub=fr.shortlist(annotate(r,a))
                    h=sub[(sub.sign==sign)&(sub['rank']==o['rank'])]
                    if len(h):
                        diag=fr.rate(pd.DataFrame(fr.all_diagnostics(h,d))).iloc[0]
                        o['reviewed']=1
                        for k in 'merit coh p_z s_z q_z extra_z leading loso r_cons'.split():o[k]=diag[k]
            out.append(o)
    return pd.DataFrame(out),[]

from collections import namedtuple
def initialise(cols,fields):
    global Star,Visit
    Star=namedtuple('Star',cols);Visit=namedtuple('Visit',fields)
def job(x):
    r,vs,cap,inj=x
    y=(Star(*r),tuple(Visit(*v)for v in vs),cap)
    return (inject if inj else trial)(y)
def save(p,df):
    v=df.to_csv(index=False,float_format='%.14g').encode()
    import gzip
    if p.exists():assert gzip.decompress(p.read_bytes())==v
    else:
        tmp=p.with_suffix('.part')
        tmp.write_bytes(gzip.compress(v,compresslevel=6,mtime=0))
        tmp.replace(p)
    print(p,len(df),hashlib.sha256(v).hexdigest(),flush=True)
def work(stage,n,cap,first,last):
    C.mkdir(parents=True,exist_ok=True)
    table,obs,spent=fd.verify()
    ms.kernel()
    def levels(st):
        return np.select([st.order<=0,(st.d>=5)&(st.t>=4),(st.d>=4)&(st.t>=3),
                      ((st.n>=4)&(st.nlate>=3))|((st.d>=3.5)&(st.t>=3.25))],[0,1,2,3],default=4)
    ix=levels(table)
    if stage.startswith('inj'):
        batch=list(map(int,stage[3:].split('_')))
        assert len(batch)==3
        lo,hi,sample=batch
        rng=np.random.default_rng([2137837,lo,hi])
        pool=table[table.order.between(lo,hi)]
        z=pool.iloc[rng.choice(len(pool),sample,replace=False)]
    else:z=table[ix==int(stage)]
    z=z.iloc[first:last]
    assert len(z)>0 and z.order.is_unique
    fields=next(iter(obs.values()))[0]._fields
    jobs=[(tuple(r),[tuple(v)for v in obs[r.source_id]],cap,stage.startswith('inj'))for r in z.itertuples(index=False)]
    now=time.monotonic()
    print('begin',fd.utc(),stage,len(jobs),n,cap,flush=True)
    name=f'stage{stage}_k{cap}_{first}_{first+len(jobs)}'
    cols=list(table.columns)
    a=[];b=[]
    with ProcessPoolExecutor(max_workers=n,initializer=initialise,initargs=(cols,fields))as ex:
        for i,(u,v)in enumerate(ex.map(job,jobs),start=1):
            if len(u):a.append(u)
            b.extend(v)
            if i%100==0 or i==len(jobs):
                print(i,len(b),round(time.monotonic()-now,2),flush=True)
    s=pd.concat(a,ignore_index=True)if a else pd.DataFrame(columns=COLS)
    save(C/(name+'.csv.gz'),s)
    if b:
        res=fr.rate(pd.DataFrame(b))
        save(C/(name+'_review.csv.gz'),res)
    if stage=='0':
        for r in z.itertuples():
            d=s[(s.order==r.order)&(s.sign>0)]
            h=d[abs(d.P/r.period_published-1.)<.003]
            print(r.order,r.control,r.period_published,len(h),h[['kind','rank','z']].head(2).round(2).values.tolist())
    return s

if __name__=='__main__':
    assert __debug__
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('stage')
    p.add_argument('-n',type=int,default=2)
    p.add_argument('--cap',type=int,default=110)
    p.add_argument('--first',type=int,default=0)
    p.add_argument('--last',type=int,default=None)
    a=p.parse_args()
    work(a.stage,a.n,a.cap,a.first,a.last)

