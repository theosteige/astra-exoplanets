"""Prepare only the sealed MEarth point-source tables. Times are already BJD TDB.
No asynchronous trigger measurement contributes to the primary discovery stream.
"""
from me_fetch import *
from functools import lru_cache
from collections import defaultdict,Counter
from types import SimpleNamespace
import numpy as np
CODE='a8cf2cb834613e9d6b6c5f5d18b3acc04bd53670b4ecad2729e756df435b0ca6'
@lru_cache(None)
def roster():
    a=check(CODE);stars={r['tm']:r for r in getcsv('stars.csv.gz')};links=defaultdict(list);known=defaultdict(list)
    for r in getcsv('links.csv.gz'):links[r['tm']].append(r)
    for r in getcsv('planets.csv'):known[r['tm']].append(r)
    assert len(stars)==a['stars']and not set(a['control_ids']).intersection(stars)
    return a,stars,links,known
def mad(y):
    return 1.4826022185*np.median(abs(y-np.median(y)))
def readfile(r):
    p=raw_path(r);b=gzip.decompress(p.read_bytes());doc=json.loads(p.with_suffix('.json').read_bytes())
    if sha(b)!=doc['sha256']or doc['url']!=r['url']:raise ValueError(p)
    a=np.loadtxt(io.BytesIO(b),ndmin=2)
    if a.shape!=(int(r['nmeas']),19)or a[:,0].min()<=2455000 or a[:,0].max()>=2459700:raise ValueError((p,a.shape,a[:,0].min(),a[:,0].max()))
    return a
def phase(t,t0,p):return (np.asarray(t)-t0+p/2.)%p-p/2.
def order_stars():
    a,stars,links,known=roster()
    return sorted(stars,key=lambda k:(not stars[k]['name'],-int(stars[k]['nmeas']),k))
def get_raw(tm):
    _,_,links,_=roster()
    return [(readfile(r),int(r['tel'].replace('tel','')))for r in links[tm]]
def fit_trend(y,x,w):
    # Robust sensitivity fit, orthogonal to median segment zero-points.
    for i in range(4):
        A=x.T@(x*w[:,None]);A.flat[::len(A)+1]+=.02*w.sum()
        beta=np.linalg.solve(A,x.T@(y*w));e=y-x@beta
        w=w*np.minimum(1.,3.*max(1.,mad(e))/np.maximum(abs(e),1.))
    return x@beta
def process(a,tel,method='catalog',trig=False):
    # Light curves contain no blank fields. Negative FWHM or peak denotes a failed measurement.
    flag=(a[:,16]==0)&np.all(np.isfinite(a),axis=1)
    if not trig:flag&=a[:,15]==0
    flag&=(a[:,2]>0)&(a[:,2]<.032)&(a[:,5]>1.)&(a[:,5]<7.)&(a[:,6]<.30)&(a[:,7]>=.99)&(a[:,7]<=2.5)&(abs(a[:,18])<.25)&(abs(a[:,1])<.3)&(a[:,12]>0.)
    ok=a[flag];ok=ok[np.argsort(ok[:,0])]
    if len(ok)<6:return None
    t=ok[:,0];error=.921034037e6*ok[:,2]
    key=ok[:,13].astype(int)*10+(np.cos(np.radians(ok[:,10]))<0.).astype(int)
    m=ok[:,18]if method=='catalog'else ok[:,1]
    y=.921034037e6*m.copy();sigma=np.zeros(len(t));valid=np.ones(len(t),bool)
    for k in np.unique(key):
        use=np.flatnonzero(key==k)
        if len(use)<6:valid[use]=False;continue
        y[use]-=np.median(y[use]);e=error[use];v=y[use]
        if method!='catalog'and len(use)>24:
            X=ok[use][:,[4,5,6,7,8,9,11,17]].copy()
            X-=np.median(X,axis=0);X=np.clip(X/np.maximum(np.std(X,axis=0),1.e-9),-5.,5.)
            v-=fit_trend(v,X,np.clip(np.median(e)/e,.30,2.)**2);y[use]=v
        dy=np.diff(v);short=np.diff(t[use])<.02
        noise=mad(dy[short]if short.sum()>12 else dy)/math.sqrt(2.)
        extra=math.sqrt(max(300.**2,noise**2-np.median(e)**2))
        sigma[use]=np.maximum(np.hypot(e,extra),.65*max(noise,np.median(e)))
        global_width=max(mad(v),np.median(e));valid[use]&=abs(v-np.median(v))<np.maximum(10.*global_width,5.*e)
    return np.column_stack([t,y,sigma,np.full(len(t),tel),ok[:,15],ok[:,5],ok[:,7],ok[:,8],ok[:,9],ok[:,17],ok[:,12]])[valid]
def bundle(tm,method='catalog',trig=False,raw=None):
    if raw is None:raw=get_raw(tm)
    tables=[process(a,tel,method,trig)for a,tel in raw];tables=[x for x in tables if x is not None and len(x)>0]
    if not tables:return np.empty((0,11))
    z=np.concatenate(tables);return z[np.argsort(z[:,0],kind='stable')]
def light(z,step=3.):
    if len(z)<4:raise ValueError('insufficient valid samples')
    t,y,e=z[:,:3].T;dref=int(np.floor(t[0]))-2
    # Binning correlated exposure clusters prevents artificially precise high cadence anchors.
    idx=np.floor((t-dref)*1440./step).astype(int);_,group=np.unique(idx,return_inverse=True)
    w=1./e**2;W=np.bincount(group,weights=w)
    def avg(v):return np.bincount(group,weights=w*v)/W
    q=avg(t);f=avg(y);s=np.sqrt(1./W+420.**2)
    return SimpleNamespace(t=q,y=f,e=s,origin=dref,nraw=len(t))
def cached(tm):
    return all(raw_path(r).exists()for r in roster()[2][tm])
