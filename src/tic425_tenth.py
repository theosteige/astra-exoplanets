"""Exploration of excluded end-of-sector data. See reports/2215_flagged_plan.md.
This window is never used in the other fits, however favorable the results.
"""
from tic425_phot import *
from lightcurves import links,ses,save,sha,fitscheck
import io,datetime
from astropy.io import fits
from scipy.ndimage import gaussian_filter1d
SE=94;OUT=HOME/'flagged';OUT.mkdir(exist_ok=True)
FC=Path(f'data/focused/{T}/flagged94.npz')
def cut():
    pred=forecast()
    if FC.exists():return
    lock=OUT/'plan.json'
    if not lock.exists():
        v=dict(date=datetime.datetime.now(datetime.timezone.utc).isoformat(),sha256={k:sha(Path(k).read_bytes())for k in ['reports/2215_flagged_plan.md','results/tic425561347/prediction.json']})
        save(lock,json.dumps(v,indent=2).encode())
    ref=json.loads(ps.sub(T,SE).with_suffix('.json').read_bytes())
    f=ref['name']
    for u in links(T,SE,f):
        try:
            r=ses().get(u,timeout=(15,140));r.raise_for_status();b=r.content
            if b.startswith(b'SIMPLE'):break
        except Exception:continue
    else:raise ValueError('Missing TPF')
    assert sha(b)==ref['archive_sha256']
    with fits.open(io.BytesIO(b),memmap=False)as h:
        assert all(fitscheck(v,b) for v in h if 'CHECKSUM'in v.header)
        a=h[1].data
        assert h[0].header['SECTOR']==94 and h[0].header['TICID']==T
        m=body(0)
        ok=np.minimum(abs(a['TIME']-(m.epoch+128*m.period)),abs(a['TIME']-(m.epoch+129*m.period)))<.72
        buf=io.BytesIO()
        np.savez_compressed(buf,**{k:np.asarray(a[k][ok])for k in a.names},exp=h[1].header['TIMEDEL'])
        save(FC,buf.getvalue())
        save(FC.with_suffix('.json'),json.dumps(dict(original=ref['archive_sha256'],url=u,sha=sha(buf.getvalue()),time=datetime.datetime.now(datetime.timezone.utc).isoformat()),indent=2).encode())
    print('original verified',len(b),flush=True)
def load94():
    cut()
    with np.load(FC)as h:a=dict(h)
    return SimpleNamespace(**a)
def inspect():
    a=load94();m=body(0);h=a.QUALITY.astype(int);t=a.TIME
    for i in (128,129):
        dx=abs(t-(m.epoch+i*m.period))
        q=(dx<.3)&((h&~128)==(0 if i==128 else 16384))
        print('cycle',i,q.sum(),np.unique(h[q],return_counts=True),flush=True)
        for k in ['RAW_CNTS','FLUX','FLUX_ERR','FLUX_BKG','POS_CORR1','POS_CORR2']:
            if not hasattr(a,k):continue
            f=getattr(a,k)[q]
            print(k,'finite',np.isfinite(f).sum(),'n',f.size,'range',np.round(np.nanpercentile(f,[0,5,50,95,100]),2),flush=True)
if __name__=='__main__':
    if 'inspect' in sys.argv:inspect()

def extract(kind,r,x):
    surface=r.sky.copy();u=surface[:,1];v=surface[:,2]
    if kind=='quadratic':surface=np.c_[surface,u*u,v*v,u*v]
    elif kind=='columns':surface=np.c_[np.eye(11)[r.u.astype(int)],v,v*v,u*v]
    elif kind=='annulus':
        D=np.stack([np.hypot(r.u-i.x,r.v-i.y)for i in r.cat.iloc[:2].itertuples()])
        def weight(m):return m/np.sum(m)
        H=np.stack([weight(d<1.45)-weight((d>3.15)&(D.min(0)>2.5))for d in D])
        P=r.prf[:2]
        F=x@H.T
        z=F/np.diag(H@P.T)
        return z,np.full(len(x),np.nan)
    X=np.c_[r.prf[:4].T,surface]
    b=x@np.linalg.pinv(X).T
    rms=np.std(x-b@X.T,axis=1)
    return b[:,:2],rms
def apply():
    a=load94();r=frame(94,True)[1];m=body(0)
    h=a.QUALITY.astype(int);t=a.TIME
    cases=[];obs=[];meta=[]
    for n in (128,129):
        x=t-m.epoch-n*m.period
        q=(abs(x)<.3)&((h&~128)==(0 if n==128 else 16384))
        raw=a.RAW_CNTS[q].astype(float).reshape(sum(q),-1)
        valid=np.isfinite(raw).all(axis=1)&(np.min(raw,axis=1)>0.)
        u=x[q];g=template(m,u,float(a.exp))
        f=body(2);known=f.depth*template(f,delta(t[q],f.period,f.epoch),float(a.exp)) if n==128 else np.zeros(sum(q))
        for method in ['quadratic','planar','columns','annulus']:
            F,resid=extract(method,r,raw)
            a0,a1=F.T;rat=a0/a1
            off=abs(u)>.65*m.days
            item=pd.DataFrame(dict(n=n,btjd=t[q],x=u,flag=h[q],rule=method,target=a0,neighbor=a1,ratio=rat,rms=resid,
                   median=np.median(raw,axis=1),high=np.max(raw,axis=1),low=np.min(raw,axis=1),model=g,known=known,oot=off))
            obs.append(item)
            for name,y in [('ratio',rat),('target',a0),('neighbor',a1)]:
                mask=valid&np.isfinite(y)&(y>0.)
                if name=='ratio':mask&=(a0>0)&(a1>0.)
                v=off&mask
                inside=mask&(abs(u)<.5*m.days)
                mid=np.median(y[v]);sc=mad(y[v])/mid
                z=dict(cy=n,method=method,series=name,n=len(u),ok=mask.sum(),inside=inside.sum(),
                     left=(v&(u<0)).sum(),right=(v&(u>0)).sum(),level=mid,scatter=sc,itmed=np.median(y[inside])/mid)
                meta.append(z)
                if z['left']<12 or z['right']<12 or z['inside']<30 or not mid>0:continue
                yy=1.e6*(y/mid-1.)+(known if name!='neighbor'else 0.)
                adjacent=(np.diff(u)<1.7*float(a.exp))&v[1:]&v[:-1]
                e=mad(np.diff(yy)[adjacent])/np.sqrt(2.)
                if not e>0:continue
                for degree in [1,2]:
                    d=fixed(u[mask],yy[mask],basis(u[mask],degree),np.full(mask.sum(),e),g[mask],ref=m.depth)
                    cases.append(dict(**z,degree=degree,**d))
    pd.concat(obs).to_csv(OUT/'raw.csv',index=False)
    z=pd.DataFrame(meta);z.to_csv(OUT/'coverage.csv',index=False)
    b=pd.DataFrame(cases);b.to_csv(OUT/'diagnostics.csv',index=False)
    print(z.query('method=="quadratic"').round(4).to_string(index=False))
    if len(b):print(b.query('series=="ratio"')[['cy','method','degree','depth','lo','hi','delta','white']].round(2).to_string(index=False))
if __name__=='__main__' and 'apply'in sys.argv:apply()
