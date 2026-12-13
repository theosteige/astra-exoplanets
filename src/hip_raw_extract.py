"""Differential extractions from cross-dispersion strips in the raw HIRES frames.
Cropped raw data from hip_raw.py. No MAKEE flux, sky or trace information.
Use a first-night dispersion template, then fit the wavelength scale against
the primary. No flat-field or absolute activity/velocity calibration.
"""
from hip_raw import *
from hip_hires_hk import LINES,measure,combine,qc,report,calref,filterband
from scipy.ndimage import median_filter,uniform_filter1d
from scipy.signal import medfilt
from scipy.linalg import solve
from contextlib import contextmanager
from hip_rv import data
from functools import lru_cache
EX=HD/'raw'
EX.mkdir(exist_ok=True)
@lru_cache(16)
def mat(xx):
    return np.polynomial.legendre.legvander(np.linspace(-1.,1.,xx),5)
def trace(raw,y,xp,g,mid):
    X=mat(len(raw))
    center=g.copy()
    ok=np.isfinite(raw)
    for rr in [6.,4.4]:
        dy=xp-center[:,None]
        edge=(abs(dy)>rr+1.)&ok
        with warnings.catch_warnings():
            warnings.simplefilter('ignore',RuntimeWarning)
            base=np.nanmedian(np.where(edge,raw,np.nan),axis=1)
        med=median_filter(np.nan_to_num(base,nan=mid),size=21)
        a=np.maximum(np.where(ok,raw,med[:,None])-med[:,None],0.)
        ap=np.clip(rr+.5-abs(dy),0.,1.)
        q=a*ap;ss=np.maximum(q.sum(1),1.)
        v=np.sum(dy*q,axis=1)/ss+center-g
        # Median centroids over dispersion bins and iteratively clipped Legendre fit.
        nr=52;nj=len(v)//nr
        z=np.median(v[:nr*nj].reshape(nr,nj),axis=1);B=X[:nr*nj].reshape(nr,nj,-1).mean(1)
        pick=np.isfinite(z)
        for j in range(4):
            if pick.sum()<10:raise ValueError('no trace')
            u=np.linalg.lstsq(B[pick],z[pick],rcond=None)[0]
            eps=z-B@u
            pick=abs(eps)<4.*max(.025,fwidth(eps[pick]))
        center=g+X@u
    return center,fwidth(eps[pick])
def extract(f,r,rec,n,ap=4.1,mode='edge'):
    c=1 if n>=74 else 3
    meta=rec['ccd'][str(c)]
    rn=meta['rn'];gn=meta['gain']
    raw=f['f'+str(n)].astype('f8')
    raw[raw==65535.]=np.nan
    y=f['y'+str(n)].astype('f8')
    x=np.arange(len(y))
    xp=y[:,None]+np.arange(raw.shape[1])-raw.shape[1]//2
    mid=np.median(f['bias'+str(c)])
    g=guess(c,ORD[c][n],x)+meta['offset']
    center,scatter=trace(raw,y,xp,g,mid)
    dy=xp-center[:,None]
    # Sky/bias from both sides. Trimmed median vs dispersion; smooth the
    # residual on scales much longer than a cosmic ray or bad column.
    sky=(abs(dy)>5.9)&(abs(dy)<(9.4 if c==1 else 12.))&np.isfinite(raw)
    if mode=='outer':sky=(abs(dy)>7.4)&(abs(dy)<(10.1 if c==1 else 14.))&np.isfinite(raw)
    with warnings.catch_warnings():
        warnings.simplefilter('ignore',RuntimeWarning)
        bg=np.nanmedian(np.where(sky,raw,np.nan),axis=1)
    bg=np.where(np.isfinite(bg),bg,mid)
    fast=median_filter(bg,5)
    sm=median_filter(bg,33)
    bkg=sm+.25*np.clip(fast-sm,-50,50)
    ok=np.isfinite(raw)
    v=np.where(ok,(raw-bkg[:,None])*gn,0.)
    sd2=rn**2+np.maximum(0.,raw-mid)*gn
    sd2=np.where(ok,sd2,1.e20)
    w=np.clip(ap+.5-abs(dy),0.,1.)
    bad=(~ok&(w>.05)).any(axis=1)
    # Detect positive spikes in the spatial profile, using a running
    # cross-dispersion template. Reconstruct the bad pixel from the rest.
    flux=np.sum(v*w,axis=1)
    smooth=median_filter(np.maximum(flux,40.),size=21)
    profile=v/np.maximum(flux,.2*smooth)[:,None]
    profile=np.clip(profile,0.,.70)
    prof=uniform_filter1d(profile,size=21,axis=0)
    prof/=np.maximum((prof*w).sum(1),.5)[:,None]
    diff=v-flux[:,None]*prof
    sigma=np.sqrt(sd2+(.065*prof*flux[:,None])**2+(.004*flux[:,None])**2)
    clean=(diff<=6.*sigma)|(w<.01)
    den=np.sum(prof*w*clean,axis=1)
    w2=np.where(clean,w,0.)/np.maximum(den,.45)[:,None]
    w2=np.where(np.all(clean,axis=1)[:,None],w,w2)
    val=np.sum(v*w2,axis=1)
    vv=np.sum(sd2*w2*w2,axis=1)+np.sum(w2,axis=1)**2*(rn**2+gn*np.maximum(0.,bkg-mid))/18.
    bad|=(den<.50)|(~np.isfinite(val+vv))|(vv<1.)
    val[bad]=0.;vv[bad]=np.inf
    sizes=np.sqrt(((np.maximum(v,0.)*w)*dy**2).sum(1)/np.maximum((np.maximum(v,0.)*w).sum(1),1.))
    info=dict(obs=r.name,koaid=r.koaid,ccd=c,order=n,delta=np.median(center-g),minoff=np.min(center-y),maxoff=np.max(center-y),traceres=scatter,
              width=np.median(sizes),sky=np.median(bg)-mid,counts=np.median(val),sn=np.median(val/np.sqrt(vv)),
              cosmic=(~clean).any(1).sum(),bad=bad.sum())
    return x,val,np.sqrt(vv),info
@contextmanager
def strips(r):
    f=path(r)
    rec=json.loads(f.with_suffix('.json').read_text())
    assert rec['koaid']==r.koaid
    buf=f.read_bytes()
    assert sha(buf)==rec['extract_hash']
    with np.load(io.BytesIO(buf)) as a:yield a,rec
def obtain(f,r,b,n,**kw):
    x,v,e,d=extract(f,r,b,n,**kw)
    base=wavebase(d['ccd'])
    if n not in base:return None
    m=estimate(x,base[n],v)
    if not m:return None
    w=waveform(m,x,d['ccd'],n)
    d.update(m)
    return x,v,e,d,w
def collect_hk(a=None,ap=4.1,mode='edge',suffix='',inject=False,partial=False):
    tab=meta();rv=data().query('I==0').reset_index(drop=True)
    if a is None:a=tab.index.to_list()
    rows=[];edges=[]
    for i in a:
        r=tab.iloc[i]
        if not path(r).exists():
            if not partial:raise FileNotFoundError(path(r))
            continue
        item=dict(obs=i,t=rv.t[i],inst='HIRES',koaid=r.koaid,airmass=r.airmass,exptime=r.exptime,deck=r.deckname)
        with strips(r) as (f,b):
            for n in LINES:
                part=obtain(f,r,b,n,ap=ap,mode=mode)
                if not part:continue
                x,v,e,d,w=part
                edges.append(d)
                if d['corr']<.84 or d['rms']>.32:continue
                item['sn'+str(n)]=d['sn'];item['wid'+str(n)]=d['width']
                item['sky'+str(n)]=d['sky'];item['cl'+str(n)]=d['cosmic']
                item.update(measure(w,v,e,n,inject=.01 if inject else 0.))
                item.update({'alt_'+k:v for k,v in measure(w,v,e,n,add=True,inject=.01 if inject else 0.).items()})
        rows.append(item)
    c=qc(pd.DataFrame(rows))
    p=pd.DataFrame(edges)
    p.to_csv(EX/('edges'+suffix+'.csv'),index=False)
    c.to_csv(HD/('activity_raw'+suffix+'.csv'),index=False)
    print(p.groupby('order').agg(n=('obs','size'),width=('width','median'),sky=('sky','median'),sn=('sn','median'),bad=('bad','max'),
                   cosmic=('cosmic','median'),corr=('corr','median'),maxtr=('traceres','max'),rms=('rms','median')).round(4).to_string())
    report(c[c.inst=='HIRES'])
    return c,p
if __name__=='__main__':
    c,p=collect_hk()
    collect_hk(suffix='_inj',inject=True)
    collect_hk(suffix='_outer',mode='outer',ap=3.35)
    collect_hk(suffix='_wide',ap=5.2)
