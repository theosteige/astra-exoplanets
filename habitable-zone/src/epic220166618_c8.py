"""One C8 recovery test of a previously assigned TESS discovery clock.

All times on disk are BJD_TDB - 2454833. K2 products are different
reductions of shared photons. Only EVEREST is the primary reduction.
"""
from pathlib import Path
import sys,hashlib,json,io,datetime,gzip,requests
import numpy as np
import pandas as pd
from astropy.io import fits
from scipy.special import logsumexp
from scipy.stats import chi2
ROOT=Path(__file__).resolve().parents[1]
HOME=ROOT/'reports/epic220166618/c8'
FORE=ROOT/'reports/tic248342667/seal.json'
LOCAL=Path('external_pixels/220166618/c8')
EX=0.020434
EP=220166618
CTRL={220621087:('K2-151 b', 3.835476,2457395.23735,1.45,930.),
      220598331:('K2-150 b',10.593570,2457391.96158,1.95,1770.),
      220221272:('K2-384 f',13.62749,2457392.60020,1.95,3430.)}
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def utc():return datetime.datetime.now(datetime.timezone.utc).isoformat()
def dump(p,x):
    p.parent.mkdir(exist_ok=True,parents=True)
    p.write_text(json.dumps(x,allow_nan=False,indent=2)+'\n')
def paths(e):
    s=str(e);tag='c08';f=s[:4]+'00000/'+s[4:]+'/'
    return dict(FCOR=f'everest/v2/{tag}/{f}hlsp_everest_k2_llc_{e}-{tag}_kepler_v2.0_lc.fits',
                SFF=f'k2sff/{tag}/{f}hlsp_k2sff_k2_lightcurve_{e}-{tag}_kepler_v1_llc-default-aper.txt',
                PDC=f'k2/lightcurves/c8/{s[:4]}00000/{s[4:6]}000/ktwo{e}-{tag}_llc.fits')
def manifest():
    p=json.loads(FORE.read_bytes())
    assert p['tic']==248342667 and [x['sign']for x in p['predictions']]==[1,-1]
    assert sha(FORE)==FORE.with_suffix('.sha256').read_text().split()[0]
    return p['predictions']
def freeze():
    lock=HOME/'lock.json'
    assert not lock.exists()and not LOCAL.exists()
    files=[FORE,FORE.with_suffix('.sha256'),Path(__file__).resolve(),HOME/'design.md']
    pred={}
    for f in manifest():
        x=ROOT/f['draws'];files.append(x)
        t=pd.read_csv(x)
        assert {'period','btjd','depth_ppm','hours','ingress'}==set(t.columns)
        base=f['btjd']+2167.
        timings=[]
        for i in range(-400,401):
            epoch=base+i*f['period']
            if 2540<epoch<2670:
                q=t.btjd+2167.+i*t.period
                timings.append(dict(cycle=i,bkjd=epoch,percentiles=np.percentile(q,[2.5,16,50,84,97.5]).tolist()))
        assert timings
        pred[f['tag']]=dict(f,timings=timings)
    dump(lock,dict(utc=utc(),mission='K2',campaign=8,epic=EP,predict=pred,controls=CTRL,
        files={str(x.relative_to(ROOT)):sha(x)for x in files},
        urls={str(e):paths(e)for e in [*CTRL,EP]}))
    lock.with_suffix('.sha256').write_text(sha(lock)+'  lock.json\n')
    print(sha(lock))
def verify():
    lock=HOME/'lock.json'
    assert sha(lock)==lock.with_suffix('.sha256').read_text().split()[0]
    d=json.loads(lock.read_bytes())
    for k,h in d['files'].items():assert sha(ROOT/k)==h,k
    assert d['campaign']==8 and d['epic']==EP
    return d
def fetch(e,kind):
    d=verify()
    key=d['urls'][str(e)][kind]
    assert paths(e)[kind]==key
    tag=f'{e}_{kind}'
    a=LOCAL/(tag+'.gz');m=LOCAL/(tag+'.json')
    if m.exists():
        detail=json.loads(m.read_bytes())
        assert detail['started']>d['utc'] and detail['lock']==sha(HOME/'lock.json')
        if detail['status']=='absent':return None,detail
        b=gzip.decompress(a.read_bytes());assert hashlib.sha256(b).hexdigest()==detail['digest']
        return b,detail
    LOCAL.mkdir(exist_ok=True,parents=True)
    start=utc();assert start>d['utc']
    roots=['https://archive.stsci.edu/missions/','https://mast.stsci.edu/api/v0.1/Download/file/?uri=mast:K2/']if kind=='PDC'else [
          'https://archive.stsci.edu/hlsps/','https://mast.stsci.edu/api/v0.1/Download/file/?uri=mast:HLSP/']
    detail=dict(started=start,lock=sha(HOME/'lock.json'),epic=e,kind=kind,attempts=[])
    for root in roots:
        url=root+key
        try:
            r=requests.get(url,timeout=(12,75))
            detail['attempts'].append(dict(url=url,code=r.status_code))
            if r.status_code!=200:continue
            b=r.content
            if kind=='SFF':
                if b'BJD'not in b[:300]:continue
            elif not b.startswith(b'SIMPLE'):continue
            detail.update(url=url,digest=hashlib.sha256(b).hexdigest(),status='ok',bytes=len(b),finished=utc())
            a.write_bytes(gzip.compress(b,compresslevel=1,mtime=0))
            dump(m,detail)
            return b,detail
        except requests.RequestException as exc:detail['attempts'].append(dict(url=url,code=type(exc).__name__))
    if all(x['code']==404 for x in detail['attempts']):
        detail.update(status='absent',finished=utc())
        dump(m,detail)
        return None,detail
    raise RuntimeError(detail)
def decode(b,kind):
    if kind=='SFF':
        u=np.genfromtxt(io.BytesIO(b),delimiter=',',skip_header=1)
        t,f=u[:,0],u[:,1] if u.shape[1]==2 else u[:,2]
        good=u[:,3]==0 if u.shape[1]>=4 else np.ones(len(t),bool)
    else:
        with fits.open(io.BytesIO(b),memmap=False)as h:
            tab=h[1].data
            t=np.array(tab['TIME'],float)
            f=np.array(tab['FCOR'if kind=='FCOR'else'PDCSAP_FLUX'],float)
            good=tab['QUALITY'if kind=='FCOR'else'SAP_QUALITY']==0
    q=good&np.isfinite(t+f)&(f>0)
    if q.sum()<100:return None
    ix=np.where(q)[0];ii=ix[np.argsort(t[ix])]
    assert 2530.<np.median(t[ii])<2670.
    return t[ii],1.e6*(f[ii]/np.median(f[ii])-1)
def trapezoid(dt,h,k):
    x=np.abs(dt[:,None]+EX*((np.arange(31)+.5)/31.-.5))
    return np.mean(np.clip((.5-x*24/h)/max(.01,k),0,1),axis=1)
def mad(y):
    return 1.4826*np.median(np.abs(y-np.median(y)))
def score(data,pars,shift=0,keep=False):
    t,y=data
    tc,P,h,k,amp=pars
    a=tc+2167.+shift
    ns=range(int(np.ceil((t[0]-.05-a)/P)),int(np.floor((t[-1]+.05-a)/P))+1)
    vals=[]
    for n in ns:
        cen=a+n*P
        left,right=np.searchsorted(t,[cen-.34,cen+.34])
        dt=t[left:right]-cen
        if len(dt)<16:continue
        f=y[left:right]
        x=trapezoid(dt,h,k);out=(abs(dt)>.5*(h/24.+EX)+.035)
        if sum((dt<0)&out)<5 or sum((dt>0)&out)<5 or np.dot(x,x)<.18:continue
        A=np.c_[np.ones(len(dt)),dt]
        use=out
        for _ in range(2):
            b=np.linalg.lstsq(A[use],f[use],rcond=None)[0];r=f-A@b
            sc=max(5.,mad(r[use]));use=out&(abs(r)<4.5*sc)
        if use.sum()<10:continue
        cov=np.linalg.inv(A[use].T@A[use])
        r=f-A@(cov@A[use].T@f[use])
        z=A.T@x
        var=max(5.,mad(r[use]))**2*(x@x+z@cov@z)
        sigma=np.sqrt(var)/(x@x)
        dep=-(x@r)/(x@x)
        vals.append([n,cen,dep,sigma,dep/sigma])
    if len(vals)<1:return None
    v=np.array(vals)
    w=1./v[:,3]**2
    err=w.sum()**-.5
    d=np.average(v[:,2],weights=w)
    chi=np.sum(w*(v[:,2]-d)**2)
    sign=1. if amp>0 else -1.
    loo=(sign*(np.dot(v[:,2],w)-v[:,2]*w)/np.sqrt(np.maximum(1e-20,np.sum(w)-w)))
    label=dict(n=len(v),depth=d,err=err,z=sign*d/err,dropped=min(loo)if len(v)>1 else 0.,
        p_chi=chi2.sf(chi,len(v)-1)if len(v)>1 else 1.,gain=(d*amp-.5*amp**2)/err**2)
    if keep:label['events']=v.tolist()
    return label
def decision(x,pr,f=None):
    rows=[]
    q=score(x,pr,keep=True)
    if q is None:return dict(status='no coverage')
    P=pr[1]
    for offset in np.arange(1,1025)*P/1025.:
        if min(offset,P-offset)<max(.15,2.*pr[2]/24.):continue
        r=score(x,pr,offset)
        if r is not None and .25<=(q['err']/r['err'])**2<=4. and r['n']>=.5*q['n']:rows.append(r['z'])
    z=np.array(rows)
    fct=max(1.,mad(z))if len(z)>50 else 99.
    q.update(shifts=len(z),scale=fct,adjusted=q['z']/fct,
             pplus=(1+int(sum(z>=q['z'])))/(1+len(z)),pminus=(1+int(sum(-z>=q['z'])))/(1+len(z)))
    if f:
        samples=pd.read_csv(ROOT/f['draws']).to_numpy()[::8]
        vals=[score(x,row)for row in samples]
        q['marginal']=logsumexp([v['gain']/fct**2 if v else 0. for v in vals])-np.log(len(vals))
    q['status']='pass' if (q['n']>=3 and q['adjusted']>=5. and q['dropped']/fct>=3 and
             len(z)>=128 and max(q['pplus'],q['pminus'])<=.01 and q['p_chi']>.001 and
             (not f or (q['gain']/fct**2>=4. and q['marginal']>=4.)))else 'fail'
    return q
def run():
    d=verify()
    rows={};receipts=[]
    for e in [*CTRL,EP]:
        if e in CTRL:
            name,P,mid,h,amp=CTRL[e]
            clocks=[(name,[mid-2457000.,P,h,.16,amp],None)]
        else:
            clocks=[(f['tag'],[f[k]for k in ('btjd','period','hours','ingress')]+[f['sign']*f['depth_ppm']],f)for f in manifest()]
            assert clocks[1][1][-1]<0
        for kind in ('FCOR','SFF','PDC'):
            b,r=fetch(e,kind);receipts.append(r)
            data=None if b is None else decode(b,kind)
            for nm,par,f in clocks:
                rec=decision(data,par,f)if data is not None else dict(status='unavailable')
                rows[nm+'_'+kind]=rec
                print(nm,kind,rec['status'],round(rec.get('adjusted',0),2),flush=True)
    dump(HOME/'inputs.json',receipts)
    pos=[nm for nm,*_ in CTRL.values()if rows[nm+'_FCOR']['status']=='pass']
    primary=rows['dim_FCOR']
    status=(len(pos)>=2 and primary['status']=='pass'and max(rows['dim_'+a].get('adjusted',-99.)for a in ('SFF','PDC'))>=3.
             and rows['bright_FCOR']['status']!='pass')
    dump(HOME/'result.json',dict(controls=pos,passed=bool(status),series=rows))
if __name__=='__main__':{'verify':verify,'freeze':freeze,'run':run}[sys.argv[1]]()
