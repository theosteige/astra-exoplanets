"""Sealed TESSCut extraction. One visit per sector across all reductions."""
import io,zipfile,json,datetime,gzip,hashlib,sys,math,time
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor,as_completed
from astropy.io import fits
from astropy.wcs import WCS
import numpy as np,pandas as pd
from get_lc import save,digest,session
from revisit_field import HERE,verify,positions,cut,dig,xp,field,geometry
from revisit_data import LOCK,AUDIT
from cut_train import addtime
from local_clock import stamp
import revisit_photometry as phot

BASE=HERE.parent
FOLDER=AUDIT/'pixel_cuts'
BRANCH=HERE/'release'
def canonical(o):return (json.dumps(o,sort_keys=True,allow_nan=False,indent=1)+'\n').encode()
def write_exact(p,b):
    if p.exists():assert p.read_bytes()==b,p
    else:save(p,b)
def assert_job(j,group):
    t=int(j['tic']);s=int(j['sector'])
    assert j['role']==group
    x,v,c=verify()
    if group=='calibration':
        assert t in set(c.tic) and s in cut(c.set_index('tic').loc[t,'train']) and t not in v
    else:
        assert group=='reserved'and t in v and s not in v[t]
        geo=geometry(t)
        y,=geo[geo.sector==s].to_dict('records')
        assert all(j[k]==v for k,v in y.items())
    r=json.loads((HERE/'prf'/f'{t}_{s}.json').read_bytes())
    assert {**r['job'],'role':group}==j
    assert positions(t)[0]['sha256']==j['field']
    return r['prf']
def validate(name,expected):
    f=BRANCH/name/'plan.json'
    h=dig(f)
    assert expected==h and len(expected)==64
    a=json.loads(f.read_bytes())
    assert a['lock']==LOCK
    for p,d in a['files'].items():assert dig(BASE/p)==d,p
    keys=set();targets=set()
    for j in a['jobs']:
        assert_job(j,a['group'])
        k=(j['tic'],j['sector']);assert k not in keys
        keys.add(k);targets.add(k[0])
    assert targets==set(r['tic']for r in a['forecasts'])
    return a,h
def paths(j):
    folder=FOLDER/str(j['tic']);s=j['sector']
    return folder/f'{s}.fits',folder/f'{s}.json'
def parse(buf,j):
    with fits.open(io.BytesIO(buf),memmap=False)as f:
        p=f[0].header;q=f[1].header
        for k in ['sector','camera','ccd']:assert p[k.upper()]==j[k]
        assert q['TIMESYS']=='TDB' and q['BJDREFI']==2457000 and q.get('BJDREFF',0.)==0. and abs(q['TIMEPIXR']-.5)<.001
        step=float(q['TIMEDEL']);assert .5<step*86400<1900.
        wcs=WCS(f[2].header,naxis=2)
        x,y=map(float,wcs.world_to_pixel_values(j['ra'],j['dec']))
        assert max(abs(x-7),abs(y-7))<1.65
        data={k:np.array(f[1].data[k])for k in ['TIME','TIMECORR','QUALITY','FLUX','FLUX_ERR','CADENCENO']}
        assert data['FLUX'].shape[1:]==(15,15)
        hashes={k:digest(v.tobytes())for k,v in data.items()}
        hashes['wcs']=digest(wcs.to_header().tostring().encode())
        data['epoch']=addtime(data['TIME'],data['TIMECORR'],j['ra'],j['dec'])
        ok=(data['QUALITY']==0)&np.isfinite(data['epoch'])
        assert (np.diff(data['epoch'][ok])>0.).all()
        return data,wcs,dict(physical=hashes,cadence_days=step,quality0=int(sum(ok)),samples=len(ok),center=[x,y],sha256=digest(buf))
def acquire(j,lock,h):
    assert j in lock['jobs']
    assert_job(j,lock['group'])
    f,r=paths(j)
    if r.exists():
        m=json.loads(r.read_bytes())
        assert m['lock']==h and m['job']==j and m['start']>lock['utc']
        if not m.get('failure'):
            assert dig(f)==m['sha256']
            return m
    assert not f.exists(),str(f)
    start=stamp();assert start>lock['utc']
    failures=[]
    for attempt in range(3):
        try:
            q=session().get(j['pixels'],timeout=(15,150))
            if q.status_code in [400,404,429,403]:
                failures.append(dict(status=q.status_code,body=digest(q.content)))
                break
            q.raise_for_status()
            if q.content[:2]!=b'PK':
                failures.append(dict(status=q.status_code,body=digest(q.content),info='not a cutout'))
                break
            with zipfile.ZipFile(io.BytesIO(q.content))as z:
                name,=z.namelist()
                b=z.read(name)
            _,_,info=parse(b,j)
            m=dict(start=start,end=stamp(),lock=h,job=j,name=name,bytes=len(b),attempts=failures,**info)
            save(f,b);save(r,canonical(m))
            print(j['tic'],j['sector'],m['quality0'],m['sha256'][:12],flush=True)
            return m
        except Exception as e:
            failures.append(dict(kind=type(e).__name__,description=str(e)[:130]))
            if attempt<2:time.sleep(1.5*(attempt+1))
    m=dict(start=start,end=stamp(),lock=h,job=j,failure=failures)
    save(r,canonical(m));print('gap',j['tic'],j['sector'],failures,flush=True);return m
def retrieve(name,h):
    a,h=validate(name,h)
    folder=BRANCH/name
    file=folder/'visits.json'
    if file.exists():raise ValueError('Visit ledger already recorded')
    started=stamp()
    with ThreadPoolExecutor(2)as pool:rows=list(pool.map(lambda j:acquire(j,a,h),a['jobs']))
    write_exact(file,canonical(dict(start=started,end=stamp(),lock=h,visits=rows)))
    print('successful',sum('failure'not in m for m in rows),len(rows),flush=True)
def series(m,restore=False):
    j=m['job'];f,p=paths(j)
    if not f.exists() and restore:
        r=session().get(j['pixels'],timeout=(15,170));r.raise_for_status()
        with zipfile.ZipFile(io.BytesIO(r.content))as z:
            fn,=z.namelist();buf=z.read(fn)
        _,_,info=parse(buf,j)
        assert info['physical']==m['physical'] and info['cadence_days']==m['cadence_days']
        save(f,buf)
    buf=f.read_bytes();v,wcs,info=parse(buf,j)
    assert info['physical']==m['physical'] and info['cadence_days']==m['cadence_days']
    assert np.allclose(info['center'],m['center'],rtol=0,atol=1.e-6)
    x,stars=positions(j["tic"])
    d,stats=phot.psf_extraction(j,x,m,v,wcs,assert_job(j,j["role"]),stars)
    return d,stats
def extract(name,h,restore=False):
    a,h=validate(name,h);root=BRANCH/name
    doc=json.loads((root/'visits.json').read_bytes())
    assert doc['lock']==h and [m['job']for m in doc['visits']]==a['jobs']
    stats=[]
    for m in doc['visits']:
        assert m['lock']==h and m['start']>a['utc']
        if m.get('failure'):continue
        j=m['job']
        if m['quality0']<300:
            stats.append(dict(tic=j['tic'],sector=j['sector'],unusable='quality'))
            continue
        try:
            d,report=series(m,restore)
        except ValueError as e:
            if str(e)not in ['invalid response','Coverage']:raise
            stats.append(dict(tic=j['tic'],sector=j['sector'],unusable=str(e)))
            continue
        b=io.BytesIO()
        np.savez_compressed(b,**{k:d[k]for k in ['t','prf','small','static','exp','cadence','index','sky','motion_x','motion_y']})
        dest=root/'flux'/f"{j['tic']}_{j['sector']}.npz"
        if dest.exists():
            with np.load(dest)as z:
                for k in z.files:assert np.allclose(d[k],z[k],rtol=0,atol=1.e-9,equal_nan=True),k
        else:save(dest,b.getvalue())
        report.update(hash=dig(dest))
        stats.append(report)
        print(j['tic'],j['sector'],report['scatter_ppm'],round(report['medians'][0]/report['predicted_rate'],3),flush=True)
    if (root/'photometry.json').exists():
        old=json.loads((root/'photometry.json').read_bytes())
        assert len(old)==len(stats)
        for x,y in zip(old,stats):
            assert (x['tic'],x['sector'],x.get('hash'))==(y['tic'],y['sector'],y.get('hash'))
    else:write_exact(root/'photometry.json',canonical(stats))
if __name__=='__main__':
    cmd,name,h=sys.argv[1:4]
    if cmd=='retrieve':retrieve(name,h)
    elif cmd=='extract':extract(name,h)
    elif cmd=='restore':extract(name,h,True)
    elif cmd=='verify':print(validate(name,h)[1])

