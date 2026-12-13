"""Download only discovery visits. Never opens a K2 or TESS reserve or a CHEOPS visit."""
import csv, sys, os, io, hashlib, shutil, json, gzip, time, argparse
from pathlib import Path
from types import SimpleNamespace
from functools import lru_cache
from concurrent.futures import ThreadPoolExecutor
from collections import Counter
import numpy as np
from astropy.io import fits
os.environ.setdefault('P','previous')
from acquire import session, get_one, check_hdu
from kb_inventory import read, digest, now, OUT as K
LOCK='725c9cad353c6600711936525ff8e2c85584dbb2f1f41ff458b5886587a3d1df'
RAW=K/'raw'
def sha(b):return hashlib.sha256(b).hexdigest()
def put(path,b):
    path.parent.mkdir(exist_ok=True,parents=True)
    tmp=path.with_suffix(path.suffix+'.part')
    tmp.write_bytes(b);tmp.replace(path)
@lru_cache(None)
def roster():
    p=K/'roster.json'
    if digest(p)!=LOCK:raise ValueError('unrecognized allocation')
    for fn,h in json.loads(p.read_bytes())['files'].items():
        if digest(fn)!=h:raise ValueError('roster dependency changed '+fn)
    k2={(int(r['epic']),int(r['product'])):r for r in read(K/'k2.csv') if r['role']=='discovery'}
    tess={(int(r['tic']),int(r['sector'])):r for r in read(K/'tess.csv') if r['role']=='discovery'}
    st={int(r['epic']):r for r in read(K/'stars.csv')}
    return st,k2,tess

def urlset(e,c,kind):
    d=f'{e:09d}';pr=f'c{c:02d}'
    if kind=='sff':
        suffix=f'k2sff/{pr}/{d[:4]}00000/{d[4:]}/hlsp_k2sff_k2_lightcurve_{e}-{pr}_kepler_v1_llc-default-aper.txt'
        return ['https://archive.stsci.edu/hlsps/'+suffix,'https://mast.stsci.edu/api/v0.1/Download/file/?uri=mast:HLSP/'+suffix]
    if kind!='pdc':raise ValueError(kind)
    name=f'ktwo{e}-{pr}_llc.fits'
    return [f'https://archive.stsci.edu/missions/k2/lightcurves/c{c}/{d[:4]}00000/{d[4:6]}000/{name}',f'https://mast.stsci.edu/api/v0.1/Download/file/?uri=mast:K2/url/missions/k2/lightcurves/c{c}/{d[:4]}00000/{d[4:6]}000/{name}']
def decode(e,c,kind,b):
    if kind=='sff':
        if len(b)>500000 or not b.startswith(b'BJD - 2454833, Corrected Flux'):raise ValueError('unexpected K2SFF header')
        x=np.loadtxt(io.BytesIO(b),skiprows=1,delimiter=',',usecols=(0,1),ndmin=2)
        if len(x)<150 or not np.all(np.isfinite(x[:,0])):raise ValueError('short K2SFF')
        return gzip.compress(b,compresslevel=3,mtime=0),dict(n=len(x),start=float(x[0,0]-2167),end=float(x[-1,0]-2167))
    with fits.open(io.BytesIO(b),memmap=False)as hd:
        h,a=hd[0].header,hd[1].header
        if int(h['KEPLERID'])!=e or int(h['CAMPAIGN'])not in {c,c//10 if c>99 else c}:raise ValueError('identity mismatch')
        if int(a['BJDREFI'])!=2454833 or a['TIMESYS'].upper()!='TDB':raise ValueError('time system')
        for j in hd:
            if 'CHECKSUM'in j.header and not check_hdu(j,b):raise ValueError('HDU checksum')
        data=hd[1].data
        cols={k:np.array(data[k],copy=True)for k in 'TIME PDCSAP_FLUX PDCSAP_FLUX_ERR SAP_FLUX SAP_QUALITY POS_CORR1 POS_CORR2 MOM_CENTR1 MOM_CENTR2'.split()if k in data.names}
        raw=io.BytesIO();np.savez_compressed(raw,**cols)
        if len(cols['TIME'])<150:raise ValueError('short PDC')
        return raw.getvalue(),dict(n=len(cols['TIME']),channel=h.get('CHANNEL'),crowd=a.get('CROWDSAP'),start=float(np.nanmin(cols['TIME'])-2167),end=float(np.nanmax(cols['TIME'])-2167))
def check_space():
    if shutil.disk_usage('.').free<15*(2**30):raise RuntimeError('maintain disk reserve')
def k2_paths(e,c,kind):
    if (e,c)not in roster()[1]:raise ValueError('unallocated K2 visit')
    return RAW/kind/f'{e}_c{c}.json',RAW/kind/f'{e}_c{c}.{("txt.gz" if kind=="sff" else "npz")}'
def k2(e,c,kind):
    m,p=k2_paths(e,c,kind)
    if m.exists()and p.exists():
        meta=json.loads(m.read_bytes())
        if meta['lock']!=LOCK or meta['extract']!=digest(p):raise ValueError('cache digest')
        return 'local'
    check_space()
    for u in urlset(e,c,kind):
        try:
            response=session().get(u,timeout=(9,32));response.raise_for_status()
            b=response.content;raw,aux=decode(e,c,kind,b)
            rec=dict(epic=e,campaign=c,method=kind,lock=LOCK,utc=now(),url=response.url,sha256=sha(b),bytes=len(b),extract=sha(raw),**aux)
            put(p,raw);put(m,json.dumps(rec,indent=2).encode());return 'ok'
        except Exception as err:last=f'{type(err).__name__} {err!s}'[:150]
    raise RuntimeError(last)
def tess_base(t,s,previous=True):
    if (t,s)not in roster()[2]:raise ValueError('unallocated TESS visit')
    p=RAW/'tess'/str(t)/f'{s:03d}.npz'
    if previous:
        for d in ['observations','supplemental','tglc_data','deeper/native','late/native']:
            prior=Path(d)/str(t)/p.name
            if prior.exists()and prior.with_suffix('.json').exists():return prior
    return p
def tess(t,s):
    p=tess_base(t,s)
    if p.exists():
        meta=json.loads(p.with_suffix('.json').read_bytes())
        if meta['tic']!=t or meta['sector']!=s or digest(p)!=meta['extracted_sha']:raise ValueError('TESS digest')
        return 'local'
    check_space()
    x=SimpleNamespace(**roster()[2][t,s]);x.discovery=True
    return get_one(x,RAW/'tess')
def work(args):
    kind,a,b=args
    try:
        return tess(a,b) if kind=='tess' else k2(a,b,kind)
    except Exception as err:
        print('failed',kind,a,b,str(err)[:180],flush=True);return 'failed'
def order():
    st,k,t=roster()
    plan=sorted(st,key=lambda e:(float(st[e]['pmin'])>40,not st[e]['k2_test'],st[e]['space_test']!='True',st[e]['status']!='CONFIRMED',float(st[e]['pmin'])))
    return plan
def jobs(what,lo,hi):
    st,k,t=roster()
    for ep in order()[lo:hi]:
        for e,c in k:
            if e==ep:
                for kind in ('sff','pdc'):
                    if what in ('all','k2',kind):yield(kind,e,c)
        if what in ('all','tess'):
            for q,s in t:
                if q==int(st[ep]['tic']):yield('tess',q,s)
def run():
    p=argparse.ArgumentParser()
    p.add_argument('kind',choices=['all','k2','sff','pdc','tess'])
    p.add_argument('--lo',type=int,default=0);p.add_argument('--hi',type=int,default=278)
    p.add_argument('--workers',type=int,default=2,choices=[1,2])
    a=p.parse_args();st,k,t=roster()
    tasks=list(jobs(a.kind,a.lo,a.hi));tot=Counter()
    print('start',now(),len(tasks),LOCK,flush=True)
    with ThreadPoolExecutor(a.workers)as pool:
        for i,(job,status)in enumerate(zip(tasks,pool.map(work,tasks)),1):
            tot[job[0],status]+=1
            if i<9 or i%25==0 or i==len(tasks):print(now(),i,len(tasks),job,status,dict(tot),flush=True)
if __name__=='__main__':run()
