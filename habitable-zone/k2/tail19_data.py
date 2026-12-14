"""Retrieve the assigned discovery pairs only, with one frozen provenance ledger."""
from pathlib import Path
from types import SimpleNamespace
from functools import lru_cache
import csv,io,json,sys,time,shutil
import numpy as np
import pandas as pd
from astropy.io import fits
from acquire import A,D,sha,stamp,session,product,retrieve
from everest_prefix import prefix,url
from everest_fetch import roster as old,source
from nearby_catalog import pin
from search import series,CAD
from coherent_data import scale
from coherent_kernel import phase
from tail19_plan import DEST,CONTROLS,SPECIAL

ARCH=A/'tail19'
FOLD=Path('findings/tail19')
SCOPE=None
RAW_LIMIT=27*1024**2
INNERS=((4.27065,2061.586,1.392/24.),(7.64309,2067.5155,1.296/24.))
WINDOW={2:(2050,2160),12:(2885,3015),15:(3090,3260)}


def authorize(digest):
    global SCOPE
    if not __debug__:raise ValueError('Assertions required')
    b=(DEST/'split.json').read_bytes()
    if sha(b)!=digest:raise ValueError('Expected the signed selection digest')
    x=json.loads(b)
    for name,v in x['files'].items():
        if sha(Path(name).read_bytes())!=v:raise ValueError('Changed file '+name)
    SCOPE=digest
    return x


@lru_cache()
def assigned():
    if not SCOPE:raise ValueError('Verify the signed discovery design first')
    df=pd.read_csv(DEST/'sample.csv',dtype={'Gaia':str})
    fields=pd.read_csv(DEST/'fields.csv',dtype={'Gaia':str,'ref_source_id':str})
    assert df.epic.is_unique and fields.epic.is_unique and set(df.epic)==set(fields.epic)
    x=df[df.epic.isin(fields[fields.ref_matched].epic)]
    assert len(df)==152 and len(x)==145 and x.tid.is_unique
    assert set(x[x.scope=='directed'].epic)==set(SPECIAL)
    assert set(x.external_use)=={'forbidden'} and not x.overlap.any()
    products=pd.read_csv(DEST/'products.csv')
    assert len(products)==156 and products.epic.is_unique
    codes={int(k):int(c)for k,c in zip(x.epic,x.train)}
    known=old();work={}
    for e,c in [*CONTROLS.items(),*codes.items()]:
        v=products[products.epic==e].iloc[0]
        assert c==v.campaign and v.FCOR==url(e,c)
        assert v.SFF=='https://archive.stsci.edu/hlsps/'+product(e,c)
        if e in CONTROLS:
            q=known[e]
            assert v.role=='known_control' and q.control and c in q.train
            r=SimpleNamespace(**vars(q));r.role='positive_control';r.train=(c,)
        else:
            q=x[x.epic==e].iloc[0]
            assert c==SPECIAL.get(e,12) and v.role==q.role=='discovery'
            assert (q.test=='19' if c==12 else q.test=='external')
            r=SimpleNamespace(epic=e,tid=int(q.tid),train=(c,),role='discovery',
                              r=q.r,mass=q.m,t=q.t,lum=q.L,prv=q.prv,prg=q.prg,pmg=q.pmg,
                              pem=q.pem,dur_h=q.hz_hours,snr1=q.snr1)
        work[e]=r,v
    return work


def allowed(e,c):
    if e not in assigned()or assigned()[e][0].train!=(c,)or c==19:raise ValueError('Unassigned pair')
    return assigned()[e]


def parse(b,e,c):
    with fits.open(io.BytesIO(b),memmap=False)as h:
        a,d=h[0].header,h[1].header
        if a.get('KEPLERID'):assert int(a['KEPLERID'])==e
        if a.get('CAMPAIGN'):assert int(a['CAMPAIGN'])==c
        assert d['BJDREFI']==2454833 and d['TIMESYS']=='TDB'
        z=h[1].data;t=z['TIME'].astype(float);f=z['FCOR'].astype(float);q=z['QUALITY'].astype(np.int32)
        good=np.isfinite(t)&np.isfinite(f)&(f>0)
    return t[good],f[good],q[good]


def stage(e,c,online):
    r,v=allowed(e,c)
    if r.role!='discovery':raise ValueError('Use the signed control receipts')
    ARCH.mkdir(exist_ok=True,parents=True)
    p=ARCH/f'{e}_{c}.npz';j=p.with_suffix('.json')
    if p.exists()and j.exists():
        m=json.loads(j.read_bytes())
        assert m['epic']==e and m['campaign']==c and m['seal']==SCOPE and m['archive']==sha(p.read_bytes())
        assert m['url_fcor']==v.FCOR and m['url_sff']==v.SFF
        return p,m
    if not online:raise FileNotFoundError(p)
    if shutil.disk_usage('.').free<12*1024**3+2**20:raise RuntimeError('Storage floor reached')
    started=stamp()
    with session().get(v.FCOR,headers={'Range':'bytes=0-749999','Accept-Encoding':'identity'},
                       stream=True,timeout=(12,50))as response:
        response.raise_for_status()
        if response.status_code==206:assert response.headers['Content-Range'].startswith('bytes 0-')
        b=prefix(response.raw.read(750000))
    t,f,q=parse(b,e,c)
    with session().get(v.SFF,timeout=(12,50))as response:
        response.raise_for_status();s=response.content
    assert len(s)<500000
    u,y=series(s)
    for a in (t,u):
        assert 200<len(a)<5500 and min(np.diff(a))>0. and WINDOW[c][0]<a.min()<a.max()<WINDOW[c][1]
    dest=io.BytesIO()
    np.savez_compressed(dest,t=t,f=f,q=q,s=np.frombuffer(s,np.uint8))
    body=dest.getvalue()
    if sum(x.stat().st_size for x in ARCH.iterdir())+len(body)+4096>RAW_LIMIT:raise RuntimeError('Raw budget reached')
    m=dict(epic=e,campaign=c,seal=SCOPE,start_utc=started,end_utc=stamp(),url_fcor=v.FCOR,url_sff=v.SFF,
           fcor_bytes=len(b),sff_bytes=len(s),fcor_sha=sha(b),sff_sha=sha(s),archive=sha(body))
    pin(p,body);pin(j,(json.dumps(m)+'\n').encode())
    return p,m


def raw(e,c):
    r,v=allowed(e,c)
    if r.role=='positive_control':
        p,m=source(e,c);s,n=retrieve(e,c)
        assert m['sha256']==v.fcor_sha and sha(s)==v.sff_sha and m['url']==v.FCOR
        meta=dict(epic=e,campaign=c,fcor_sha=v.fcor_sha,sff_sha=v.sff_sha,url_fcor=v.FCOR,url_sff=v.SFF)
    else:p,meta=stage(e,c,False)
    with np.load(p,allow_pickle=False)as z:
        t,f,q=z['t'],z['f'],z['q'].astype(int)
        if 's'in z:s=z['s'].tobytes()
    assert sha(s)==meta['sff_sha']
    u,y=series(s)
    return t,f,q,u,y,meta


def mask(t):
    keep=np.ones(len(t),bool)
    for p,e,d in INNERS:keep&=abs(phase(t,p,e))>.84*d+CAD
    return keep


def inputs(e,c):
    r,v=allowed(e,c)
    t,f,q,u,y,m=raw(e,c)
    resets=t[(q&1572864)!=0]
    sel=(q&(1130799|8192|2048))==0
    m['n_mask']=0
    if e==205530323:
        m['n_mask']=int(sum(sel&~mask(t)))
        sel&=mask(t);keep=mask(u);u,y=u[keep],y[keep]
    t,f,q=t[sel],f[sel],q[sel]
    assert min(len(t),len(u))>200 and np.all(np.diff(t)>0)
    f=(f/np.median(f)-1.)*1.e6
    idx=np.clip(np.searchsorted(u,t),1,len(u)-1)
    idx-=abs(t-u[idx-1])<abs(t-u[idx])
    shared=abs(t-u[idx])<.0001
    assert len(set(idx[shared]))==sum(shared)
    mixed=f.copy();mixed[shared]=.75*f[shared]+.25*y[idx[shared]]
    gaps=.5*(t[1:]+t[:-1])[np.diff(t)>1.5*CAD]
    a=[(c,t,f,scale(t,f),np.unique(np.r_[resets,gaps]),q)]
    b=[(c,u,y,scale(u,y))]
    m.update(role=r.role,n_fcor=len(t),n_sff=len(u),n_shared=sum(shared),first=t[0],last=t[-1],
             sigma_fcor=a[0][3],sigma_sff=b[0][3])
    return (t,mixed),a,b,m


def fetch():
    failures=[]
    for j,(e,(r,v))in enumerate(assigned().items(),1):
        c=r.train[0]
        for attempt in range(3):
            try:
                if r.role=='discovery':stage(e,c,True)
                _,_,_,m=inputs(e,c)
                print(stamp(),j,e,c,m['n_fcor'],m['n_sff'],m['n_shared'],flush=True)
                break
            except Exception as ex:
                print('Error',e,c,repr(ex)[:180],flush=True)
                if isinstance(ex,RuntimeError):raise
                if attempt==2:failures.append((e,c))
                else:time.sleep(2.0)
    if failures:raise RuntimeError('Unavailable pairs '+str(failures))


if __name__=='__main__':
    authorize(sys.argv[1])
    if '--retrieve'in sys.argv:fetch()
    else:print('Eligible pairs',len(assigned()))
