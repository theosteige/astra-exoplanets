"""Download only EVEREST v2 light-curve HDUs of sealed K2 discovery IDs."""
from pathlib import Path
from types import SimpleNamespace
from functools import lru_cache
from concurrent.futures import ThreadPoolExecutor
import csv
import io
import json
import sys
import time
from collections import Counter
import numpy as np
from astropy.io import fits

from acquire import A, D, sha, stamp, write, retrieve
from acquire_ext import LOCKS, ext_sample, obtain
import everest_fetch as earlier
from everest_prefix import url
from nearby_fetch import request
from search import series
from precision_catalog import OUT, SRC
from nearby_catalog import pin

STORE=A/'precision'
ACTIVE=None


def authorize(seal):
    global ACTIVE
    if not __debug__:
        raise RuntimeError('Use Python without -O')
    p=OUT/'split.json'
    if sha(p.read_bytes())!=seal:
        raise ValueError('Supply the externally confirmed split SHA-256')
    m=json.loads(p.read_bytes())
    assert m['parent']==LOCKS['external']
    for name,h in m['files'].items():
        if sha(Path(name).read_bytes())!=h:
            raise ValueError('Sealed input changed: '+name)
    ACTIVE=seal
    return m


def read_rows(f):
    with f.open() as stream:
        return list(csv.DictReader(stream))


@lru_cache()
def roster():
    if not ACTIVE:
        raise RuntimeError('No externally supplied seal')
    science=ext_sample('external')
    old=earlier.roster()
    rows={}
    for lab,f in [(False,'sample.csv'),(True,'controls.csv')]:
        for raw in read_rows(OUT/f):
            e=int(raw['epic'])
            c=int(raw['train'])
            parent=old[e] if lab else science[e]
            assert e not in rows and c==parent.train[0] and c not in (101,111)
            if lab:
                assert parent.control==raw['control'] and raw['science_role']=='positive_control_only'
            else:
                expected={10:102,11:112}.get(parent.camp,parent.camp)
                assert c==expected and len(parent.train)==1 and parent.test==raw['test']
                assert raw['science_role']=='exploratory_K2_discovery' and parent.known=='False'
                assert str(parent.tid)==raw['tid'] and e not in (247458708,234047086)
            attrs=vars(parent).copy()
            for k in ('pmin','pmax','r','mass','t','lum','prv','prg','pmg','pem','dur_h'):
                attrs[k]=float(raw[k])
            attrs['train']=(c,)
            attrs['test']=() if lab or c not in (102,112) else (c-1,)
            attrs['control']=raw['control'] if lab else ''
            attrs['role']=raw['science_role']
            rows[e]=SimpleNamespace(**attrs)
    target=json.loads((OUT/'split.json').read_bytes())
    assert len(rows)==target['science']+target['controls']
    return rows


@lru_cache()
def known_hashes():
    books={}
    for label,ref,code in [('control_fcor',D/'everest/receipts.csv','camp'),
                           ('control_sff',D/'inputs.csv','code'),
                           ('science_sff',SRC/'inputs.csv','code')]:
        books[label]={(int(z['epic']),int(z[code])):z['sha256']for z in read_rows(ref)}
    return books


def allowed(e,c):
    r=roster()[e]
    if r.train!=(c,) or c in r.test or c in (101,111):
        raise ValueError('Wrong visit or outside the assigned discovery split')
    return r


def source(e,c):
    r=allowed(e,c)
    if r.control:
        f,m=earlier.source(e,c)
        assert m['sha256']==known_hashes()['control_fcor'][e,c]
        return f,dict(m,status='available',cache=m['npz'])
    u=url(e,c)
    f=STORE/f'{e}_{c}.npz'
    rec=f.with_suffix('.json')
    if rec.is_file():
        m=json.loads(rec.read_bytes())
        assert (m['epic'],m['camp'],m['url'],m['seal'])==(e,c,u,ACTIVE)
        if m['status']=='available' and sha(f.read_bytes())!=m['cache']:
            raise ValueError('Changed cached product')
        return f,m
    started=stamp()
    b=request(u,True,c)
    m=dict(epic=e,camp=c,url=u,started=started,utc=stamp(),seal=ACTIVE,status='HTTP_404',
           sha256='',cache='',size=0,n=0)
    if b is not None:
        m.update(size=len(b),sha256=sha(b))
        with fits.open(io.BytesIO(b),memmap=False) as h:
            header,ext=h[0].header,h[1].header
            assert int(header['KEPLERID'])==e and int(header['CAMPAIGN'])==c
            assert ext['TIMESYS']=='TDB' and ext['BJDREFI']==2454833
            z=h[1].data
            t,y,q=z['TIME'].astype(float), z['FCOR'].astype(float), z['QUALITY'].astype(np.int32)
            good=np.isfinite(t)&np.isfinite(y)&(y>0)
            t,y,q=t[good],y[good],q[good]
            m['n']=len(t)
            if len(t)<=250:
                m['status']='insufficient_finite_flux'
            elif np.any(np.diff(t)<=0):
                m['status']='nonmonotone_time'
            else:
                w=io.BytesIO()
                np.savez_compressed(w,t=t,f=y,q=q)
                value=w.getvalue()
                write(f,value)
                m.update(cache=sha(value),status='available')
    write(rec,(json.dumps(m)+'\n').encode())
    return f,m


def curves(e):
    c=roster()[e].train[0]
    p,m=source(e,c)
    assert m['status']=='available'
    with np.load(p,allow_pickle=False)as z:
        keep=(z['q']&1130799)==0
        t,y=z['t'][keep],z['f'][keep]
    if len(t):
        yield c,t,(y/np.median(y)-1.)*1.e6,m


def sff(e):
    c=roster()[e].train[0]
    r=allowed(e,c)
    if r.control:
        b,m=retrieve(e,c)
        kind='control_sff'
    else:
        b,m=obtain('external',e)
        kind='science_sff'
    if sha(b)!=known_hashes()[kind][e,c] or sha(b)!=m['sha256']:
        raise ValueError('K2SFF input differs from the frozen discovery product')
    val=series(b)
    if val is not None:
        yield c,*val,m


def get_one(e):
    r=roster()[e]
    c=r.train[0]
    for attempt in range(3):
        try:
            f,m=source(e,c)
            return dict(epic=e,train=c,role=r.role,status=m['status'],url=m['url'],
                        sha256=m['sha256'],size=m['size'],n=m['n'],utc=m['utc'],
                        started=m.get('started','prior'),cache=m.get('cache',''))
        except Exception as error:
            print('attempt',e,c,attempt+1,repr(error)[:170],flush=True)
            if attempt==2:
                raise


def fetch():
    r=roster()
    statuses=Counter()
    rows=[]
    start=time.monotonic()
    with ThreadPoolExecutor(max_workers=2) as pool:
        for i,item in enumerate(pool.map(get_one,list(r)),1):
            rows.append(item)
            statuses[item['status']]+=1
            if i<3 or not i%25 or i==len(r):
                print(stamp(),i,len(r),statuses,round(time.monotonic()-start,1),flush=True)
    receipt=OUT/'receipts.csv'
    if receipt.is_file():
        prior=read_rows(receipt)
        assert len(prior)==len(rows)
        for x,y in zip(prior,rows):
            for k in ('epic','train','role','url','status','sha256','size','n'):
                assert x[k]==str(y[k]), (y['epic'],k)
    else:
        b=io.StringIO()
        w=csv.DictWriter(b,list(rows[0]),lineterminator='\n')
        w.writeheader()
        w.writerows(rows)
        pin(receipt,b.getvalue().encode())


if __name__=='__main__':
    authorize(sys.argv[1])
    fetch()
