"""Adjudicate the sole authorized K2 C17 test after separate external release."""
import argparse
import json,gzip,shutil,math,io
import numpy as np
from astropy.io import fits
from acquire import A,sha,stamp,session,paths,retrieve,write
from search import series
from everest_prefix import prefix
from recurrence_register import permit,EPIC,TEST,pack,SOURCES,pin
from recurrence_flags import OUTLIER
from recurrence_score import templates,bank,adjudicate,thresholds,P

PRODUCTS=('FCOR','SFF')


def archive(tag,doc,online):
    if doc['epic']!=EPIC or doc['campaign']!=17 or tag not in PRODUCTS:raise ValueError('Unexpected test')
    u=doc['sources'][tag]
    assert u==SOURCES[tag]
    if tag=='SFF':
        if not online and not all(p.exists()for p in paths(EPIC,17,'test')):raise ValueError('Missing SFF')
        b,m=retrieve(EPIC,17,'test',verifier=lambda e,c:e==EPIC and c==17)
        assert int(m['epic'])==EPIC and int(m['camp'])==17 and m['mode']=='test'
        return b,m
    f=A/'test'/f'{EPIC}_ever17.fits.gz'
    meta=f.with_suffix('.json')
    if f.exists()and meta.exists():
        b=gzip.decompress(f.read_bytes());q=json.loads(meta.read_bytes())
        assert q['epic']==EPIC and q['campaign']==17 and q['primary']==u and sha(b)==q['sha256']
        return b,q
    if not online:raise FileNotFoundError('Missing EVEREST')
    alt=u.replace('https://archive.stsci.edu/hlsps/','https://mast.stsci.edu/api/v0.1/Download/file/?uri=mast:HLSP/')
    attempts=[]
    for url in (u,alt):
        begin=stamp()
        try:
            with session().get(url,headers={'Range':'bytes=0-749999','Accept-Encoding':'identity'},
                               timeout=(12,45),stream=True)as r:
                r.raise_for_status()
                if r.status_code==206:assert r.headers['Content-Range'].startswith('bytes 0-')
                b=prefix(r.raw.read(750000))
                assert b.startswith(b'SIMPLE')and len(b)%2880==0
                q=dict(epic=EPIC,campaign=17,source=tag,primary=u,url=r.url,status=r.status_code,
                       sha256=sha(b),size=len(b),first_table_only=True,started=begin,time=stamp(),attempts=attempts)
            pin(f,gzip.compress(b,mtime=0));pin(meta,pack(q))
            return b,q
        except Exception as exc:
            attempts.append(dict(url=url,started=begin,utc=stamp(),error=type(exc).__name__))
    raise RuntimeError('EVEREST unavailable '+str(attempts))


def parse(tag,raw):
    if tag=='SFF':
        t,y=series(raw)
        return {'SFF':(t,y)}
    if tag!='FCOR':raise ValueError('Invalid reduction')
    with fits.open(io.BytesIO(raw),memmap=False)as h:
        header=h[0].header;v=h[1].data
        if 'KEPLERID'in header:assert int(header['KEPLERID'])==EPIC
        if 'CAMPAIGN'in header:assert int(header['CAMPAIGN'])==17
        t=v['TIME'].astype(float);f=v['FCOR'].astype(float);q=v['QUALITY'].astype(int)
        active=np.isfinite(t+f)&(f>0.)
        clear=active&(q==0);valid=active&((q==0)|(q==OUTLIER))
        assert clear.sum()>500
        y=(f/np.median(f[clear])-1.)*1.e6
        return {'FCOR':(t[valid],y[valid]),'clean':(t[clear],y[clear])}


def evaluate(series,anchor=0.):
    assert set(series)=={'FCOR','clean','SFF'}
    models=templates();scores={}
    for k,(t,y)in series.items():
        if len(t)<500 or np.ptp(t)<31.:raise ValueError('Inadequate campaign')
        if anchor==0.:assert t.min()>3335 and t.max()<3420
        prof=bank((t,y),models,anchor,.5*P)
        x=adjudicate(prof,models)
        scores[k]=dict(**x,cadences=len(t),first_bkjd=t[0],last_bkjd=t[-1])
    primary=thresholds(scores['FCOR'],scores['SFF'])
    stress=thresholds(scores['clean'],scores['SFF'])
    return dict(**primary,clean_mask=stress,scores=scores)


def compare(a,b):
    if isinstance(b,dict):
        assert set(a)==set(b)
        for k in b:compare(a[k],b[k])
    elif isinstance(b,list):
        assert len(a)==len(b)
        for x,y in zip(a,b):compare(x,y)
    elif isinstance(b,float):
        assert math.isclose(a,b,abs_tol=1.e-6,rel_tol=1.e-7),(a,b)
    else:assert a==b,(a,b)


def run(digest,online=False):
    doc=permit(digest,online)
    if online and shutil.disk_usage('.').free < 13.25*1024**3+3000000:
        raise RuntimeError('Insufficient space for retrieval')
    began=stamp();data={};records={}
    for tag in PRODUCTS:
        b,q=archive(tag,doc,online)
        assert sha(b)==q['sha256']
        data.update(parse(tag,b));records[tag]=q
    result=evaluate(data)
    info=dict(epic=EPIC,campaign=17,seal=digest,**result)
    path=TEST/'verdict.json'
    if path.exists():
        out=json.loads(path.read_bytes())
        for k,v in info.items():compare(v,out[k])
        for k,v in records.items():assert v['sha256']==out['sources'][k]['sha256']
    else:
        pin(path,pack(dict(**info,started=began,utc=stamp(),sources=records)))
    print(EPIC,result['outcome'],result['gates'],'SHA-256',sha(path.read_bytes()))
    for label,x in result['scores'].items():
        print(label,{k:round(float(v),5)for k,v in x['dip'].items()if k!='diagnostics'},
              'rise',round(float(x['rise']['mixture']),4))
    print('zero mask',result['clean_mask'])


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('digest')
    p.add_argument('--retrieve',action='store_true')
    a=p.parse_args()
    run(a.digest,a.retrieve)
