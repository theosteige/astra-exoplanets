"""Read only three EPIC 211642289 C16 products after independent release."""
import argparse,io,gzip,json,math,shutil
from pathlib import Path
import numpy as np
from astropy.io import fits
from scipy.spatial import cKDTree
from r289_predict import EPIC,TEST,LOCK,PLAN,pack,pin,sha,stamp,CLOCKS
from r289_register import permit,sources
from r289_score import classify,posterior,PRODUCTS,SIGNS
from acquire import session,A,paths,retrieve
from everest_prefix import prefix
from search import series


def obtain(label,doc,online):
    assert doc['epic']==EPIC and doc['campaign']==16 and label in PRODUCTS and doc['sources']==sources()
    addr=doc['sources'][label]
    dir_=A/'test'
    if label=='K2SFF':
        if not online and not all(p.exists()for p in paths(EPIC,16,'test')):raise FileNotFoundError(label)
        b,m=retrieve(EPIC,16,'test',verifier=lambda e,c:e==EPIC and c==16)
        assert m['epic']==EPIC and m['camp']==16 and m['mode']=='test'
        assert m['url'].split('/')[-1]==addr.split('/')[-1]and b.startswith(b'BJD - 2454833')
        return b,m
    path=dir_/f'{EPIC}_{"ever"if label=="FCOR"else"pdc"}16.fits.gz'
    note=path.with_suffix('.json')
    if path.exists()or note.exists():
        b=gzip.decompress(path.read_bytes())
        m=json.loads(note.read_bytes())
        assert m['epic']==EPIC and m['campaign']==16 and m['source']==label and m['primary']==addr
        assert len(b)==m['size'] and sha(b)==m['sha256']
        return b,m
    if not online:raise FileNotFoundError(path)
    first=label=='FCOR'
    headers={'Accept-Encoding':'identity'}
    if first:headers['Range']='bytes=0-749999'
    mirror=addr.replace('https://archive.stsci.edu/hlsps/','https://mast.stsci.edu/api/v0.1/Download/file/?uri=mast:HLSP/').replace(
        'https://archive.stsci.edu/missions/k2/','https://mast.stsci.edu/api/v0.1/Download/file/?uri=mast:K2/')
    failures=[]
    for url in (addr,mirror):
        start=stamp()
        try:
            with session().get(url,headers=headers,stream=True,timeout=(12,55))as req:
                req.raise_for_status()
                if req.status_code==206:assert req.headers['Content-Range'].startswith('bytes 0-')
                raw=req.raw.read(750000 if first else 1500000)
                b=prefix(raw)if first else raw
                assert b.startswith(b'SIMPLE')and len(b)%2880==0
                m=dict(epic=EPIC,campaign=16,source=label,primary=addr,url=req.url,status=req.status_code,
                       sha256=sha(b),size=len(b),first_table_only=first,start_utc=start,end_utc=stamp(),failures=failures)
        except Exception as exc:
            failures.append(dict(url=url,start_utc=start,end_utc=stamp(),error=type(exc).__name__))
            continue
        pin(path,gzip.compress(b,mtime=0));pin(note,pack(m))
        return b,m
    raise RuntimeError(str(failures))


def extract(b,label):
    assert label in PRODUCTS
    if label=='K2SFF':
        t,y=series(b)
        return t,y,None
    with fits.open(io.BytesIO(b),memmap=False)as f:
        a,w,v=f[0].header,f[1].header,f[1].data
        if a.get('KEPLERID'):assert int(a['KEPLERID'])==EPIC
        if a.get('CAMPAIGN'):assert int(a['CAMPAIGN'])==16
        assert int(w['BJDREFI'])==2454833 and w['TIMESYS']=='TDB'
        flux,quality=('FCOR','QUALITY')if label=='FCOR'else('PDCSAP_FLUX','SAP_QUALITY')
        t=v['TIME'].astype(float)
        y=v[flux].astype(float);q=v[quality].astype(int)
        valid=np.isfinite(t+y)&(y>0.)
        assert sum(valid&(q==0))>500
        ref=np.median(y[valid&(q==0)])
        return t,np.where(valid,(y/ref-1.)*1.e6,np.nan),q


def align(streams):
    assert set(streams)==set(PRODUCTS)
    t,y,q=streams['PDC']
    valid=np.isfinite(t)
    t,y,q=t[valid],y[valid],q[valid]
    assert np.all(np.diff(t)>0.)and 3250.<t[0]<t[-1]<3350.
    def join(label):
        a,v,m=streams[label]
        k=np.isfinite(a)
        offset,j=cKDTree(a[k,None]).query(t[:,None])
        present=offset<.0001
        assert len(np.unique(j[present]))==present.sum()
        flux=np.where(present,v[k][j],np.nan)
        flags=None if m is None else np.where(present,m[k][j],2**30)
        return flux,flags
    z,flags=join('FCOR');u,_=join('K2SFF')
    gaps=.5*(t[1:]+t[:-1])[np.diff(t)>.03065]
    refs=np.r_[t[(q&(32768|524288|1048576))!=0],gaps]
    clean=(q==0)&(flags==0)
    groups={}
    for label,f in [('FCOR',z),('K2SFF',u),('PDC',y)]:
        good=clean&np.isfinite(f)
        assert sum(good)>500
        groups[label]=t[good],f[good],refs
    return groups


def compare(actual,expected):
    if isinstance(expected,dict):
        assert set(actual)==set(expected)
        for k in expected:compare(actual[k],expected[k])
    elif isinstance(expected,list):
        assert len(actual)==len(expected)
        for a,b in zip(actual,expected):compare(a,b)
    elif isinstance(expected,float):
        assert math.isclose(actual,expected,abs_tol=1.e-6,rel_tol=1.e-7),(actual,expected)
    else:assert actual==expected,(actual,expected)


def run(digest,online):
    reg=permit(digest,online=online)
    authorization=(TEST/'authorization.json').read_bytes()
    allowed=json.loads(authorization)
    assert allowed['epic']==EPIC and allowed['campaign']==16 and allowed['authorized']is True
    assert allowed['seal']==digest and allowed['registration']==sha(PLAN.read_bytes())
    assert len(allowed['commit'])==40 and int(allowed['commit'],16)>0
    assert allowed['remote_utc']and allowed['released_utc']and allowed['literature_cleared']is True
    log={};data={};begin=stamp()
    for label in PRODUCTS:
        if online and shutil.disk_usage('.').free<10*1024**3+3*10**6:raise RuntimeError('Free space below limit')
        start=stamp()
        b,receipt=obtain(label,reg,online)
        assert sha(b)==receipt['sha256']
        log[label]=dict(start_utc=start,end_utc=stamp(),receipt=receipt)
        data[label]=extract(b,label)
    result=classify(align(data),posterior())
    record=dict(epic=EPIC,campaign=16,seal=digest,authorization=sha(authorization),**result)
    file=TEST/'verdict.json'
    if file.exists():
        saved=json.loads(file.read_bytes())
        for k,v in record.items():compare(v,saved[k])
        for k,s in log.items():assert s['receipt']['sha256']==saved['inputs'][k]['receipt']['sha256']
    else:
        pin(file,pack(dict(**record,inputs=log,started=begin,completed=stamp())))
    print(result['verdict'],sha(file.read_bytes()),flush=True)
    for k in CLOCKS:
        base,branch=k.split('_')
        q=result['scores']['FCOR']
        z=q['phase'][k]['dip'];a=q['local'][base]['line']['dip']
        group=result['criteria']['dip'][k]
        print(k,'z',z['z'],'family',z['family'],'log ratio',a[branch],'gap',group['log_gap'],'significant',group['signal'])


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('seal')
    parser.add_argument('--retrieve',action='store_true')
    args=parser.parse_args()
    run(args.seal,args.retrieve)
