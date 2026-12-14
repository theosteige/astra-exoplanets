"""Apply the fixed three-trial test to explicitly released members only."""
import argparse
import gzip
import io
import json
import math
import shutil
from pathlib import Path
import numpy as np
from scipy.spatial import cKDTree
from astropy.io import fits
from acquire import A,sha,stamp,write,session,paths,retrieve
from search import series
from everest_prefix import prefix
from fold_family_register import LOCK,REG,TEST,pack,permit,PRODUCTS,FAMILY
from fold_family_score import load,classify
from nearby_catalog import pin


def acquire_archive(label,doc,online):
    E=doc["epic"]
    if E not in FAMILY:raise RuntimeError("Target is outside registration")
    if label not in PRODUCTS or doc['epic']!=E or doc['campaign']!=16:raise RuntimeError('Invalid target')
    u=doc['sources'][label]
    if label=='SFF':
        if not online and not all(p.exists()for p in paths(E,16,'test')):raise ValueError('No cached SFF')
        b,meta=retrieve(E,16,'test',verifier=lambda e,c:e==doc['epic']and c==doc['campaign'])
        assert meta['epic']==E and meta['camp']==16 and meta['mode']=='test'
        return b,meta
    f=A/'test'/f'{E}_{"ever"if label=="FCOR"else"pdc"}16.fits.gz'
    m=f.with_suffix('.json')
    if f.exists()and m.exists():
        b=gzip.decompress(f.read_bytes())
        q=json.loads(m.read_bytes())
        assert q['epic']==E and q['campaign']==16 and q['source']==label
        assert q['primary']==u and sha(b)==q['sha256'] and len(b)==q['size']
        return b,q
    if not online:raise RuntimeError('Missing local C16 input')
    if shutil.disk_usage('.').free < 13.25*1024**3+2e6:raise RuntimeError('Free space below limit')
    prefix_only=label=='FCOR'
    headers={'Accept-Encoding':'identity'}
    if prefix_only:headers['Range']='bytes=0-749999'
    alt=(u.replace('https://archive.stsci.edu/missions/k2/','https://mast.stsci.edu/api/v0.1/Download/file/?uri=mast:K2/')
          if not prefix_only else u.replace('https://archive.stsci.edu/hlsps/','https://mast.stsci.edu/api/v0.1/Download/file/?uri=mast:HLSP/'))
    tries=[]
    for url in (u,alt):
        started=stamp()
        try:
            with session().get(url,headers=headers,stream=True,timeout=(10,55))as r:
                r.raise_for_status()
                if r.status_code==206:assert r.headers['Content-Range'].startswith('bytes 0-')
                raw=r.raw.read(750000 if prefix_only else 1500000)
                b=prefix(raw)if prefix_only else raw
                assert b.startswith(b'SIMPLE')and len(b)%2880==0
                q=dict(epic=E,campaign=16,source=label,primary=u,url=r.url,status=r.status_code,
                       sha256=sha(b),size=len(b),first_table_only=prefix_only,
                       started=started,time=stamp(),attempts=tries)
            write(f,gzip.compress(b,mtime=0));write(m,pack(q))
            return b,q
        except Exception as exc:
            tries.append(dict(url=url,started=started,time=stamp(),error=type(exc).__name__))
    raise RuntimeError(f'No usable {label} file after {tries}')


def read_archive(b,label,E):
    if E not in FAMILY:raise RuntimeError("Target is outside registration")
    if label=='SFF':
        t,y=series(b)
        return t,y,None
    with fits.open(io.BytesIO(b),memmap=False)as hd:
        h=hd[0].header;w=hd[1].header;v=hd[1].data
        if 'KEPLERID'in h:assert int(h['KEPLERID'])==E
        if 'CAMPAIGN'in h:assert int(h['CAMPAIGN'])==16
        assert int(w['BJDREFI'])==2454833 and w['TIMESYS']=='TDB'
        fcol,qcol=('FCOR','QUALITY')if label=='FCOR'else ('PDCSAP_FLUX','SAP_QUALITY')
        t=v['TIME'].astype(float)
        f=v[fcol].astype(float);q=v[qcol].astype(int)
        good=np.isfinite(t)&(f>0)&np.isfinite(f)&(q==0)
        assert good.sum()>500
        y=np.where((f>0)&np.isfinite(f),(f/np.median(f[good])-1.)*1.e6,np.nan)
        return t,y,q


def align(data):
    t,flux,q=data['PDC']
    ok=np.isfinite(t)
    t,flux,q=t[ok],flux[ok],q[ok]
    assert np.all(np.diff(t)>0)and t.min()>3250 and t.max()<3350
    def align1(label):
        a,f,m=data[label]
        k=np.isfinite(a)
        delta,i=cKDTree(a[k,None]).query(t[:,None])
        valid=delta<.0001
        assert len(np.unique(i[valid]))==valid.sum()
        v=np.where(valid,f[k][i],np.nan)
        flags=None if m is None else np.where(valid,m[k][i],2**30)
        return v,flags
    fc,fq=align1('FCOR')
    sff,_=align1('SFF')
    reset=(q&(32768|524288|1048576))!=0
    gaps=.5*(t[1:]+t[:-1])[np.diff(t)>.03065]
    ref=np.r_[t[reset],gaps]
    ok=(q==0)&(fq==0)
    groups={}
    for label,y in [('FCOR',fc),('PDC',flux),('SFF',sff)]:
        k=ok&np.isfinite(y)
        groups[label]=(t[k],y[k],ref)
    return groups


def compare(actual,expect):
    if isinstance(expect,dict):
        assert set(actual)==set(expect)
        for k in expect:compare(actual[k],expect[k])
    elif isinstance(expect,list):
        assert len(actual)==len(expect)
        for a,b in zip(actual,expect):compare(a,b)
    elif isinstance(expect,float):
        assert math.isclose(actual,expect,abs_tol=1.e-6,rel_tol=1.e-7),(actual,expect)
    else:assert actual==expect,(actual,expect)



def play(digest,epic,online):
    if epic not in FAMILY:raise ValueError('Unexpected target')
    q=permit(digest,online=online)
    case=q['cases'][str(epic)]
    x=load(epic);data={};sources={}
    began=stamp()
    for label in PRODUCTS:
        b,m=acquire_archive(label,case,online)
        assert sha(b)==m['sha256']
        sources[label]=m
        data[label]=read_archive(b,label,epic)
    scores=classify(epic,align(data),x)
    info=dict(campaign=16,seal_sha256=digest,**scores)
    path=TEST/(str(epic)+'_verdict.json')
    if path.exists():
        out=json.loads(path.read_bytes())
        for k,v in info.items():compare(v,out[k])
        for k,v in sources.items():assert v['sha256']==out['sources'][k]['sha256']
    else:
        pin(path,pack(dict(**info,sources=sources,started=began,utc=stamp())))
    print('Test',epic,scores['outcome'],'SHA-256',sha(path.read_bytes()))
    for name,b in scores['scores'].items():
        print(name,'z',round(b['dip']['corrected'],3),'family rank',round(b['dip']['family_rank'],6),
              'reverse',round(b['rise']['corrected'],3),'ln(dip/flat)',round(b['line']['ln_dip'],3),
              scores['assessments'][name])


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('digest')
    parser.add_argument('epic',type=int,choices=list(FAMILY))
    parser.add_argument('--retrieve',action='store_true',help='Release only the designated member')
    a=parser.parse_args()
    play(a.digest,a.epic,a.retrieve)
