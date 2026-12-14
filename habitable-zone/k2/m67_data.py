"""Only signed C5 and C18 K2SFF default-aperture products may be opened."""
import argparse
import csv
import gzip
import json
from functools import lru_cache
from pathlib import Path
import sys
from types import SimpleNamespace
from acquire import A,sha,stamp,session,product,retrieve,paths
from coherent_data import offline
from m67_plan import DEST,CONTROLS,SOURCES,ROOT,pin
from search import series

CACHE=A/'m67'
RESULT=Path('findings/m67')
ACTIVE=None
RELEASE=False


def authorize(digest,online=False):
    global ACTIVE,RELEASE
    if not __debug__:raise RuntimeError('Keep Python assertions on')
    if not online:sys.addaudithook(offline)
    data=(DEST/'lock.json').read_bytes()
    if sha(data)!=digest:raise ValueError('External lock required')
    spec=json.loads(data)
    for name,value in spec['inputs'].items():
        if sha(Path(name).read_bytes())!=value:raise ValueError(name+' changed')
    ACTIVE=digest;RELEASE=online
    return spec


@lru_cache()
def roster():
    if not ACTIVE:raise ValueError('Check the external lock')
    assigned={}
    for file,expected in [('sample',SOURCES),('controls',CONTROLS)]:
        group=list(csv.DictReader((DEST/(file+'.csv')).open()))
        assert tuple(int(r['epic'])for r in group)==expected
        for item in group:
            e=int(item['epic'])
            assert item['train']=='5 18'and item['test']=='16'and item['external_use']=='forbidden'
            if e in CONTROLS:assert item['role']=='positive_control'and item['c16_role']=='spent'
            else:assert item['role']=='discovery'and item['c16_role']=='reserved'
            item.update(epic=e,train=(5,18),test=(16,),control=e in CONTROLS)
            for name in ('t','r','mass','lum','dur_h','prv','prg','pem'):item[name]=float(item[name])
            assigned[e]=SimpleNamespace(**item)
    for row in csv.DictReader((DEST/'guard.csv').open()):
        assert int(row['epic'])in SOURCES and row['reject']=='False' and row['duplicate']=='False'
    return assigned


@lru_cache()
def products():
    x=list(csv.DictReader((DEST/'products.csv').open()))
    d={(int(r['epic']),int(r['campaign'])):r for r in x}
    assert len(x)==len(d)==10 and set(d)=={(e,c)for e in roster()for c in (5,18)}
    return d


def allowed(e,c):
    if c not in (5,18)or(e,c)not in products():raise ValueError('Outside the approved C5/C18 pairs')
    q=products()[e,c];r=roster()[e]
    assert c in r.train and c not in r.test and q['role']==r.role
    assert q['source']=='K2SFF'and q['path']==product(e,c)and q['url']==ROOT+q['path']
    return q


def load(e,c):
    q=allowed(e,c)
    begin=stamp()
    if e in CONTROLS:
        if not RELEASE and not all(p.is_file()for p in paths(e,c)):raise FileNotFoundError('Control missing')
        b,m=retrieve(e,c)
        assert sha(b)==q['sha256']==m['sha256']
        record=dict(epic=e,campaign=c,role=q['role'],url=m['url'],sha256=sha(b),bytes=len(b),utc=m['time'])
    else:
        p=CACHE/f'{e}_c{c}.txt.gz';meta=p.with_suffix('.json')
        links=(q['url'],'https://mast.stsci.edu/api/v0.1/Download/file/?uri=mast:HLSP/'+q['path'])
        if p.is_file()and meta.is_file():
            b=gzip.decompress(p.read_bytes());record=json.loads(meta.read_bytes())
            assert record['epic']==e and record['campaign']==c and record['lock']==ACTIVE
            assert record['url']in links and sha(b)==record['sha256']
        elif RELEASE:
            previous=[]
            for u in links:
                try:
                    with session().get(u,stream=True,timeout=(12,45))as response:
                        response.raise_for_status()
                        b=response.raw.read(500001,decode_content=True)
                        if len(b)>500000 or not b.startswith(b'BJD - 2454833, Corrected Flux'):
                            raise ValueError('unexpected default aperture')
                    break
                except Exception as exc:previous.append(type(exc).__name__)
            else:raise RuntimeError((e,c,previous))
            record=dict(epic=e,campaign=c,role=q['role'],url=u,sha256=sha(b),bytes=len(b),started=begin,
                        utc=stamp(),lock=ACTIVE,earlier_attempts=previous)
            CACHE.mkdir(exist_ok=True,parents=True)
            pin(p,gzip.compress(b,compresslevel=5,mtime=0))
            pin(meta,(json.dumps(record,indent=2)+'\n').encode())
        else:raise FileNotFoundError('Missing signed discovery receipt')
    s=series(b)
    if s is None:raise ValueError('Insufficient valid cadences')
    t,y=s
    a,h={5:(2305.,2383.),18:(3417.,3471.)}[c]
    assert len(t)>=400 and a<t[0]<t[-1]<h and t[-1]-t[0]>30.
    return (t,y),record


def run():
    RESULT.mkdir(exist_ok=True,parents=True)
    records=[]
    for e,c in products():
        (t,y),q=load(e,c)
        records.append(dict(**q,n=len(t),first=t[0],last=t[-1]))
        print(e,c,len(t),q['sha256'],flush=True)
    p=RESULT/'receipts.json'
    if not p.is_file():
        pin(p,(json.dumps(records,indent=2)+'\n').encode())
    else:
        old=json.loads(p.read_bytes());assert len(old)==len(records)
        for previous,current in zip(old,records):
            for key in ('epic','campaign','bytes','sha256','n','first','last'):assert previous[key]==current[key]


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('digest')
    parser.add_argument('--retrieve',action='store_true')
    args=parser.parse_args()
    authorize(args.digest,args.retrieve);run()
