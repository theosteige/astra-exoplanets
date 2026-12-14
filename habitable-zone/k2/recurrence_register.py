"""Seal one target, one return campaign, two predictions and one test."""
from pathlib import Path
import sys,json,argparse,csv,re
import numpy as np
from acquire import A,D,stamp,sha,product,sample
from check_products import address
from coherent_data import offline
from precision_freeze import dependencies
from nearby_catalog import pin
from sparse_event_search import OUT,DESIGN,PARENT
from recurrence_prior import EPIC,SPARSE,RELEASE,DEST,CYCLES,discovery,read

TEST=DEST/'c17'
REG=TEST/'registration.json'
LOCK=TEST/'seal.json'
ARCHIVE=OUT/'release.json'
SOURCES={'FCOR':address(EPIC,17,'ever'),'SFF':'https://archive.stsci.edu/hlsps/'+product(EPIC,17)}
CODES=('prior','score','dev','flags','register','test','mock')


def pack(obj):
    return (json.dumps(obj,indent=2,sort_keys=True,allow_nan=False,
            default=lambda o:o.item()if isinstance(o,np.generic)else str(o))+'\n').encode()


def membership():
    r=sample()[EPIC];assert r.train==(6,) and r.test==(17,)
    rows=[x for x in csv.DictReader((D/'singlefold/sample.csv').open())if x['epic']==str(EPIC)]
    assert len(rows)==1
    x=rows[0]
    assert x['later']=='reserved'and x['external_use']=='forbidden'
    assert x['train']=='6'and x['test']=='17'and x['role']=='discovery'
    assert not any(x[k]!='False'for k in ('k2_excluded','external_overlap'))
    assert min(float(x[k])for k in ('pair_arcsec','K2_spent_or_reserved_arcsec'))>=300.
    assert sha((D/'singlefold/split.json').read_bytes())==PARENT
    assert sha((DESIGN/'lock.json').read_bytes())==SPARSE
    assert sha(ARCHIVE.read_bytes())==RELEASE
    return x


def keys():
    paths=dependencies(Path('recurrence_'+s+'.py')for s in CODES)
    paths.update(Path(s)for s in json.loads((D/'singlefold/split.json').read_bytes())['inputs'])
    paths.update(Path(s)for s in json.loads((DESIGN/'lock.json').read_bytes())['files'])
    paths.update(Path(s)for s in json.loads(ARCHIVE.read_bytes()))
    paths.update([D/'singlefold/split.json',DESIGN/'lock.json',ARCHIVE,TEST/'protocol.md'])
    paths.update(p for p in DEST.iterdir()if p.is_file())
    files={str(f):sha(f.read_bytes())for f in sorted(paths)}
    for b,n in [(D/'singlefold/split.json','inputs'),(DESIGN/'lock.json','files'),(ARCHIVE,None)]:
        raw=json.loads(b.read_bytes())
        for name,h in (raw[n]if n else raw).items():assert files[name]==h
    return files


def register():
    if REG.exists()or LOCK.exists():raise RuntimeError('Already sealed')
    x=membership()
    for p in A.rglob('*'):
        label=str(p.relative_to(A))
        if str(EPIC)in label and re.search(r'(?:_c?|ever|pdc|/|-)17\D',label):
            raise ValueError('Unexpected prior product '+label)
    discovery()
    for name,cycles in CYCLES.items():
        arr=read(name)
        for j in cycles:
            v=arr[:,0]+j*arr[:,1]
            assert v.min()>3346 and v.max()<3414
    materials=keys()
    doc=dict(epic=EPIC,tic=x['tid'],campaign=17,discovery=[6],assigned='K2 only',
             blocked='All other new visits, images, ground data, TESS and RV',
             parent=PARENT,sparse=SPARSE,release=RELEASE,sources=SOURCES,cycles=CYCLES,
             hypotheses=['short','long'],trial_count=1,inputs=materials,utc=stamp())
    pin(REG,pack(doc))
    pin(LOCK,pack(dict(epic=EPIC,campaign=17,registration_sha256=sha(REG.read_bytes()),utc=stamp())))
    print('Inputs',len(materials),'registration',sha(REG.read_bytes()),'seal',sha(LOCK.read_bytes()))


def permit(digest,online=False):
    if not __debug__:raise RuntimeError('Enable assertions')
    if not online:sys.addaudithook(offline)
    if len(digest)!=64 or sha(LOCK.read_bytes())!=digest:raise ValueError('Unexpected external lock')
    tag=json.loads(LOCK.read_bytes())
    if tag['registration_sha256']!=sha(REG.read_bytes()):raise ValueError('Registration changed')
    q=json.loads(REG.read_bytes())
    if q['epic']!=EPIC or q['campaign']!=17 or q['trial_count']!=1 or q['sources']!=SOURCES:
        raise ValueError('Changed assignment')
    if q['cycles']!={k:list(v)for k,v in CYCLES.items()}:raise ValueError('Changed cycles')
    for name,v in q['inputs'].items():
        if sha(Path(name).read_bytes())!=v:raise ValueError('Changed file '+name)
    membership()
    return q


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    g=p.add_mutually_exclusive_group(required=True)
    g.add_argument('--register',action='store_true')
    g.add_argument('--verify',metavar='DIGEST')
    a=p.parse_args()
    if a.register:register()
    else:print('Verified',len(permit(a.verify)['inputs']),'inputs')
