"""Verify the existing discovery-only campaign split and all local inputs."""
from pathlib import Path
import sys,json,gzip
import pandas as pd
from precision_freeze import dependencies
from acquire import stamp,sha,D
from deep_catalog import R,check,assignments,roster,authorize,open_one
from deep_restore import verify as receipts
from nearby_catalog import pin

def preflight():
    check();receipts()
    s=pd.read_csv(R/'sample.csv',dtype={'train':str})
    assert s.groupby(['train','test']).size().to_dict()=={('5',16):8,('5',18):32,('5 18',16):32,('6',17):37}
    assert s.group.value_counts().to_dict()=={'dense':44,'EV_remnant':33,'join':4,'repeat':28}
    trials=pd.read_csv(R/'mock.csv');assert len(trials)==8 and trials['first'].between(1,2).all()and trials.wrong.eq(0).all()
    stress=pd.read_csv(R/'mock_diagnostics.csv')
    assert stress.screen.tolist()==[True,True,False,False,False]
    assert stress.divisor.tolist()==[1,1,10,10,1]
    assert pd.read_csv(R/'mock_injection.csv').end_to_end.all()

def verify(lock):
    seal=json.loads((R/'seal.json').read_bytes())
    assert seal['registration_sha256']==lock and seal['sample_sha256']==sha((R/'sample.csv').read_bytes())
    authorize(lock);preflight()
    # Try every disallowed campaign without opening any permitted data.
    n=0
    for e,a in roster().items():
        for c in range(1,20):
            if c in a.train:continue
            try:open_one(e,c)
            except RuntimeError as exc:
                assert str(exc)=='Unallocated exposure';n+=1
            else:raise RuntimeError('Protection failure')
    assert n==19*112-144
    print('Excluded',n,'unallocated campaigns. Key',lock)

def create():
    preflight()
    # Source code, synthetic tests, immutable raw ledgers and full static audit.
    code=list(Path('.').glob('deep_*.py'))+list((R/'provenance').glob('*.py'))
    files=dependencies(code)|{Path('deep_profile.cpp'),Path('singlefold.cpp'),Path('coherent.cpp'),Path('findings/singlefold/controls.csv')}
    files.update(p for p in R.rglob('*')if p.is_file() and p.name not in ('registration.json','seal.json')and '__pycache__'not in str(p))
    files.update(D/p for p in ('sample.csv','history.csv','inputs.csv','split.json','stellar.csv','stellar_context.json','serendip/noise.csv',
       'everest/split.json','everest/receipts.csv','everest/sample.csv','everest2/split.json','everest2/sample.csv','everest2/receipts.csv',
       'everest2/exclusions.csv','singlefold/controls.csv','singlefold/sample.csv','singlefold/overlaps.csv','singlefold/products.csv',
       'coherent/products.csv','coherent/sample.csv','reseed/sample.csv','drift/sample.csv'))
    for path in sorted(files):
        b=path.read_bytes();assert len(b)<5000000 and (b'/' + b'Users/')not in b,path
        if path.suffix=='.gz':assert (b'/' + b'Users/')not in gzip.decompress(b),path
    now=stamp()
    d=dict(utc=now,scope='K2 repeat survey. Exact 141 science discovery campaign pairs on 109 hosts and three C5 positive-control pairs only.',
       external='All other instruments, all TESS, return campaigns and further products forbidden. No held-out forecast or release.',
       prior='Earlier discovery fluxes and signed outcomes already seen. This is a correlated exploratory analysis.',
       gate='Only following exact remote receipt and explicit authorization. Offline discovery, both signs, matched clock tests and injections.',
       inputs={str(p):sha(p.read_bytes())for p in sorted(files)})
    p=R/'registration.json'
    pin(p,(json.dumps(d,indent=2)+'\n').encode())
    lock=sha(p.read_bytes())
    b=dict(utc=now,registration_sha256=lock,sample_sha256=sha((R/'sample.csv').read_bytes()),
        products_sha256=sha((R/'products.csv').read_bytes()),controls_sha256=sha((R/'controls.csv').read_bytes()))
    pin(R/'seal.json',(json.dumps(b,indent=2)+'\n').encode())
    verify(lock);print('Inputs',len(files),'seal digest',sha((R/'seal.json').read_bytes()))
if __name__=='__main__':
    if sys.argv[1:]==['--create']:create()
    elif len(sys.argv)==3 and sys.argv[1]=='--check':verify(sys.argv[2])
    else:raise RuntimeError('--create or --check SHA')
