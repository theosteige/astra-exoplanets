"""Offline manifest verification, including prohibited-visit rejection for every group member."""
from pathlib import Path
import gzip,json,sys
import pandas as pd
from acquire import stamp,sha,D
from precision_freeze import dependencies
from nearby_catalog import pin
from compacts_catalog import R,check,assignments,roster,authorize,open_one,CONTROL
from compacts_static import finish
from compacts_history import group
from compacts_status import OLD,job
from compacts_quality import test
from compacts_restore import verify as receipts
from compacts_resume import prep
def preflight():
    check()
    receipts()
    prep()
    test()
    finish()
    assert sha((R/'sample.csv').read_bytes())=='93c0d9a155d4afc9ea828fb5dce8777f7269ad6346e7fa6effc0683586e46d17'
    assert sha((R/'products.csv').read_bytes())=='07e9bdc27b95b2e6adf0371bb520399f75854f44b72ce82568bb15e494e1adb9'
    assert len(pd.read_csv(R/'synthetic.csv'))==16
    assert pd.read_csv(R/'blind_mock.csv').joint.tolist()==[True,False,False,True,False,False]
    assert pd.read_csv(R/'noise_mock.csv').end_to_end.sum()==0
    a=pd.read_csv(R/'coincidence.csv')
    assert len(a)==12 and a.profile_pass.sum()==5 and not a[a['mode']=='flagged'].profile_pass.any()
    assert pd.read_csv(R/'products.csv').status_role.value_counts().to_dict()==dict(status_only=20,spent_control=3,prior_standard=2)
def verify(lock):
    seal=json.loads((R/'seal.json').read_bytes())
    assert seal['registration_sha256']==lock and seal['sample_sha256']==sha((R/'sample.csv').read_bytes())
    assert seal['controls_sha256']==sha((R/'controls.csv').read_bytes())and seal['products_sha256']==sha((R/'products.csv').read_bytes())
    authorize(lock)
    preflight()
    n=m=0
    for e in set(group())|CONTROL:
        for c in range(1,20):
            if (e,c)not in assignments():
                try:open_one(e,c)
                except RuntimeError as exc:
                    assert str(exc)=='Unallocated exposure';n+=1
                else:raise RuntimeError('Exposure guard failed')
            if (e,c)not in assignments()or e in CONTROL:
                try:job(e,c)
                except RuntimeError as exc:
                    assert str(exc)=='Unallocated status';m+=1
                else:raise RuntimeError('Status guard failed')
    assert n==84*19-25 and m==84*19-22
    print(n,m,'disallowed visit and mission-projection branches blocked, no target observations opened.',lock)
def create():
    preflight()
    # Source code, synthetic tests, immutable raw ledgers and full static audit.
    code=list(Path('.').glob('compacts_*.py'))+list((R/'audit/sources').glob('*.py'))
    files=dependencies(code)|{Path('deep_profile.cpp'),Path('singlefold.cpp'),Path('coherent.cpp'),Path('findings/singlefold/controls.csv')}
    files.update(p for p in R.rglob('*')if p.is_file() and p.name not in ('registration.json','seal.json')and '__pycache__'not in str(p))
    files.update(D/p for p in ('sample.csv','history.csv','inputs.csv','split.json','stellar.csv','stellar_context.json','serendip/noise.csv',
       'everest/split.json','everest/receipts.csv','everest/sample.csv','everest2/split.json','everest2/sample.csv','everest2/receipts.csv',
       'everest2/exclusions.csv','singlefold/controls.csv','singlefold/sample.csv','singlefold/overlaps.csv','singlefold/products.csv',
       'coherent/products.csv','coherent/sample.csv','reseed/sample.csv','drift/sample.csv'))
    files.update({OLD,D/'deep/audit/pilot.csv.gz',D/'deep/provenance/power.py',D/'deep/PROTOCOL.md',D/'deep/controls.csv',D/'deep/sample.csv'})
    for path in sorted(files):
        b=path.read_bytes();assert len(b)<5000000 and (b'/' + b'Users/')not in b,path
        if path.suffix=='.gz':assert (b'/' + b'Users/')not in gzip.decompress(b),path
    now=stamp()
    d=dict(utc=now,scope='Exact 22 spent K2 discovery pairs and three C5 controls only. Two mission columns TIME and SAP_QUALITY in the same discovery campaigns, 2 previous and 20 newly projected.',
       external='All other instruments, all TESS, return campaigns and further products forbidden. No held-out forecast or release.',
       prior='Earlier discovery fluxes and signed outcomes already seen. This is a correlated exploratory analysis.',
       gate='Only following exact remote receipt and explicit authorization. Isolated status reader only then offline discovery. Both signs, known planets, signed injections, complete failure ledger. No same-component peer flux.',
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
