"""Offline manifest verification, including prohibited-visit rejection for every group member."""
from pathlib import Path
import gzip,json,sys
import pandas as pd
# Historical select_sample imports the catalogue builders for definitions only.
# Use the archived copies during both full and isolated packet verification.
sys.path.insert(0,str(Path('design/interlock/imports').resolve()))
from acquire import stamp,sha,D
from precision_freeze import dependencies
from nearby_catalog import pin
from interlock_catalog import R,check,assignments,roster,authorize,open_one,CONTROL
from interlock_static import finish
from interlock_history import group,PLAN
from interlock_status import OLD,job
from compacts_quality import test
from interlock_restore import verify as receipts
from interlock_supplement import check as extra
def preflight():
    check()
    receipts()
    test()
    extra()
    assert sha(PLAN.read_bytes())=='ddf9019e0223d9abb2283c6fc6b94562095e65945a14196b54fdd9614885448f'
    finish(sha(PLAN.read_bytes()))
    for p,d in [('sample','b1008d4fba57f1b7ca3bb8fc89b469e0836f7916094a9bfed2c125a820ca7e86'),
                ('products','d43dcb709581911b0f7217408d818bd0f21e7a98ddf6abdc866bbc50ffc4fccc'),
                ('controls','43d9cc4caf90134566d73826a75b8a4d371ca09c3d5d8a086e97d0d703459d01')]:
        assert sha((R/(p+'.csv')).read_bytes())==d,p
    assert len(pd.read_csv(R/'sample.csv'))==36
    assert pd.read_csv(R/'products.csv').status_role.value_counts().to_dict()==dict(status_only=33,spent_control=3,prior_standard=3)
    p=pd.read_csv(R/'prior_receipts.csv')
    assert len(p)==p.available.sum()==72
    for x in p.itertuples():
        assert x.campaign in (5,6) and (x.epic,x.campaign)in assignments() and x.epic not in CONTROL
        assert Path(x.filename)==R/'prior'/x.source/f'{x.epic}.json.gz' and sha(Path(x.filename).read_bytes())==x.sha256
    for row in (R/'challenge.sha256').read_text().splitlines():
        h,f=row.split();assert h==sha(Path(f).read_bytes())
    t=pd.read_csv(R/'synthetic.csv')
    assert len(t)==24 and t.robust.sum()==2
    t=pd.read_csv(R/'local_grid.csv')
    assert len(t)==len(pd.read_csv(R/'blind.csv'))==12 and t.finite_pass.sum()==4
    assert set(t[t.finite_pass.eq(True)].case)=={'long','sparse'}
    t=pd.read_csv(R/'challenge.csv')
    assert len(t)==48 and t.finite_pass.sum()==22 and t.robust.sum()==14
    for sign in (1,-1):
        z=t[t.sign.eq(sign)]
        assert z.finite_pass.sum()==11 and z.robust.sum()==7 and (z.finite_pass&z.robust).sum()==6
        assert not z[z.kind.ne('transit')].finite_pass.any()
    assert pd.read_csv(R/'dry.csv').finite.tolist()==[True,False,False,True,False,False]
    t=pd.read_csv(R/'dry_injections.csv')
    assert len(t)==6 and not t.end_to_end.any() and t.matched.sum()==5
    assert len(pd.read_csv(R/'stamp_pairs.csv'))==35
    assert (R/'PROTOCOL.md').is_file()
def verify(lock):
    seal=json.loads((R/'seal.json').read_bytes())
    assert seal['registration_sha256']==lock and seal['sample_sha256']==sha((R/'sample.csv').read_bytes())
    assert seal['controls_sha256']==sha((R/'controls.csv').read_bytes())and seal['products_sha256']==sha((R/'products.csv').read_bytes())
    authorize(lock)
    preflight()
    n=m=0
    members=set(pd.read_csv(R/'audit/member.csv.gz').epic)|CONTROL
    assert len(members)==154
    for e in members:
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
    assert n==154*19-39 and m==154*19-36
    print(n,m,'disallowed visit and mission-projection branches blocked, no target observations opened.',lock)
def fileset():
    preflight()
    # Source code, synthetic tests, immutable raw ledgers and full static audit.
    code=[Path('clean_search.py')]+list(Path('.').glob('interlock_*.py'))+list((R/'audit/sources').glob('*.py'))
    files=dependencies(code)|{Path('deep_profile.cpp'),Path('singlefold.cpp'),Path('coherent.cpp'),Path('findings/singlefold/controls.csv')}
    files.update(p for p in R.rglob('*')if p.is_file() and p not in (R/'registration.json',R/'seal.json')and '__pycache__'not in str(p))
    files.update(D/p for p in ('sample.csv','history.csv','inputs.csv','split.json','stellar.csv','stellar_context.json','serendip/noise.csv',
       'everest/split.json','everest/receipts.csv','everest/sample.csv','everest2/split.json','everest2/sample.csv','everest2/receipts.csv',
       'everest2/exclusions.csv','singlefold/controls.csv','singlefold/sample.csv','singlefold/overlaps.csv','singlefold/products.csv',
       'coherent/products.csv','coherent/sample.csv','reseed/sample.csv','drift/sample.csv'))
    files.update({OLD,D/'deep/audit/pilot.csv.gz',D/'deep/provenance/power.py',D/'deep/PROTOCOL.md',D/'deep/controls.csv',D/'deep/sample.csv'})
    files.update(D/k/'sample.csv' for k in ('compacts','twovisit','imaged','fill','serendip','triplet','relay'))
    files.update(D/k for k in ('deep/audit/power.csv.gz','compacts/footprints/members.csv','compacts/audit/field.csv.gz','twovisit/audit/accepted.csv.gz','twovisit/audit/field11.csv.gz'))
    for stem in ('compacts','twovisit'):
        files.update(p for p in (D/stem/'audit/fields').rglob('*') if p.is_file())
    files.update(Path('findings')/k/'trials.csv'for k in ('everest','everest2'))
    for path in sorted(files):
        b=path.read_bytes();assert len(b)<5000000 and (b'/' + b'Users/')not in b,path
        if path.suffix=='.gz'and R/'prior'not in path.parents:assert (b'/' + b'Users/')not in gzip.decompress(b),path
    return files
def create():
    files=fileset()
    now=stamp()
    d=dict(utc=now,scope='Exact 36 spent K2 discovery pairs and three C5 controls only. Two mission columns TIME and SAP_QUALITY in the same discovery campaigns, 3 previous and 33 newly projected.',
       external='All other instruments, all TESS, return campaigns and further products forbidden. No held-out forecast or release.',
       prior='Earlier discovery fluxes and signed outcomes already seen. This is a correlated exploratory analysis.',
       gate='Only following exact remote receipt and explicit authorization. Isolated status reader only then offline discovery. Both signs, known planets, signed injections, complete failure ledger. Finite-exposure contest only. No same-component peer flux. Earlier clocks may be annotated only after signed ranks and verdicts are saved.',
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
    elif sys.argv[1:]==['--prepare']:print('Metadata check',len(fileset()))
    elif len(sys.argv)==3 and sys.argv[1]=='--check':verify(sys.argv[2])
    else:raise RuntimeError('--create or --check SHA')
