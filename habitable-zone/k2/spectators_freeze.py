"""K2 spectator audit. Offline gate with all unallocated and secondary exposures forbidden."""
from pathlib import Path
import gzip,sys,json
import pandas as pd
sys.path.insert(0,str(Path('design/interlock/imports').resolve()))
from acquire import stamp,sha,D
from precision_freeze import dependencies
from nearby_catalog import pin
from spectators_catalog import R,check,assignments,roster,authorize,open_one,CONTROL
from spectators_static import finish
from spectators_history import group,PLAN,blob
from spectators_status import OLD,job
from compacts_quality import test
from spectators_restore import verify as receipts
I=D/'interlock'
HERITAGE='31a41ec91b3e07daace8df45ba876a3451d2eb7df4cc8d241f898b62ef6bf10e'
HEADER='75152d7df518c560265a87b96684cb718cf0b9453ea181f3ad0886d399a666a9'
M={
'sample':'6db3645e8ad3aad09eb94fc2efeb96fc8ffc1ec3132c204369acea97bd1f24f9',
'controls':'43d9cc4caf90134566d73826a75b8a4d371ca09c3d5d8a086e97d0d703459d01',
'products':'e4f89949a62378efc4657dd8354437dee572f9ac7343bee86c04f86f50fcac46'}
def preflight():
    check();receipts();test()
    assert sha(PLAN.read_bytes())==HEADER
    for p,h in json.loads(PLAN.read_bytes())['inputs'].items():assert sha(Path(p).read_bytes())==h,p
    assert sha((I/'registration.json').read_bytes())==HERITAGE
    heritage=json.loads((I/'registration.json').read_bytes())['inputs']
    for p in ['interlock_shape.py','interlock_score.py','deep_kernel.py','deep_profile.cpp','deep_run.py','compacts_profile.py',
              'compacts_run.py','interlock_field.py','compacts_quality.py','interlock_run.py','interlock_decide.py','interlock_status.py']:
        assert sha(Path(p).read_bytes())==heritage[p],p
    for p in ('challenge.csv','dry.csv','local_grid.csv','dry_injections.csv','PROTOCOL.md'):
        q=I/p;assert sha(q.read_bytes())==heritage[str(q)]
    finish(HEADER)
    for key,h in M.items():assert sha((R/(key+'.csv')).read_bytes())==h
    assert len(pd.read_csv(R/'sample.csv'))==5
    assert pd.read_csv(R/'products.csv').status_role.value_counts().to_dict()==dict(status_only=4,spent_control=3,prior_standard=1)
    p=pd.read_csv(R/'prior_receipts.csv')
    assert len(p)==p.available.sum()==10
    for x in p.itertuples():
        assert x.campaign in (5,6)and(x.epic,x.campaign)in assignments()and x.epic not in CONTROL
        assert Path(x.filename)==R/'prior'/x.source/f'{x.epic}.json.gz'and sha(Path(x.filename).read_bytes())==x.sha256
    t=pd.read_csv(I/'challenge.csv')
    assert len(t)==48 and t.finite_pass.sum()==22 and t.robust.sum()==14
    for sign in (1,-1):
        z=t[t.sign.eq(sign)]
        assert z.finite_pass.sum()==11 and z.robust.sum()==7 and (z.finite_pass&z.robust).sum()==6
        assert not z[z.kind.ne('transit')].finite_pass.any()
    assert pd.read_csv(I/'dry.csv').finite.tolist()==[True,False,False,True,False,False]
    assert len(pd.read_csv(R/'stamp_pairs.csv'))==100 and(R/'PROTOCOL.md').is_file()
def verify(lock):
    seal=json.loads((R/'seal.json').read_bytes())
    assert seal['registration_sha256']==lock and seal['header_plan']==HEADER and seal['file_hashes']==M
    authorize(lock);preflight()
    n=m=0
    members=set(pd.read_csv(R/'audit/member.csv.gz').epic)|CONTROL|{211636079,211604848,211407372}
    assert len(members)==60
    for e in members:
        for c in range(1,20):
            if (e,c)not in assignments():
                try:open_one(e,c)
                except RuntimeError as exc:
                    assert str(exc)=='Unallocated exposure';n+=1
                else:raise RuntimeError('Exposure guard failed')
            if (e,c)not in assignments() or e in CONTROL:
                try:job(e,c)
                except RuntimeError as exc:
                    assert str(exc)=='Unallocated status';m+=1
                else:raise RuntimeError('Status guard failed')
    assert n==60*19-8 and m==60*19-5
    print(n,m,'disallowed visit and mission-projection branches blocked, no observations opened.',lock)
def fileset():
    preflight()
    code=list(Path('.').glob('spectators_*.py'))+[Path('interlock_run.py'),Path('interlock_decide.py'),Path('interlock_status.py')]
    files=dependencies(code)|{Path('deep_profile.cpp'),Path('singlefold.cpp'),Path('coherent.cpp'),Path('findings/singlefold/controls.csv')}
    files.update(p for p in R.rglob('*')if p.is_file() and p not in (R/'registration.json',R/'seal.json')and '__pycache__'not in str(p))
    files.update(Path(p)for p in json.loads(PLAN.read_bytes())['inputs'])
    files.update(I.glob('imports/*.py'))
    files.update(I/k for k in ('registration.json','seal.json','PROTOCOL.md','audit/member.csv.gz','sample.csv','challenge.csv','local_grid.csv','dry.csv','dry_injections.csv'))
    files.update(D/p for p in ('history.csv','stellar.csv','stellar_context.json','everest2/exclusions.csv','singlefold/controls.csv','singlefold/sample.csv',
         'singlefold/overlaps.csv','singlefold/products.csv','coherent/products.csv','coherent/sample.csv','reseed/sample.csv','drift/sample.csv','repeat079/passages.csv'))
    files.update({OLD,D/'deep/audit/power.csv.gz',D/'deep/provenance/power.py',D/'deep/PROTOCOL.md',D/'deep/controls.csv',D/'deep/sample.csv'})
    files.update(D/k/'sample.csv'for k in ('compacts','twovisit','imaged','fill','serendip','triplet','relay'))
    files.update(Path('findings')/k/'trials.csv'for k in ('everest','everest2'))
    for path in sorted(files):
        b=path.read_bytes();assert len(b)<5000000 and (b'/'+b'Users/')not in b,path
        if path.suffix=='.gz'and R/'prior'not in path.parents:assert (b'/'+b'Users/')not in gzip.decompress(b),path
    return files
def create():
    files=fileset();now=stamp();p=R/'registration.json'
    assert not p.exists()
    doc=dict(utc=now,scope='Five prior discovery visits and three prior positive controls. Only four new matching discovery status projections as TIME and SAP_QUALITY. No new flux.',
      rule='No returns, TESS, external data, spectator time series or pixel table. Same science as earlier fixed Interlock local model after a disjoint metadata-only exception for close spectators only. Retain every sign and failure.',
      clearance='Explicit separate remote verification before even a status projection. No return release under this design.',
      provenance=HEADER,method=HERITAGE,inputs={str(p):sha(p.read_bytes())for p in sorted(files)})
    pin(p,blob(doc));lock=sha(p.read_bytes())
    pin(R/'seal.json',blob(dict(utc=now,registration_sha256=lock,header_plan=HEADER,file_hashes=M)))
    verify(lock);print('Inputs',len(files),'seal digest',sha((R/'seal.json').read_bytes()))
if __name__=='__main__':
    if sys.argv[1:]==['--create']:create()
    elif sys.argv[1:]==['--prepare']:print('Metadata check',len(fileset()))
    elif len(sys.argv)==3 and sys.argv[1]=='--check':verify(sys.argv[2])
    else:raise RuntimeError('--create or --check SHA')
