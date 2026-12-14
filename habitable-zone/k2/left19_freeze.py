"""Seal the discovery-only allocation, auxiliary control and static inputs."""
from pathlib import Path
import sys,json
import pandas as pd
from acquire import sha,D,stamp
from block19_catalog import emit,pin,read
from precision_freeze import dependencies
from left19_plan import RUN,CONTROL,THESIS,plan,PARENT
from left19_guards import check
from left19_data import authorize,source,allowed
from left19_mock import mock
from triplet_activity import symmetric

def verify(digest):
    doc=authorize(digest);check();symmetric()
    x=read(RUN/'sample.csv');all_ids=read(RUN/'directions.csv')
    allowed_ids={(int(e),int(c))for e,c in zip(x.epic,x.train)}|set(CONTROL.items())
    assert len(allowed_ids)==37 and allowed_ids==set(source())
    for e,c in allowed_ids:allowed(e,c)
    for e in [*all_ids.epic.astype(int),246023512,246049351,*CONTROL]:
        for c in range(1,20):
            if (e,c)in allowed_ids:continue
            try:allowed(e,c)
            except ValueError:continue
            raise ValueError('Non-discovery pair accessible')
    y=json.loads((RUN/'field_control.json').read_bytes())
    assert (y['epic'],y['campaign'])==THESIS
    assert y['allowed']==['FCOR','SFF'] and y['PDC']=='forbidden'
    m=read(RUN/'mock.csv')
    assert m.groupby('case').size().to_dict()=={0:2,1:2,2:2,3:2}
    assert m.groupby('case').sign.sum().eq(0).all()
    c=m[m.case==0]
    assert c.screen.eq(False).all()and c.diagnostic.eq(True).all()and c.remaining.eq(6).all()
    assert m[m.case.isin([1,2])].screen.eq(True).all()
    assert set(read(RUN/'prior_tess.csv').forbidden)=={'ALL TESS'}
    assert json.loads((RUN/'neid4.json').read_bytes())['minimum']>=400.
    for g in ('legacy.csv.gz','prior_tess_roles.csv','prior_tess_receipts.csv','static.csv','sample.csv','products.csv','audit.json'):
        assert str(RUN/g)in doc['inputs']
    print('Verified',len(doc['inputs']),'inputs, 32 discovery visits, 5 spent three-product controls and one spent two-product C12 signal.')
    print('Registration',digest,'seal',sha((RUN/'seal.json').read_bytes()))

def create():
    plan()
    emit(RUN/'mock.csv',pd.DataFrame(mock()))
    files=dependencies(list(Path('.').glob('left19_*.py'))+list((RUN/'provenance').glob('*.py')))
    files.update(Path(s)for s in ('sequence_k2.cpp','singlefold.cpp','coherent.cpp'))
    files.update(PARENT/v for v in ('registration.json','seal.json','known.csv','clocks.csv','products.csv','PROTOCOL.md'))
    files.update(D/v for v in ('split.json','nearby/sources.json','history.csv','everest/sample.csv','everest/receipts.csv',
        'inputs.csv','pdc_inputs.csv','stellar.csv','latek/tic.csv','coherent/sample.csv','singlefold/sample.csv','serendip/noise.csv',
        'tail19/sample.csv','return19/sample.csv','quality19/PROTOCOL.md','quality19/lock.json','tail19/split.json',
        'host_inventory/census.csv.gz','host_inventory/assessed.csv.gz'))
    files.update((D/'host_inventory').glob('tic_*.json.receipt'))
    files.update(Path('findings')/v/'inventory.csv'for v in ('coherent','singlefold','tail19'))
    files.add(Path('findings/return19/comparisons.csv'))
    files.update(p for p in RUN.rglob('*') if p.is_file()and p.name not in ('registration.json','seal.json')and '__pycache__'not in str(p))
    assert RUN/'PROTOCOL.md'in files
    p=RUN/'registration.json'
    when=json.loads(p.read_bytes())['utc']if p.exists()else stamp()
    doc=dict(utc=when,scope='First K2 visit only. 31 C12 targets and EPIC 206483215 C3. Controls permitted on enumerated spent digests.',
              visits=32,products=96,spent=17,command='python left19_search.py REGISTRATION_SHA256 --retrieve',
              denied='C19, every other visit, all TESS including previously accessed discovery, no pixel or other measurement resources. EPIC 204489514 and 246023512 fully excluded.',
              release='Only upon independent private remote verification. No holdout forecast implied by this discovery authorization.',
              inputs={str(v):sha(v.read_bytes())for v in sorted(files)})
    pin(p,(json.dumps(doc,indent=2)+'\n').encode())
    digest=sha(p.read_bytes())
    pin(RUN/'seal.json',(json.dumps(dict(utc=when,registration_sha256=digest,
            calibration='Both polarities, synthetic exposures at observed cadence windows and previously measured positive controls.'),indent=2)+'\n').encode())
    verify(digest)

if __name__=='__main__':
    if len(sys.argv)==3 and sys.argv[1]=='--check':verify(sys.argv[2])
    elif sys.argv[1:]==['--create']:create()
    else:raise ValueError('--check SHA or --create')
