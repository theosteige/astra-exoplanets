"""Prepare or verify the immutable first-visit registration without photometry."""
import json,sys
from pathlib import Path
from acquire import D,sha,stamp
from precision_freeze import dependencies
from serendip_plan import RUN,write,plan,CONTROL
from serendip_data import allowed,source,authorize,roster
from serendip_mock import mock
from nearby_catalog import pin
import pandas as pd

def verify(digest):
    doc=authorize(digest)
    work=source();assert len(work)==32
    for (e,c),v in work.items():
        r,_=allowed(e,c)
        if e not in CONTROL:
            try:allowed(e,int(r.test))
            except ValueError:continue
            raise AssertionError('test exposed')
    print('Verified',len(doc['inputs']),'dependencies and',len(work),'pairs including',len(CONTROL),'controls')
    print('Registration',digest,'seal',sha((RUN/'seal.json').read_bytes()))

def create():
    plan()
    write('mock',pd.DataFrame(mock()))
    inputs=dependencies(list(Path('.').glob('serendip_*.py')))
    inputs.update(Path(q)for q in ('coherent.cpp','singlefold.cpp','sequence_k2.cpp'))
    inputs.update(D/v for v in ('split.json','nearby/sources.json','history.csv','everest/sample.csv',
         'everest/receipts.csv','inputs.csv','pdc_inputs.csv','stellar.csv','latek/tic.csv',
         'coherent/sample.csv','singlefold/sample.csv'))
    inputs.update(Path('findings')/v/'inventory.csv'for v in ('coherent','singlefold'))
    inputs.update(p for p in RUN.rglob('*')if p.is_file()and p.name not in ('registration.json','seal.json')and '__pycache__'not in str(p))
    p=RUN/'registration.json'
    when=json.loads(p.read_bytes())['utc']if p.exists()else stamp()
    doc=dict(utc=when,scope='Discovery only. Exact first K2 campaigns and five prior positive controls in products.csv.',
             visits=27,products=96,release='After remote verification only. All other K2, pixel and non-K2 products remain reserved.',
             command='python serendip_search.py REGISTRATION_SHA256 --retrieve',static='python serendip_sources.py',
             inputs={str(v):sha(v.read_bytes())for v in sorted(inputs)})
    assert p not in inputs and len(doc['inputs'])==len(inputs)
    pin(p,(json.dumps(doc,indent=2)+'\n').encode())
    digest=sha(p.read_bytes())
    pin(RUN/'seal.json',(json.dumps(dict(utc=when,registration_sha256=digest,
            calibration='Known planet recovery and sign-symmetric real-data injections. Discovery only.'),indent=2)+'\n').encode())
    verify(digest)

if __name__=='__main__':
    if len(sys.argv)==3 and sys.argv[1]=='--check':verify(sys.argv[2])
    elif sys.argv[1:]==['--create']:create()
    else:raise ValueError('--check SHA or --create')
