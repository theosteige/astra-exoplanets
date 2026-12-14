"""Prepare or audit the two allowed K2 visits with no light curves."""
import json,sys
from pathlib import Path
import pandas as pd
from acquire import D,sha,stamp
from precision_freeze import dependencies
from block19_catalog import emit,read,pin
from triplet_plan import RUN,plan,CONTROL,PARENT
from triplet_guards import SCOPE,verify as guards
from triplet_astro import solve
from triplet_data import authorize,source,allowed
from triplet_mock import mock
import triplet_search
from triplet_activity import symmetric

def verify(digest):
    doc=authorize(digest)
    guards()
    symmetric()
    work=source()
    asserted={(int(e),c[0])for e,c in SCOPE.items()} | set(CONTROL.items())
    assert asserted==set(work) and len(work)==7
    for e,c in work:allowed(e,c)
    for e in (211332457,211966106,212107264,*CONTROL):
        for c in (5,16,18):
            if (e,c)in asserted:continue
            try:allowed(e,c)
            except ValueError:continue
            raise AssertionError('Unassigned test exposed')
    assert set(read(RUN/'mock.csv').case)==set(range(6))
    print('Verified',len(doc['inputs']),'dependencies and',len(work),'pairs including',len(CONTROL),'spent controls')
    print('Registration',digest,'seal',sha((RUN/'seal.json').read_bytes()))

def create():
    emit(RUN/'static.csv',solve())
    plan()
    symmetric()
    emit(RUN/'mock.csv',pd.DataFrame(mock()))
    files=dependencies(sorted(Path('.').glob('triplet_*.py')))
    files.update(Path(s)for s in ('sequence_k2.cpp','singlefold.cpp','coherent.cpp'))
    files.update(PARENT/v for v in ('registration.json','seal.json','guard.csv','guarded.csv','inputs.json',
                               'noise.csv','known.csv','clocks.csv','products.csv','sample.csv','PROTOCOL.md'))
    files.update(D/v for v in ('split.json','nearby/sources.json','history.csv','everest/sample.csv','everest/receipts.csv',
        'inputs.csv','pdc_inputs.csv','stellar.csv','latek/tic.csv','coherent/sample.csv','singlefold/sample.csv'))
    files.update(Path('findings')/v/'inventory.csv'for v in ('coherent','singlefold'))
    files.update(p for p in RUN.rglob('*')if p.is_file()and p.name not in ('registration.json','seal.json')and '__pycache__'not in str(p))
    assert RUN/'PROTOCOL.md'in files
    p=RUN/'registration.json'
    when=json.loads(p.read_bytes())['utc']if p.exists()else stamp()
    doc=dict(utc=when,scope='Discovery only. Two assigned K2 visits plus five spent controls with original hashes.',
              visits=2,products=21,command='python triplet_search.py REGISTRATION_SHA256 --retrieve',
              denied='All later visits and all other measurements. EPIC 212107264 excluded from every campaign.',
              release='Only upon private remote verification of this registration.',
              inputs={str(v):sha(v.read_bytes())for v in sorted(files)})
    pin(p,(json.dumps(doc,indent=2)+'\n').encode())
    digest=sha(p.read_bytes())
    pin(RUN/'seal.json',(json.dumps(dict(utc=when,registration_sha256=digest,
            calibration='Known planets plus matched signed injections. Scope is exploratory.'),indent=2)+'\n').encode())
    verify(digest)
if __name__=='__main__':
    if len(sys.argv)==3 and sys.argv[1]=='--check':verify(sys.argv[2])
    elif sys.argv[1:]==['--create']:create()
    else:raise ValueError('--check SHA or --create')
