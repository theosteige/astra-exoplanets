"""Rebuild the eligibility, prior roles, and dormant read guards without opening observational data."""
from pathlib import Path
import json,gzip,sys,io
import pandas as pd,numpy as np
from acquire import stamp,sha,D
from twovisit_history import R,alloc,CONTROL,allowed,HEADER
from twovisit_headers import keep,blob
from twovisit_catalog import check,assignments,roster,authorize,open_one,statuses
from twovisit_index import verify as index,BATCH
from twovisit_static import audit
from twovisit_restore import receipts
from twovisit_synthetic_retry import verify as check_adapter
from precision_freeze import dependencies
SAMPLE='5ed545df01c8d1c8282d9ad7b16b9e09e6d3fde097ccd19352a9341a2d18236b'
PRODUCTS='f63f2088a604b84d0900040a472dad5a7b83ce94940b16d3d053a17a9a2eb2a7'
CONTROLS='afeba0e1afa656dca60cd05c1acbb3917c334f9ce54740c1903abf9dcbd88ce8'
def supplemental():
    h=pd.read_csv(R/'independent.csv');a=pd.read_csv(R/'independent_trials.csv')
    assert set(h.seed)==set(range(86430510,86430518))
    assert len(h)==48 and set(h.sg)=={-1,0,1}and set(h.sign)=={-1,1}and not h.duplicated(['seed','sg','sign']).any()
    assert len(a)==h.attempted.sum()and not a.duplicated(['seed','sg','sign','rank']).any()
    assert not h[h.sg==0].matched.any()and not h[h.sign!=h.sg].matched.any()
    assert not (a.strict_triage&~a.pass_every).any()
    for r in h.itertuples():
        z=a[(a.seed==r.seed)&(a.sg==r.sg)&(a.sign==r.sign)]
        assert r.any_strict==z.strict_triage.any()and r.any_original==z.pass_every.any()
        assert r.matched_strict==(z.strict_triage&z.matching).any()
    print(h.groupby(['sg','sign'])[['matched','matched_original','matched_strict','any_original','any_strict']].sum())
def preflight(full=True):
    check();index();audit();receipts();check_adapter()
    assert sha((R/'sample.csv').read_bytes())==SAMPLE and sha((R/'products.csv').read_bytes())==PRODUCTS
    assert sha((R/'controls.csv').read_bytes())==CONTROLS
    assert len(pd.read_csv(R/'clocks.csv'))==7
    u=pd.read_csv(R/'mock.csv')
    assert len(u)==28 and (u.joint==(u.model.eq('pulse')&u.aligned)).all()
    assert u[u.model.eq('impulse')&u.aligned].broad.all()
    v=pd.read_csv(R/'mock_blind.csv')
    assert len(v)==6 and v.joint.tolist()==[1,0,0,1,0,0]and v.other.tolist()==[2,0,0,2,1,0]
    w=pd.read_csv(R/'background.csv')
    assert len(w)==18 and w.groupby('sign').joint.sum().to_dict()=={-1:2,1:4}
    if full:supplemental()
def verify(lock):
    s=json.loads((R/'seal.json').read_bytes())
    assert all((s['registration_sha256']==lock,s['sample_sha256']==SAMPLE,s['products_sha256']==PRODUCTS,
        s['controls_sha256']==CONTROLS,s['header_plan']==HEADER))
    authorize(lock);preflight()
    n=0;ids=set(alloc())|set(CONTROL)
    assert len(ids)==21
    for e in ids:
        for c in range(1,20):
            if(e,c)in assignments():continue
            for fn in (open_one,statuses):
                try:fn(e,c)
                except RuntimeError as exc:
                    assert str(exc)=='Unallocated exposure';n+=1
                else:raise ValueError('Unsafe read')
    assert n==2*(len(ids)*19-23)
    print('Offline guards rejected',n,'forbidden branches without reading measurements.',lock,flush=True)
def inventory():
    code=list(Path('.').glob('twovisit_*.py'))+list((R/'audit/sources').glob('*.py'))
    files=dependencies(code)|{Path(p)for p in ('deep_profile.cpp','singlefold.cpp','coherent.cpp',
                    'findings/singlefold/controls.csv','findings/pdc_triage/everest.csv')}
    files.update(p for p in R.rglob('*')if p.is_file()and p.name not in ('registration.json','seal.json')and '__pycache__'not in str(p))
    files.update(D/p for p in ('sample.csv','history.csv','inputs.csv','split.json','stellar.csv','stellar_context.json','serendip/noise.csv',
        'pdc.json','pdc_inputs.csv','everest/split.json','everest/receipts.csv','everest2/split.json','everest2/receipts.csv',
        'everest2/exclusions.csv','singlefold/controls.csv','singlefold/overlaps.csv','singlefold/products.csv',
        'coherent/products.csv','coherent/controls.csv','compacts/products.csv','compacts/controls.csv','compacts/footprints/members.csv',
        'deep/audit/power.csv.gz','deep/provenance/power.py','deep/PROTOCOL.md','compacts/PROTOCOL.md',
        'optics/receipts.csv','compacts/audit/sources/allocate.py'))
    files.update(D/k/'sample.csv'for k in BATCH)
    for p in sorted(files):
        b=p.read_bytes();assert len(b)<5000000 and (b'/' + b'Users/')not in b,p
        if p.suffix=='.gz':assert (b'/' + b'Users/')not in gzip.decompress(b),p
    return files
def create():
    preflight()
    a=inventory()
    now=stamp()
    d=dict(utc=now,scope='Discovery only. Eight science directions in their previous C5 and C18 campaigns, two control stars in C5+C18, three more controls C5 only. Existing products exclusively.',
       excluded='No newly observed epochs, other K2 campaigns, pixel values, ground, TESS or RV records. All eight science C16 campaigns sealed. No new archive calls during measurement analysis.',
       model='Existing FCOR and K2SFF pairs, TIME and SAP_QUALITY only from spent mission files. Both signs and all attempted trials retained. Separate registration required before any return.',
       groups_examined=15,groups_metadata=11,science=8,members_guarded=16,C16_released=0,
       science_visits=16,control_visits=7,controls=7,discovery_injections=48,
       inputs={str(p):sha(p.read_bytes())for p in sorted(a)})
    p=R/'registration.json'
    keep(p,blob(d));lock=sha(p.read_bytes())
    s=dict(utc=now,registration_sha256=lock,sample_sha256=SAMPLE,controls_sha256=CONTROLS,products_sha256=PRODUCTS,header_plan=HEADER)
    keep(R/'seal.json',blob(s))
    print('Registered',len(a),lock,sha((R/'seal.json').read_bytes()),flush=True)
    verify(lock)
if __name__=='__main__':
    if sys.argv[1:]==['--freeze']:create()
    elif len(sys.argv)==3 and sys.argv[1]=='--check':verify(sys.argv[2])
    elif sys.argv[1:]==['--audit']:preflight(False);print('files',len(inventory()))
    else:raise RuntimeError('Explicit operation required')
