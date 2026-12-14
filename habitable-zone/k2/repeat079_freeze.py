"""Replicate the static guard independently of local caches and pin comparison-only scope."""
from pathlib import Path
import gzip,sys,json
import pandas as pd,numpy as np
sys.path.insert(0,str(Path('design/interlock/imports').resolve()))
from repeat079_select import (R,S,F,D,A,sha,stamp,blob,pin,files,COMPARISONS,direction_guard,ORIGINAL,MASTER)
from repeat079_calibrate import hashes,checkrow,REG,SEAL,PASSAGES,metadata,catalog,offline,capacity
from repeat079_rehearse import exercise
from precision_freeze import dependencies
from repeat079_model import prediction
def preflight():
    sys.addaudithook(offline)
    assert sha((D/'interlock/registration.json').read_bytes())==MASTER
    assert sha((R/'passages.csv').read_bytes())==PASSAGES
    assert len(metadata())==111
    m,z,h=direction_guard()
    p=pd.read_csv(R/'passages.csv',dtype={'epic':str})
    assert list(m.epic)==list(p.epic)
    assert all(p.campaign.eq(18)) and p.role.value_counts().to_dict()==dict(known=2,strict=13,same_role=22)
    assert set(m[m.positive].epic)==set(p[p.role.eq('known')].epic)
    assert set(m[m.strict].epic)==set(p[p.role.eq('strict')].epic)
    assert len(h)==2522 and h.epic.nunique()==1800 and (m.gap_H18>405.).all()
    assert m.other_visits_gap.min()>405. and m.gap_fill.min()>150. and m.prior_gap.min()>405.
    assert len(pd.read_csv(R/'forecast.csv'))==16
    x=pd.read_csv(R/'experiments.csv')
    assert set(x.epic.astype(str))==set(p[~p.role.eq('known')].epic)
    assert (x.groupby(['epic','rep','kind']).size()==2).all()
    for g in ('epoch','period','duration','depth','index','slot'):
        assert x.groupby(['epic','rep','kind'])[g].nunique().eq(1).all()
    assert x.groupby(['epic','rep','kind']).sign.sum().eq(0).all()
    assert np.isclose(prediction().wt.sum(),1.)
    z=pd.read_csv(R/'synthetic.csv')
    assert len(z)==24 and (z.qualify==z.kind.eq('core')).all()
    from repeat079_synthetic import verify as synthetic_verify
    replay=synthetic_verify()
    assert len(replay)==len(z) and np.array_equal(replay.qualify,z.qualify)
    exercise()
def inputs():
    deps=dependencies([Path(x)for x in ['repeat079_freeze.py','repeat079_model.py','repeat079_prior.py','repeat079_calibrate.py','repeat079_select.py',
                         'repeat079_rehearse.py','repeat079_synthetic.py']])
    deps.update(files());deps.update(COMPARISONS)
    deps.update(p for p in R.rglob('*')if p.is_file()and '__pycache__'not in str(p)and p not in (REG,SEAL))
    deps.update([ORIGINAL,D/'interlock/registration.json',D/'interlock/seal.json',D/'stellar.csv',D/'history.csv',D/'fill_track/known.csv',
        D/'split.json',D/'pdc.json',D/'pdc_inputs.csv',D/'inputs.csv',Path('findings/interlock/sha256.json'),Path('findings/clock_stress/sha256.json')])
    for a in ('everest','everest2'):
        deps.update([D/a/'receipts.csv',D/a/'split.json'])
    deps.update((D/'interlock/imports').glob('*.py'))
    for p in deps:
        b=p.read_bytes()
        assert len(b)<5000000 and (b'/' + b'Users/')not in b,p
        if p.suffix=='.gz':assert (b'/' + b'Users/')not in gzip.decompress(b),p
    return deps
def register():
    assert not REG.exists()and not SEAL.exists()
    capacity()
    preflight()
    people=sorted(inputs())
    spec=dict(utc=stamp(),purpose='C18 transfer calibration on 37 previously exposed discovery comparison systems only',
         prohibition='No target. All unallocated exposures, including all C16 and TESS, remain closed. No new observations or network.',
         scope='Exact hashed EVEREST FCOR and K2SFF pairs plus mission TIME and SAP_QUALITY. Comparison access only after independent remote verification.',
         gate='Frozen conjunctive sign-symmetric checks in PROTOCOL.md and repeat079_calibrate.py. Even success authorizes no target exposure.',
         exposures=PASSAGES,prior=MASTER,inputs={str(p):sha(p.read_bytes())for p in people})
    pin(REG,blob(spec));key=sha(REG.read_bytes())
    pin(SEAL,blob(dict(utc=spec['utc'],registration_sha256=key,passages_sha256=PASSAGES,prior_sha256=sha((R/'conditional.csv.gz').read_bytes()))))
    print('Locked',len(people),key,'seal',sha(SEAL.read_bytes()),flush=True)
if __name__=='__main__':
    if sys.argv[1:]==['--create']:register()
    elif len(sys.argv)==3 and sys.argv[1]=='--check':
        r=hashes(sys.argv[2]);preflight();print('Verified',len(r['inputs']),'inputs and comparison-only preflight')
    else:raise RuntimeError('Use --create or --check SHA')
