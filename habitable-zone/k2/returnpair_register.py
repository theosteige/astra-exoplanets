"""Freeze both C16 predictions, source permissions, and all prior diagnostics."""
from pathlib import Path
from functools import lru_cache
import json,gzip,re,sys
import numpy as np
import pandas as pd
from returnpair_predict import ROOT,OUT,ANCHOR,NOTES,data,TRIALS,N,G,O,R,F,read_draws,sha,pin
from returnpair_score import FAMILY
from returnpair_guard import check as guards
from returnpair_quality import test as projection_test
from precision_freeze import dependencies
from acquire import A,D,stamp,product,paths,sample
from check_products import address
PLAN=ROOT/'registration.json';SEAL=ROOT/'seal.json'
EPICS=(211401870,212005981)
SOURCES=('FCOR','K2SFF','STATUS')
def encode(a):
    return (json.dumps(a,indent=2,sort_keys=True,allow_nan=False,default=lambda v:v.item()if isinstance(v,np.generic)else str(v))+'\n').encode()
def urls(e):
    if e not in EPICS:raise ValueError('Not in the two C16 targets')
    return dict(FCOR=address(e,16,'ever'),K2SFF='https://archive.stsci.edu/hlsps/'+product(e,16),STATUS=address(e,16,'mast'))
def storage(e,key):
    if e not in EPICS or key not in SOURCES:raise ValueError('Scope')
    if key=='K2SFF':return paths(e,16,'test')
    p=A/'test'/(str(e)+('_ever16.fits.gz'if key=='FCOR'else '_16.status.npz'))
    return p,p.with_suffix('.json')
def empty():
    for e in EPICS:
        existing=list((A/'test').glob(str(e)+'*16*'))
        if existing:raise RuntimeError('Earlier test product for '+str(e))
        if any((A/'checks'/str(e)).glob('*_16*')):raise RuntimeError('Earlier checks product')
        for label in SOURCES:
            if any(x.exists()for x in storage(e,label)):raise RuntimeError('Earlier receipt present')
    if (OUT/'authorization.json').exists():raise RuntimeError('Existing release')
def static_check():
    q=data()[0]
    assert sha((G/'registration.json').read_bytes())==ANCHOR and sha((O/'sha256.json').read_bytes())==NOTES
    a=q[q.role=='primary'];assert tuple(a.key)==TRIALS and set(a.epic)==set(EPICS)
    others=pd.read_csv(ROOT/'alternatives.csv')
    assert len(others)==24 and set(others.key)==set(q.loc[q.epic.isin(EPICS),'key'])
    v=pd.read_csv(ROOT/'predictions.csv');d=read_draws()
    assert len(d)==10 and set(d)==set(others.loc[others.role!='inactive','key'])
    for b in others.itertuples():
        z=v[v.key.eq(b.key)]
        assert len(z)==b.expected_windows
        assert np.max(abs(z.bkjd-(b.epoch_bkjd+z.cycle*b.period_d)))<1.e-7
        if b.key in d:
            arr=d[b.key];assert arr.shape==(N,5) and np.isfinite(arr).all()
            assert np.allclose(np.median(arr[:,:2],axis=0),[b.epoch_bkjd,b.period_d],rtol=0.,atol=1.e-8)
    assert FAMILY==4 and set(v.loc[v.role.eq('primary'),'epic'])==set(EPICS)
    for e in EPICS:
        assert sample()[e].train==(5,18)and sample()[e].test==(16,)
        assert 16 not in sample()[e].train
    k=pd.read_csv(ROOT/'band'/'known.csv')
    assert len(k)==8 and k[k.sign==1].recovered.all()and not k[k.sign==-1].recovered.any()
    m=pd.read_csv(ROOT/'band'/'controls.csv.gz')
    assert len(m)==452 and m.groupby(['key','experiment','draw','injected']).sign.sum().eq(0).all()
    sim=m[m.experiment.ne('resampled')]
    assert set(sim[sim.recovered].experiment)=={'transit'} and len(sim[sim.recovered])==4
    assert not m[m.injected!=m.sign].recovered.any()
    guards()
    projection_test()
    return a
def files():
    files=set(dependencies(Path(p)for p in ('returnpair_band.py','returnpair_clean.py','returnpair_controls.py','returnpair_guard.py',
              'returnpair_masked.py','returnpair_predict.py','returnpair_quality.py','returnpair_register.py','returnpair_score.py','returnpair_test.py','returnpair_safety.py')))
    for p in (G/'registration.json',O/'sha256.json'):
        v=json.loads(p.read_bytes());files.update(Path(k)for k in v.get('inputs',v))
    files.update({G/'registration.json',G/'seal.json',O/'sha256.json',D/'pdc.json',D/'reseed/c16.csv',
         Path('findings/reseed/quality.csv'),Path('findings/multi_checks/README.md'),Path('findings/multi_checks/trials.json')})
    files.update(p for p in ROOT.rglob('*')if p.is_file()and p not in(PLAN,SEAL))
    return files
def register():
    if PLAN.exists()or SEAL.exists():raise RuntimeError('Already sealed')
    a=static_check();empty()
    paths0=files();manifest={}
    for p in sorted(paths0):
        b=p.read_bytes();assert len(b)<5000000 and (b'/'+b'Users/')not in b,p
        if p.suffix=='.gz':assert b'/'+b'Users/'not in gzip.decompress(b),p
        manifest[str(p)]=sha(b)
    when=stamp()
    items={str(i):dict(epic=i,campaign=16,key=a.loc[a.epic.eq(i),'key'].item(),sources=urls(i),role='low reliability'if i==211401870 else 'primary')for i in EPICS}
    doc=dict(utc=when,targets=items,inputs=manifest,history=ANCHOR,discovery_results=NOTES,
       permits='C16 only. Exactly FCOR first table, K2SFF default aperture, and standard mission TIME plus SAP_QUALITY only. No PDC flux.',
       tests=2,signs=2,phase_multiplier=FAMILY,locked_predictions=sha((ROOT/'predictions.csv').read_bytes()),
       prior='Previously viewed discovery campaigns C5 and C18. No access here to any C16 exposures in either direction. Earlier outcomes remain spent.',
       decision='returnpair_clean.evaluate using returnpair_score.verdict. Only primary clocks can pass. Opposite signs count.',
       release='Requires separate explicit authorization after independently verified remote checkpoint. No TESS or other instruments.')
    pin(PLAN,encode(doc));h=sha(PLAN.read_bytes())
    pin(SEAL,encode(dict(utc=when,registration_sha256=h,targets=list(EPICS),clocks=list(TRIALS),predictions=doc['locked_predictions'])))
    print('Seal',sha(SEAL.read_bytes()),'forecast',doc['locked_predictions']);verify(h)
def verify(digest):
    if not __debug__ or sha(PLAN.read_bytes())!=digest:raise RuntimeError('Bad C16 family release')
    doc=json.loads(PLAN.read_bytes());seal=json.loads(SEAL.read_bytes())
    assert seal['registration_sha256']==digest and seal['clocks']==list(TRIALS)and seal['targets']==list(EPICS)
    assert seal['predictions']==doc['locked_predictions']==sha((ROOT/'predictions.csv').read_bytes())
    for p,h in doc['inputs'].items():
        if sha(Path(p).read_bytes())!=h:raise ValueError('Changed input '+p)
    assert doc['history']==ANCHOR and doc['discovery_results']==NOTES and doc['phase_multiplier']==4
    assert set(doc['targets'])==set(map(str,EPICS))
    for k,e in zip(TRIALS,EPICS):
        a=doc['targets'][str(e)]
        assert a['campaign']==16 and a['epic']==e and a['key']==k and a['sources']==urls(e)
    static_check()
    print('Verified',digest,len(doc['inputs']),'dependencies, both targets, 24 fixed discovery clocks.')
    return doc
if __name__=='__main__':
    if sys.argv[1:]==['--create']:register()
    elif len(sys.argv)==3 and sys.argv[1]=='--check':verify(sys.argv[2])
    elif sys.argv[1:]==['--preflight']:static_check();empty()
    else:raise RuntimeError('--check SHA, --preflight or --create')
