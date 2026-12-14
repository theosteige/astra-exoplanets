"""Build or verify the prospective EPIC 211642289 C16 family lock."""
from pathlib import Path
import argparse,json
import pandas as pd
import numpy as np
from r289_predict import (EPIC,TIC,GAIA,DISCOVERY,PRIOR,RELEASE,HOST,DEST,FOLD,ROOT,TEST,
                          LOCK,PLAN,CLOCKS,WEIGHTS,FIELDS,SPAN,pack,verify,get,pin,sha,stamp)
from precision_freeze import dependencies
from check_products import address
from acquire import A,product,paths


def sources():
    return dict(FCOR=address(EPIC,16,'ever'),PDC=address(EPIC,16,'mast'),
                K2SFF='https://archive.stsci.edu/hlsps/'+product(EPIC,16))


def manifest():
    found=dependencies(Path('r289_'+k+'.py')for k in ('register','test','score','predict','controls'))
    for f,k in ((DEST/'lock.json','files'),(Path('design/coherent/split.json'),'inputs'),(FOLD/'release.json',None)):
        report=json.loads(f.read_bytes())
        found.add(f)
        found.update(Path(name)for name in (report[k]if k else report))
    found.update(p for p in ROOT.iterdir()if p.is_file())
    found.update((TEST/'PROTOCOL.md',Path('design/history.csv')))
    return {str(f):sha(f.read_bytes())for f in sorted(found)}


def empty():
    # Check names only, with no inspection of a protected product.
    prior=list(paths(EPIC,16,'test'))
    prior.extend(x for x in (A/'test').glob(str(EPIC)+'*16*'))
    if any(x.exists()for x in prior):raise ValueError('Earlier C16 access is disqualifying')


def fields():
    clocks={}
    f=pd.read_csv(ROOT/'forecasts.csv')
    g=pd.read_csv(ROOT/'physical.csv')
    for name in CLOCKS:
        x=get(name)
        values=dict(zip(FIELDS,np.median(x,axis=0)))
        t=f[f.clock==name].copy()
        assert len(t)>=2
        for v in t.itertuples():
            assert abs(v.median-np.median(x[:,0]+v.cycle*x[:,1]))<1.e-7
        h=g[g.clock==name]
        assert len(h)==10 and (h.optimistic==name.endswith('full')).all()
        assert (h.conservative==name.endswith('full')).all()
        clocks[name]=dict(median=values,draw_file=str(ROOT/(name+'.csv.gz')),
           predictions=t.to_dict('records'),host_bracket=h[h.scenario=='bracket'].to_dict('records'))
    return clocks


def register():
    if LOCK.exists()or PLAN.exists():raise ValueError('Registration already exists')
    verify()
    empty()
    controls=pd.read_csv(ROOT/'signed_controls.csv')
    assert len(controls)==168
    for tag,expect in [('ideal','miss'),('one_event','miss'),('no_coverage','insufficient_coverage'),
                       ('hide_extra','unresolved_period')]:
        assert expect in set(controls.loc[controls.kind==tag,'verdict'])
    for name in CLOCKS:
        z=controls[(controls.kind=='ideal')&(controls.injected==name)]
        assert set(z.verdict)=={'recovered_'+name,'signed_control_alert'}
    x=fields()
    b=pack(dict(epic=EPIC,tic=TIC,gaia=GAIA,campaign=16,training=[5,18],external='forbidden',
        discovery_sha256=DISCOVERY,coherent_sha256=PRIOR,discovery_release=RELEASE,host_sha256=HOST,
        auxiliary_exclusions=[211757404,211886612],sources=sources(),draw_counts=WEIGHTS,
        admissible_bkjd=SPAN,clocks=x,inputs=manifest(),decision='r289_score.classify',
        primary='EVEREST FCOR. Test all four periods with identical cuts for dimmings and brightenings.',
        family='One-sided dimming rank multiplied by four within this family. Report eight-test ranks too.',
        release='Requires remote confirmation and separate signed-off public-priority check before read.'))
    pin(PLAN,b)
    pin(LOCK,pack(dict(epic=EPIC,campaign=16,utc=stamp(),registration_sha256=sha(b))))
    print('Registration',sha(b),'seal',sha(LOCK.read_bytes()),'inputs',len(json.loads(b)['inputs']))


def permit(digest,online=False):
    if not __debug__:raise RuntimeError('Use Python without optimization flags')
    b=LOCK.read_bytes()
    if len(digest)!=64 or sha(b)!=digest:raise ValueError('Wrong seal')
    seal=json.loads(b)
    assert seal['epic']==EPIC and seal['campaign']==16
    assert seal['registration_sha256']==sha(PLAN.read_bytes())
    doc=json.loads(PLAN.read_bytes())
    assert doc['epic']==EPIC and doc['campaign']==16 and doc['external']=='forbidden'and doc['training']==[5,18]
    assert doc['sources']==sources()and doc['discovery_sha256']==DISCOVERY and doc['coherent_sha256']==PRIOR
    assert doc['draw_counts']==WEIGHTS and set(doc['clocks'])==set(CLOCKS)
    assert doc['auxiliary_exclusions']==[211757404,211886612]
    for name,want in doc['inputs'].items():
        if sha(Path(name).read_bytes())!=want:raise ValueError('Changed input '+name)
    verify(online=online)
    assert pack(fields())==pack(doc['clocks'])
    return doc


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    group=parser.add_mutually_exclusive_group(required=True)
    group.add_argument('--register',action='store_true')
    group.add_argument('--verify',metavar='SEAL')
    args=parser.parse_args()
    if args.register:register()
    else:
        config=permit(args.verify)
        print('Verified',len(config['inputs']),'inputs for EPIC',config['epic'])
