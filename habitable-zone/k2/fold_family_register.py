"""Freeze all three proposed K2 forecasts under one digest. No held-out measurements."""
import json
import argparse
import csv
from pathlib import Path
import pandas as pd
import numpy as np
from acquire import A,D,stamp,sha,product
from check_products import address
from precision_freeze import dependencies
from nearby_catalog import pin
from fold_family import FOLDER,FAMILY,PRODUCTS,load,studies
from fold_aperture import ROOT,OUT,PLAN,ARCHIVE,SEAL,SURVEY,verify
from coherent_data import authorize,roster,original
import pdc

TEST=FOLDER/'c16'
REG=TEST/'registration.json'
LOCK=TEST/'seal.json'
CODE=('fold_aperture','fold_rotation','fold_stability','fold_geometry','fold_family',
      'fold_family_score','fold_family_test','fold_family_register')


def pack(v):
    return (json.dumps(v,indent=2,sort_keys=True,allow_nan=False)+'\n').encode()


def sources(e):
    if e not in FAMILY:raise ValueError('Unexpected EPIC')
    return dict(FCOR=address(e,16,'ever'),PDC=address(e,16,'mast'),
                SFF='https://archive.stsci.edu/hlsps/'+product(e,16))


def keys():
    verify()
    paths=dependencies(Path(label+'.py')for label in CODE)
    paths.update([D/'coherent/split.json',D/'pdc_inputs.csv',D/'pdc.json',ARCHIVE,TEST/'protocol.md'])
    paths.update(Path(k)for k in json.loads((D/'coherent/split.json').read_bytes())['inputs'])
    paths.update(Path(k)for k in json.loads(ARCHIVE.read_bytes()))
    paths.update(p for p in OUT.iterdir()if p.is_file())
    paths.update(p for p in (OUT/'initial').iterdir()if p.is_file())
    paths.update(p for p in FOLDER.iterdir()if p.is_file())
    files={str(p):sha(p.read_bytes())for p in sorted(paths)}
    for k,v in json.loads(PLAN.read_bytes())['inputs'].items():assert files[k]==v
    return files


def check(e):
    if e not in FAMILY:raise ValueError('Invalid EPIC')
    for folder in ('test','train','pdc','everest_light','everest_prefix','optics'):
        assert not any((A/folder).glob(f'{e}*16.*')),folder
    assert not any((A/'checks'/str(e)).glob('*_16.*'))
    assert not any(r['epic']==str(e)for r in csv.DictReader((D/'coherent/c16_inventory.csv').open()))
    r=roster()[e]
    assert r.train==(5,18)and r.test==(16,)
    row=next(q for q in csv.DictReader((D/'coherent/sample.csv').open())if int(q['epic'])==e)
    assert row['external_use']=='forbidden'and row['c16_role']=='reserved'
    assert min(float(row[k])for k in ('C16_arcsec','pair_arcsec'))>105.
    return row


def registration():
    if LOCK.exists()or REG.exists():raise RuntimeError('Refusing to overwrite a lock')
    materials=keys()
    cases={}
    forecasts=pd.read_csv(FOLDER/'times.csv')
    for e,cycles in FAMILY.items():
        row=check(e)
        epoch,p,d,g,h=np.median(load(e),axis=0)
        pred=forecasts[(forecasts.epic==e)&(forecasts.source=='FCOR')]
        assert list(pred.cycle)==list(cycles)
        cases[str(e)]=dict(epic=e,tic=int(row['tid']),gaia=row['Gaia'],twomass=row['tm_name'],
                previous_tess_overlap=row['external_overlap'],campaign=16,cycles=cycles,sources=sources(e),
                clock=dict(epoch_bkjd=epoch,period_d=p,duration_d=d,ingress_fraction=g,depth_ppm=h),
                predictions=pred.to_dict('records'))
    doc=dict(discovery=[5,18],external='forbidden',original_seal=SEAL,survey=SURVEY,
             inputs=materials,cases=cases,n=3,adjustment='family_rank = min(1, 3 * phase_rank)',
             rule='fold_family_score.classify',release='Each member requires explicit independent release after remote timestamp',
             disclosure='Lead researcher encountered a published C16 stellar rotation value only for EPIC 211908826 and did not relay it. No transit prediction, C16 dates or fluxes supplied by the snippet. All choices use C5 and C18.')
    pin(REG,pack(doc))
    pin(LOCK,pack(dict(epics=list(FAMILY),campaign=16,utc=stamp(),registration_sha256=sha(REG.read_bytes()))))
    print('Files',len(materials),'seal',sha(LOCK.read_bytes()),'registration',sha(REG.read_bytes()))


def permit(digest,online=False):
    if not __debug__:raise RuntimeError('Assertions required')
    if len(digest)!=64 or sha(LOCK.read_bytes())!=digest:raise ValueError('Wrong seal')
    s=json.loads(LOCK.read_bytes())
    if sha(REG.read_bytes())!=s['registration_sha256']:raise ValueError('Changed registration')
    q=json.loads(REG.read_bytes())
    if q['original_seal']!=SEAL or q['survey']!=SURVEY or q['external']!='forbidden':raise ValueError('Wrong selection')
    if q['discovery']!=[5,18]or s['epics']!=list(FAMILY)or q['n']!=3 or s['campaign']!=16:raise ValueError('Changed family')
    for file,want in q['inputs'].items():
        if sha(Path(file).read_bytes())!=want:raise ValueError('Changed input '+file)
    authorize(SEAL,local=not online)
    assert set(q['cases'])==set(map(str,FAMILY))
    for e,cycles in FAMILY.items():
        item=q['cases'][str(e)]
        assert roster()[e].test==(16,)and item['campaign']==16 and item['epic']==e
        assert list(cycles)==item['cycles']and sources(e)==item['sources']
    return q


def restore():
    prior=pd.read_csv(OUT/'inputs.csv')
    assert len(prior)==198
    for row in prior.itertuples():
        assert row.campaign in (5,18)
        original(row.epic,row.campaign)
        _,m=pdc.load(row.epic,row.campaign)
        assert m['sha256']==row.PDC
    print('Verified 198 previously assigned visits, C5+C18 only.')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    g=p.add_mutually_exclusive_group(required=True)
    g.add_argument('--register',action='store_true')
    g.add_argument('--verify',metavar='DIGEST')
    g.add_argument('--restore',metavar='DIGEST')
    args=p.parse_args()
    if args.register:registration()
    else:
        q=permit(args.verify or args.restore,online=bool(args.restore))
        if args.restore:restore()
        print('Verified',len(q['inputs']),'family inputs.')
