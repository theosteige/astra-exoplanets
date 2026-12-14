"""Prospective clock test. No C16 observations are needed to create the registration."""
import argparse
import csv
import json
from pathlib import Path
import numpy as np
import pandas as pd
from coherent187 import E,CASE,ROOT,SEAL,authorize,roster,receipts,clock
from coherent187_score import PRODUCTS,MAIN,ADDED,inner,read
from acquire import A,D,stamp,sha,product
from check_products import address
from nearby_catalog import pin
from precision_freeze import dependencies

TEST=CASE/'c16'
REG=TEST/'registration.json'
LOCK=TEST/'seal.json'
RESULT=TEST/'verdict.json'


def pack(o):
    return (json.dumps(o,sort_keys=True,indent=2,allow_nan=False)+'\n').encode()


def sources():
    return dict(FCOR=address(E,16,'ever'),PDC=address(E,16,'mast'),
                SFF='https://archive.stsci.edu/hlsps/'+product(E,16))


def inventory():
    spec=authorize(SEAL)
    first={Path(key):value for key,value in spec['inputs'].items()}
    survey=ROOT/'sha256.json'
    for name,expected in json.loads(survey.read_bytes()).items():
        item=Path(name)
        assert sha(item.read_bytes())==expected
        first[item]=expected
    paths=dependencies(Path().glob('coherent187*.py'))
    paths.update(first)
    paths.update([D/'coherent/split.json',D/'pdc_inputs.csv',D/'pdc.json',survey,TEST/'protocol.md'])
    paths.update(p for p in CASE.iterdir()if p.is_file())
    return {str(p):sha(p.read_bytes())for p in sorted(paths)}


def unopened():
    for sub in ('test','train','pdc','everest_light','everest_prefix','optics'):
        assert not any((A/sub).glob(f'{E}*16.*')),sub
    assert not any((A/'checks'/str(E)).glob('*_16.*'))
    assert not any(r['epic']==str(E)for r in csv.DictReader((D/'coherent/c16_inventory.csv').open()))


def record():
    if LOCK.exists() or REG.exists():raise RuntimeError('Refusing to change an existing seal')
    items=inventory()
    unopened()
    st=roster()[E]
    assert st.train==(5,18)and st.test==(16,)and st.role=='masked_prior'
    q=pd.read_csv(CASE/'forecast.csv')
    pred=q[q.campaign==16]
    assert set(pred.half_index)==set(MAIN+ADDED) and len(pred)==4
    assert {j for j in pred.half_index if j%2}==set(ADDED)
    assert len(receipts())==36
    science=pd.read_csv(D/'coherent/sample.csv',dtype={'Gaia':str})
    row=science[science.epic==E].iloc[0]
    assert row.C16_arcsec>105 and row.pair_arcsec>105 and row.external_use=='forbidden'
    a=read()
    e,p,d,g,h=np.median(a,axis=0)
    doc=dict(epic=E,tic=int(row.tid),gaia=str(int(row.Gaia)),campaign=16,discovery=[5,18],external='forbidden',
             original_seal=SEAL,selection=items[str(survey_path())],inputs=items,
             clocks=dict(epoch_bkjd=e,long_d=p,short_d=p/2.,duration_d=d,ingress_fraction=g,depth_ppm=h),
             inner=inner(),predictions=pred.to_dict('records'),main=MAIN,added=ADDED,
             sources=sources(),rule='coherent187_score.classify',period_odds=10.,
             decision='Require remote confirmation and separate literature clearance before test acquisition')
    pin(REG,pack(doc))
    pin(LOCK,pack(dict(epic=E,campaign=16,utc=stamp(),registration_sha256=sha(REG.read_bytes()))))
    print('Files',len(items),'seal',sha(LOCK.read_bytes()),'registration',sha(REG.read_bytes()))


def survey_path():
    return ROOT/'sha256.json'


def permit(digest,online=False):
    if not __debug__:raise ValueError('Use Python with assertions enabled')
    if len(digest)!=64 or sha(LOCK.read_bytes())!=digest:raise RuntimeError('Unknown seal')
    seal=json.loads(LOCK.read_bytes())
    if sha(REG.read_bytes())!=seal['registration_sha256']:raise RuntimeError('Changed registration')
    q=json.loads(REG.read_bytes())
    if q['original_seal']!=SEAL or q['discovery']!=[5,18]or q['external']!='forbidden':raise RuntimeError('Wrong assignment')
    if q['epic']!=E or seal['epic']!=E or q['campaign']!=16 or seal['campaign']!=16:raise RuntimeError('Wrong target')
    for key,digest_ in q['inputs'].items():
        if sha(Path(key).read_bytes())!=digest_:raise ValueError('Changed input '+key)
    authorize(SEAL,local=not online)
    assert roster()[E].test==(16,) and q['sources']==sources()
    assert q['main']==list(MAIN)and q['added']==list(ADDED)and list(sorted(PRODUCTS))==list(sorted(q['sources']))
    return q


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    g=parser.add_mutually_exclusive_group(required=True)
    g.add_argument('--register',action='store_true')
    g.add_argument('--verify',metavar='DIGEST')
    a=parser.parse_args()
    if a.register:record()
    else:
        q=permit(a.verify)
        print('Verified',len(q['inputs']),'files with test still locked for network access')
