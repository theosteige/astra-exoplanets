"""Register the single outer clock for EPIC 211410771 before opening Campaign 16."""
from pathlib import Path
import argparse
import csv
import json
import numpy as np
import pandas as pd
from coherent771 import E,CASE,ROOT,SEAL,verify,SURVEY,roster,data
from coherent771_score import read,TEST_CYCLES,PRODUCTS
from acquire import A,D,stamp,sha,product
from check_products import address
from precision_freeze import dependencies
from nearby_catalog import pin

TEST=CASE/'c16'
REG=TEST/'registration.json'
LOCK=TEST/'seal.json'
RESULT=TEST/'verdict.json'


def pack(o):
    return (json.dumps(o,sort_keys=True,indent=2,allow_nan=False)+'\n').encode()


def sources():
    return dict(FCOR=address(E,16,'ever'),PDC=address(E,16,'mast'),
                SFF='https://archive.stsci.edu/hlsps/'+product(E,16))


def inputs():
    verify()
    docs=[D/'coherent/split.json',ROOT/'sha256.json']
    paths=dependencies(Path().glob('coherent771*.py'))
    paths.update(docs)
    paths.update(Path(k)for k in json.loads(docs[0].read_bytes())['inputs'])
    paths.update(Path(k)for k in json.loads(docs[1].read_bytes()))
    paths.update([D/'pdc_inputs.csv',D/'pdc.json',TEST/'protocol.md'])
    paths.update(p for p in CASE.iterdir()if p.is_file())
    return {str(p):sha(p.read_bytes())for p in sorted(paths)}


def check():
    for folder in ('test','train','pdc','everest_light','everest_prefix','optics'):
        assert not any((A/folder).glob(f'{E}*16.*')),folder
    assert not any((A/'checks'/str(E)).glob('*_16.*'))
    assert not any(r['epic']==str(E)for r in csv.DictReader((D/'coherent/c16_inventory.csv').open()))
    a=roster()[E]
    assert a.train==(5,18)and a.test==(16,)
    row=next(q for q in csv.DictReader((D/'coherent/sample.csv').open())if int(q['epic'])==E)
    assert row['external_use']=='forbidden'and row['external_overlap']=='True'and row['c16_role']=='reserved'
    assert min(float(row[k])for k in ('C16_arcsec','pair_arcsec'))>105.
    return row


def record():
    if LOCK.exists() or REG.exists():raise RuntimeError('Refusing to overwrite a lock')
    items=inputs()
    row=check()
    e,p,d,g,h=np.median(read(),axis=0)
    forecasts=pd.read_csv(CASE/'forecast.csv')
    pred=forecasts[forecasts.campaign==16]
    assert list(pred.cycle)==list(TEST_CYCLES)
    doc=dict(epic=E,tic=int(row['tid']),gaia=row['Gaia'],aliases=row['tm_name'],campaign=16,
             discovery=[5,18],external='forbidden',prior_overlap='TESS roster only. No TESS access in this analysis.',
             original_seal=SEAL,survey=SURVEY,inputs=items,sources=sources(),cycles=TEST_CYCLES,
             clock=dict(epoch_bkjd=e,period_d=p,duration_d=d,ingress_fraction=g,depth_ppm=h),
             predictions=pred.to_dict('records'),rule='coherent771_score.assess_all',
             decision='Require remote confirmation and separate prior-art clearance before test acquisition')
    pin(REG,pack(doc))
    pin(LOCK,pack(dict(epic=E,campaign=16,utc=stamp(),registration_sha256=sha(REG.read_bytes()))))
    print('Files',len(items),'seal',sha(LOCK.read_bytes()),'registration',sha(REG.read_bytes()))


def permit(digest,online=False):
    if not __debug__:raise ValueError('Assertions must be enabled')
    if len(digest)!=64 or sha(LOCK.read_bytes())!=digest:raise RuntimeError('Wrong seal')
    seal=json.loads(LOCK.read_bytes())
    if sha(REG.read_bytes())!=seal['registration_sha256']:raise RuntimeError('Changed registration')
    q=json.loads(REG.read_bytes())
    if q['original_seal']!=SEAL or q['survey']!=SURVEY or q['external']!='forbidden':raise RuntimeError('Wrong source')
    if q['epic']!=E or seal['epic']!=E or q['campaign']!=16 or seal['campaign']!=16:raise RuntimeError('Wrong target')
    for key,want in q['inputs'].items():
        if sha(Path(key).read_bytes())!=want:raise ValueError('Changed input '+key)
    verify(local=not online)
    assert roster()[E].test==(16,) and q['sources']==sources()
    assert q['cycles']==list(TEST_CYCLES)and set(PRODUCTS)==set(q['sources'])
    return q


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    g=parser.add_mutually_exclusive_group(required=True)
    g.add_argument('--register',action='store_true')
    g.add_argument('--verify',metavar='DIGEST')
    g.add_argument('--restore',metavar='DIGEST',help='Restore only C5 and C18 inputs')
    arg=parser.parse_args()
    if arg.register:record()
    else:
        doc=permit(arg.verify or arg.restore,online=bool(arg.restore))
        if arg.restore:
            for c in (5,18):data(c)
        print('Verified',len(doc['inputs']),'files for EPIC',E)
