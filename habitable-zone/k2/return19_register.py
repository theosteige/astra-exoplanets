"""Register the two one-event C19 tests with an immutable C12 discovery release."""
from pathlib import Path
import argparse,json,sys
import pandas as pd
from precision_freeze import dependencies
from acquire import stamp
from pdc import disk
from coherent_data import offline
from return19_catalog import DEST
from return19_data import verify,inputs,COMP,CASES,DISC,LOCK,ARC,encoded,sha,pin
from return19_controls import POSITIVES,main as controls
from return19_mock import main as mock


def expand(paths,p):
    packet=json.loads(p.read_bytes())
    files=packet.get('files',packet)
    for name,expected in files.items():
        path=Path(name)
        assert sha(path.read_bytes())==expected,name
        paths.add(path)
    paths.add(p)


def known():
    rows=[]
    for e in sorted(POSITIVES):
        raw,meta=disk(e,5);m=json.loads(meta.read_bytes())
        assert (m['epic'],m['camp'])==(e,5)and sha(raw.read_bytes())==m['npz']
        rows.append({k:m[k]for k in ('epic','camp','url','sha256','npz','size')})
    pin(DEST/'known_hashes.csv',pd.DataFrame(rows).to_csv(index=False,lineterminator='\n').encode())


def freeze():
    sys.addaudithook(offline)
    if not __debug__:raise RuntimeError('Assertions must be enabled')
    if not LOCK.exists():assert not ARC.exists()
    x=inputs();known();controls();mock()
    pool=dependencies([Path('return19_'+name+'.py')for name in ('catalog','controls','data','mock','register','score','test')])
    disc=Path('findings/tail19/release.json')
    assert sha(disc.read_bytes())==DISC
    for p in [disc,Path('design/tail19/split.json'),Path('design/quality19/lock.json')]:expand(pool,p)
    pool.update(Path(k) for k in ['design/pdc.json','design/pdc_inputs.csv','design/everest/sample.csv',
        'design/history.csv','design/inputs.csv','design/sample.csv','design/split.json',
        'design/host_inventory/c19_ids.txt.gz','design/host_inventory/refreshed_masks.csv.gz',
        'design/host_inventory/assessed.csv.gz','coherent.cpp','sequence_k2.cpp','singlefold.cpp'])
    pool.update(DEST/k for k in ['PROTOCOL.md','sample.csv','targets.csv','guards.json','selection.csv',
                'adjusted.csv','positive.csv','synthetic.csv','mock.json','known_hashes.csv'])
    assert all('archive'not in k.parts and 'tmp'not in k.parts for k in pool)
    when=json.loads(LOCK.read_bytes())['utc'] if LOCK.exists()else stamp()
    record=dict(utc=when,campaign=19,discovery=DISC,cases=list(CASES),comparisons=COMP,
        scope='Campaign 19 MAST long-cadence light curves for these 42 rows only, all retained cadences 167743 through 168097 inclusive. All external and other campaign measurements remain excluded.',
        roles={str(e):list(map(int,x.loc[x.host==e,'epic']))for e in CASES},
        family=2,registered_cycles={'246296954':24,'245953583':18},
        files={str(k):sha(k.read_bytes())for k in sorted(pool)})
    pin(LOCK,encoded(record))
    digest=sha(LOCK.read_bytes())
    verify(digest)
    print(len(pool),'inputs and',len(x),'assignments verified.',digest)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    group=parser.add_mutually_exclusive_group(required=True)
    group.add_argument('--freeze',action='store_true')
    group.add_argument('--verify',metavar='SHA256')
    args=parser.parse_args()
    if args.freeze:freeze()
    else:
        assert len(verify(args.verify))==42
        print('Verified',args.verify)
