"""Reproduce the single-visit K2 search without reading any held-out campaign."""
import argparse
from pathlib import Path
import os
import json
import tempfile

for var in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS',
            'VECLIB_MAXIMUM_THREADS','NUMEXPR_NUM_THREADS','BLIS_NUM_THREADS'):
    os.environ[var]='1'

import pandas as pd
from acquire import sha
from precision_catalog import OUT
from precision_freeze import main as check_cohort
import precision_fetch as src
import precision_search as scan

SEAL='bafdd5f11b634ccf276b5a03d8fe1afd4636fa582396b7f30aab4d464e9d4811'


def verified():
    src.authorize(SEAL)
    check_cohort()
    products=json.loads((scan.DEST/'sha256.json').read_bytes())
    for f,want in products.items():
        if sha(Path(f).read_bytes())!=want:
            raise ValueError('Changed product: '+f)
    receipt=pd.read_csv(OUT/'receipts.csv')
    assert len(receipt)==len(src.roster()) and receipt.epic.is_unique
    for row in receipt.itertuples():
        r=src.allowed(row.epic,row.train)
        assert r.role==row.role and row.train not in (101,111)
    manifest=pd.read_csv(scan.DEST/'inventory.csv')
    assert sorted(receipt.epic)==sorted(manifest.epic)
    print('Verified',len(products),'products and',len(manifest),'K2 assignments.',flush=True)


def supplemental():
    import precision_stress as stress
    import precision_vet as vet
    import precision_null as null
    rows=[];events=[];rotation=[]
    for _,r in pd.read_csv(scan.DEST/'leaders.csv').iterrows():
        summary,ev,rot=stress.evaluate(int(r.epic),r)
        rows+=summary;events+=ev;rotation+=rot
    scan.save('stress',rows);scan.save('stress_events',events);scan.save('rotation',rotation)
    vet.main()
    null.common()
    null.shuffles()
    null.population()


def reproduce(offline,extra):
    if offline:
        import sys
        def local_only(event,args):
            if event in ('socket.connect','socket.getaddrinfo'):
                raise RuntimeError('A local file is absent from the offline cache')
        sys.addaudithook(local_only)
    src.fetch()
    official=scan.DEST
    with tempfile.TemporaryDirectory(prefix='k2-precision-')as temp:
        scan.DEST=Path(temp)
        try:
            scan.search()
            if extra:
                supplemental()
            same=0
            tables=sorted(scan.DEST.glob('*.csv'))
            for result in tables:
                other=official/result.name
                if sha(result.read_bytes())!=sha(other.read_bytes()):
                    pd.testing.assert_frame_equal(pd.read_csv(result),pd.read_csv(other),
                                                   check_exact=False,atol=1.e-6,rtol=1.e-7)
                    print('Matched to numerical tolerance',result.name,flush=True)
                else:
                    same+=1
            expected=set(p.name for p in official.glob('*.csv')) if extra else {
                name+'.csv' for name in ['inventory','controls','trials','tests','events','leaders','injections']}
            assert {p.name for p in tables}==expected
            print('Recalculated',len(tables),'tables,',same,'byte-identical.',flush=True)
        finally:
            scan.DEST=official
    verified()


if __name__=='__main__':
    os.chdir(Path(__file__).resolve().parent)
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--reproduce',action='store_true',help='Fetch missing assigned public products and rerun signed search')
    cli.add_argument('--offline',action='store_true',help='Rerun signed search using local cache only')
    cli.add_argument('--supplement',action='store_true',help='Also regenerate exploratory discovery checks')
    options=cli.parse_args()
    if options.supplement and not (options.offline or options.reproduce):
        cli.error('--supplement needs --offline or --reproduce')
    # The three optional analyses import this module for the same seal.
    import sys
    sys.modules.setdefault('precision_replay',sys.modules[__name__])
    verified()
    if options.reproduce or options.offline:
        reproduce(options.offline,options.supplement)
