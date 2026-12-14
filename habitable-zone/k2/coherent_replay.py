"""Verify or reproduce the C5+C18 discovery survey without opening C16."""
from pathlib import Path
import argparse
import json
import os
import tempfile
for name in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','BLIS_NUM_THREADS','NUMEXPR_NUM_THREADS',
             'VECLIB_MAXIMUM_THREADS','MKL_NUM_THREADS'):
    os.environ[name]='1'
import pandas as pd
from acquire import sha
from coherent_data import authorize,expected,roster
from coherent_freeze import freeze
from coherent_stress import SEAL
import coherent_stress as diag
import coherent_alias_map as alias
import coherent_search as scan

MAIN={'inventory.csv','known_models.csv','trials.csv.gz','tests.csv.gz','leaders.csv',
      'events.csv.gz','injections.csv','controls.csv','grid.csv'}
SUPPLEMENT={'anchor_aliases.csv','anchor_tests.csv','catalog_offsets.csv','stress.csv','stress_events.csv','cycle_offsets.csv','periodograms.csv'}


def verify():
    freeze()
    hashes=json.loads((scan.OUT/'sha256.json').read_bytes())
    for key,digest in hashes.items():
        if sha(Path(key).read_bytes())!=digest:raise ValueError('Modified '+key)
    seen=pd.read_csv(scan.OUT/'inventory.csv')
    assert len(seen)==604 and set(zip(seen.epic,seen.campaign))==set(expected())
    assert all(roster()[r.epic].role==r.role for r in seen.itertuples())
    assert not set(seen.campaign)-{5,18}
    q=pd.read_csv(scan.OUT/'leaders.csv')
    assert q.accepted.all() and not set(q.epic)&{212072539,212154564}
    print('Verified',len(hashes),'products and',len(seen),'K2 campaign pairs.',flush=True)


def replay(extra):
    official=scan.OUT
    with tempfile.TemporaryDirectory(prefix='k2fold-')as folder:
        scan.OUT=diag.ROOT=alias.ROOT=Path(folder)
        try:
            scan.run()
            if extra:
                diag.run()
                alias.run()
            result=set(p.name for p in scan.OUT.iterdir())
            assert result==MAIN.union(SUPPLEMENT if extra else set())
            identical=0
            for name in sorted(result):
                a,b=scan.OUT/name,official/name
                if sha(a.read_bytes())==sha(b.read_bytes()):
                    identical+=1
                else:
                    pd.testing.assert_frame_equal(pd.read_csv(a),pd.read_csv(b),check_exact=False,
                                                  rtol=2.e-7,atol=1.e-6)
                    print('Numerical match',name)
            print('Regenerated',len(result),'tables,',identical,'byte-identical.',flush=True)
        finally:
            scan.OUT=diag.ROOT=alias.ROOT=official
    verify()


if __name__=='__main__':
    os.chdir(Path(__file__).resolve().parent)
    parser=argparse.ArgumentParser(description=__doc__)
    p=parser.add_mutually_exclusive_group()
    p.add_argument('--offline',action='store_true',help='Rerun the survey with no network')
    p.add_argument('--reproduce',action='store_true',help='Rebuild any missing assigned discovery inputs from their public URLs and rerun')
    parser.add_argument('--supplement',action='store_true',help='Also reproduce exploratory diagnostic tables')
    args=parser.parse_args()
    if args.supplement and not (args.offline or args.reproduce):parser.error('Choose --offline or --reproduce')
    authorize(SEAL,local=not args.reproduce)
    verify()
    if args.offline or args.reproduce:replay(args.supplement)
