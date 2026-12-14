"""Verify that every receipt belongs to a registered pair and assemble its release."""
from pathlib import Path
import json,sys
import pandas as pd
from acquire import sha
from nearby_catalog import pin
from serendip_data import FOLD,CONTROL,ROOT,authorize,source,access
from serendip_summary import run

def check(seal):
    authorize(seal)
    expected=source()
    tids=pd.read_csv(FOLD/'receipts.csv')
    assert len(tids)==96 and not tids.duplicated(['epic','campaign','product']).any()
    errors=[]
    for m in tids.itertuples():
        assert (m.epic,m.campaign)in expected
        if m.status=='failed':
            errors.append((m.epic,m.campaign,m.product));continue
        if m.epic not in CONTROL:
            assert m.registration==seal and m.start>'2026-12-14T09:48:12'
        d,q=access(m.epic,m.campaign,m.product)
        assert m.sha256==q['sha256']and m.size==q['size']and m.n==q['n']
    x=pd.read_csv(FOLD/'inventory.csv')
    assert len(x)+len(set(e for e,c,k in errors))<=32
    run(seal,True)
    print('Verified',len(tids)-len(errors),'failed',errors)
    return errors

def release(seal):
    err=check(seal)
    p=FOLD/'sha256.json'
    files=[v for v in FOLD.glob('*')if v.is_file()and v!=p]
    files.extend([Path('serendip_summary.py'),Path('serendip_release.py'),Path('serendip_vet.py'),Path('drift_kernel.cpp'),Path('drift_kernel.py'),Path('imaged_kernel.py')])
    pin(p,(json.dumps({str(v):sha(v.read_bytes())for v in sorted(files)},indent=2)+'\n').encode())
    print('Release checksum',sha(p.read_bytes()))
if __name__=='__main__':
    if '--package'in sys.argv:release(sys.argv[1])
    else:check(sys.argv[1])
