"""Check static guards and lock M67 discovery access, with no network operations."""
import json
from pathlib import Path
from acquire import sha,stamp,D
from nearby_catalog import pin
from precision_freeze import dependencies
from m67_plan import plan,DEST,STATIC,STAMP
from m67_data import authorize,roster,products,allowed


def main():
    plan()
    paths=dependencies([Path(p+'.py')for p in ['m67_plan','m67_data','m67_search','m67_freeze']])
    paths.update(Path(p)for p in json.loads((STATIC/'sha256.json').read_bytes()))
    paths.add(STATIC/'sha256.json')
    paths.update([Path('coherent.cpp'),D/'split.json',D/'sample.csv',D/'history.csv',
                  D/'coherent/products.csv',D/'coherent/controls.csv'])
    paths.update(DEST/k for k in ('sample.csv','guard.csv','prior_visits.csv','context.json','controls.csv',
                                  'products.csv','rv_check.csv','PROTOCOL.md'))
    f=DEST/'lock.json'
    when=json.loads(f.read_bytes())['utc']if f.is_file()else stamp()
    q=dict(utc=when,metadata=STAMP,science=3,controls=2,access='Only C5 and C18 listed K2SFF text files.',
           inputs={str(p):sha(p.read_bytes())for p in sorted(paths)})
    pin(f,(json.dumps(q,indent=2)+'\n').encode())
    digest=sha(f.read_bytes());authorize(digest)
    for e in roster():
        for c in (5,18):assert allowed(e,c)['role']==roster()[e].role
        for c in (6,16,17):
            try:allowed(e,c)
            except ValueError:continue
            raise RuntimeError('Protected campaign accepted')
    assert len(products())==10
    print('Verified',len(paths),'inputs, 6 new discovery products and 4 prior controls. SHA-256',digest)


if __name__=='__main__':main()
