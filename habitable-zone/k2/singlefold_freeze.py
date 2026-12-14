"""Freeze the single-campaign fold and reject every alternate assignment."""
from pathlib import Path
import json
from acquire import D,LOCK,stamp,sha
from nearby_catalog import pin
from precision_freeze import dependencies
from singlefold_plan import main as plan
from singlefold_catalog import DEST
from singlefold_data import authorize,roster,expected,allowed


def main():
    plan()
    items=dependencies([p for p in Path('.').glob('singlefold_*.py')])
    items.update([Path('sequence_k2.cpp'),Path('coherent.cpp'),Path('singlefold.cpp')])
    items.update(D/k for k in ('split.json','sample.csv','history.csv','inputs.csv','stellar.csv'))
    for q in ('everest','everest2'):
        items.update(D/q/k for k in ('sample.csv','split.json','receipts.csv'))
    items.add(D/'everest2/exclusions.csv')
    items.update(DEST/k for k in ('products.csv','sample.csv','controls.csv','context.json','overlaps.csv',
                                   'reservations.csv','potential.csv','PROTOCOL.md'))
    f=DEST/'split.json'
    when=json.loads(f.read_bytes())['utc']if f.is_file()else stamp()
    d=dict(utc=when,parent=LOCK,science=640,controls=3,
           access='Only existing approved C5 or C6 discovery pairs. No external measurements and no return visits.',
           inputs={str(p):sha(p.read_bytes())for p in sorted(items)})
    pin(f,(json.dumps(d,indent=2)+'\n').encode())
    digest=sha(f.read_bytes());authorize(digest)
    for e,r in roster().items():
        assert allowed(e,r.train[0])[0]is r
        for c in set((5,6,16,17,18))-set(r.train):
            try:allowed(e,c)
            except ValueError:continue
            raise ValueError('Unassigned visit permitted')
    assert len(expected())==643
    print(len(items),'inputs, 643 eligible pairs, SHA-256',digest)


if __name__=='__main__':main()
