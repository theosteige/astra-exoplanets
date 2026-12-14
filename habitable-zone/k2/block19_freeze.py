"""Pin static inputs and discovery-only code before reading the named receipts."""
import json
from pathlib import Path
from acquire import stamp
from block19_plan import select
from block19_data import ASSIGNMENT,ACTIVE,EDGE,SKIP,authorize,allocation
from block19_calibration import known
from block19_catalog import BASE,DEST,PRE,LEDGER,D,read,pin,sha
from precision_freeze import dependencies


def main():
    select()
    assert len(known())==24
    assert json.loads((DEST/'exclusions.json').read_bytes())['no_access']==list(SKIP)
    q=read(DEST/'receipts.csv')
    rows=q[(q.role=='discovery')&~q.epic.astype(int).isin(SKIP)]
    assert len(rows)==245 and rows.retained.sum()==565953 and rows.excluded.sum()==210169
    cases=json.loads((DEST/'synthetic.json').read_bytes())
    assert cases['censor']['uncensored_rejected'] and len(cases['signed'])==6
    items=dependencies(Path('.').glob('block19_*.py'))
    items.update(DEST/k for k in ('PROTOCOL.md','receipts.csv','sample.csv','correction.json','engine.json',
        'provenance.json','corrected.csv.gz','potential.csv.gz','candidates.csv.gz','footprint.csv.gz',
        'overlaps.csv.gz','identifiers.json','synthetic.json','exclusions.json'))
    items.update(D/k for k in ('precision/controls.csv','history.csv','inputs.csv','inputs.json','sample.csv',
        'split.json','tic_extension.json'))
    items.update(BASE/k for k in ('split.json','history.csv','inputs.csv','inputs.json','sample.csv','no_coverage.csv'))
    items.update(Path(k)for k in ('coherent.cpp','singlefold.cpp','findings/coherent/repository_ids.json'))
    path=DEST/'lock.json'
    existing=json.loads(path.read_bytes())if path.exists()else {}
    spec=dict(utc=existing.get('utc',stamp()),parent=PRE,ledger=LEDGER,assignment=ASSIGNMENT,
              edge_days=EDGE,guarded=246,no_access=list(SKIP),discovery=245,masked_controls=12,
              scope='Censored K2SFF only and 12 artificial-control training files. All hidden and external measurements forbidden.',
              inputs={str(k):sha(k.read_bytes())for k in sorted(items)})
    b=(json.dumps(spec,indent=2)+'\n').encode()
    pin(path,b)
    seal=sha(b)
    authorize(seal)
    assert len(allocation())==257
    print(len(items),seal)
    pin(DEST/'seal.json',(json.dumps(dict(sha256=seal,file=str(path)),indent=2)+'\n').encode())


if __name__=='__main__':main()
