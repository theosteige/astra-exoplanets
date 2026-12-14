"""Pin approved operational guard, exact roster, controls and the two-sided search."""
from pathlib import Path
import json
from acquire import stamp
from unused19_data import NEW,prior,DEST,OUT,D,ASSIGNMENT,PRE,EXTRA,authorize,catalog,read,pin,sha
from unused19_plan import build
from unused19_footprint import verify
from precision_freeze import dependencies

EARLIER='3b2b2b724d14d99f4b52807e37c86c1f8fb36ffefddd3ccf5ac4d9117d53027e'


def main():
    x=build();verify()
    assert sha((NEW/'sample.csv').read_bytes())==ASSIGNMENT
    assert sha((prior/'plan.json').read_bytes())==EARLIER
    assert len(read(prior/'controls.csv'))==7
    assert len(read(prior/'clocks.csv'))==32
    records=read(NEW/'receipts.csv')
    a=records[records.role=='discovery']
    assert len(a)==550 and a.retained.sum()==1383574 and a.excluded.sum()==470056
    for base in (DEST,prior):
        assert not set(x.epic).intersection(read(base/'sample.csv').epic)
    assert set(read(prior/'additional_receipts.csv').epic.astype(int))==set(EXTRA)
    prior_ids=json.loads((NEW/'identifiers.json').read_bytes())
    assert prior_ids['assignment']==ASSIGNMENT
    entries=prior_ids['sources']
    hits=[r for report in entries.values()for r in report['hits']]
    assert len(hits)==1 and hits[0]['field']=='prior_control' and hits[0]['epic']=='247458708'
    summary=dict(science_hits=0,positive_control=hits[0],scope=prior_ids['scope'])
    pin(NEW/'id_review.json',(json.dumps(summary,indent=2)+'\n').encode())
    files=dependencies([*Path('.').glob('unused19_*.py'),Path('extended19_stress.py')])
    files.update(NEW/k for k in ('PROTOCOL.md','candidates.csv.gz','sample.csv','identifiers.json',
        'overlaps.csv.gz','provenance.json','footprint.csv.gz','footprint.json','hires.json','id_review.json','receipts.csv'))
    files.update([Path('clean19.cpp'),Path('coherent.cpp'),Path('singlefold.cpp'),
                  Path('findings/coherent/repository_ids.json'),OUT/'clean/release.json',OUT/'clean/plan.json',OUT/'clean/DESIGN.md'])
    files.update(DEST/k for k in ('potential.csv.gz','corrected.csv.gz','receipts.csv','lock.json'))
    for base in (DEST,prior):
        files.update(base/k for k in ('sample.csv','candidates.csv.gz','overlaps.csv.gz','provenance.json','PROTOCOL.md'))
    files.update(prior/k for k in ('plan.json','controls.csv','additional_receipts.csv','clocks.csv'))
    files.update(D/k for k in ('precision/controls.csv','sample.csv','split.json','history.csv','inputs.csv'))
    for category in ('external','blocked'):
        files.update(D/category/n for n in ('sample.csv','split.json','history.csv','inputs.csv','inputs.json'))
    p=NEW/'plan.json';previous=json.loads(p.read_bytes())if p.exists()else {}
    q=dict(utc=previous.get('utc',stamp()),sample=ASSIGNMENT,parent=PRE,earlier=EARLIER,science=550,
           controls=19,known_ephemerides=32,policy='balanced',sample_scope='Existing censored K2SFF discovery files only plus named masked controls. All TESS, additional and withheld data forbidden.',
           inputs={str(k):sha(k.read_bytes())for k in sorted(files)})
    b=(json.dumps(q,indent=2)+'\n').encode()
    pin(p,b)
    authorize(sha(b))
    assert len(catalog())==569
    print(len(files),sha(b))
    pin(NEW/'seal.json',(json.dumps(dict(file=str(p),sha256=sha(b)),indent=2)+'\n').encode())


if __name__=='__main__':main()
