"""Pin approved operational guard, exact roster, controls and the two-sided search."""
from pathlib import Path
import json
from acquire import stamp
from faint19_data import NEW,UNUSED,prior,DEST,OUT,D,ASSIGNMENT,PRE,EXTRA,authorize,catalog,read,pin,sha
from faint19_plan import build
from unused19_footprint import verify
from precision_freeze import dependencies
from faint19_priority import verify as verify_priority

EARLIER='3b2b2b724d14d99f4b52807e37c86c1f8fb36ffefddd3ccf5ac4d9117d53027e'


def main():
    x=build();verify()
    assert sha((NEW/'sample.csv').read_bytes())==ASSIGNMENT
    assert sha((prior/'plan.json').read_bytes())==EARLIER
    assert len(read(prior/'controls.csv'))==7
    assert len(read(prior/'clocks.csv'))==32
    records=read(NEW/'receipts.csv')
    a=records[records.role=='discovery']
    assert len(a)==441 and a.retained.sum()==1073575 and a.excluded.sum()==376367
    for base in (DEST,prior,UNUSED):
        assert not set(x.epic).intersection(read(base/'sample.csv').epic)
    assert set(read(prior/'additional_receipts.csv').epic.astype(int))==set(EXTRA)
    prior_ids=json.loads((NEW/'identifiers.json').read_bytes())
    assert prior_ids['assignment']==ASSIGNMENT
    entries=prior_ids['sources']
    hits=[r for report in entries.values()for r in report['hits']]
    assert any(h['field']=='prior_control'and h['epic']=='247458708'for h in hits)
    verify_priority()
    files=dependencies([*Path('.').glob('faint19_*.py'),Path('extended19_stress.py'),Path('unused19_footprint.py')])
    files.update(NEW/k for k in ('PROTOCOL.md','candidates.csv.gz','sample.csv','identifiers.json',
        'overlaps.csv.gz','provenance.json','potential.csv.gz','corrected.csv.gz','engine.json','phase.csv.gz','phase_mean.csv','id_review.json','receipts.csv'))
    files.update([Path('clean19.cpp'),Path('coherent.cpp'),Path('singlefold.cpp'),
                  Path('findings/coherent/repository_ids.json'),OUT/'clean/release.json',OUT/'clean/plan.json',OUT/'clean/DESIGN.md'])
    assert sha((UNUSED/'plan.json').read_bytes())=='647cf98062364e927f0bf525d469f0f2f526086f77b5020cf967b5c368957fdf'
    files.update(UNUSED/k for k in ('sample.csv','plan.json','footprint.csv.gz','footprint.json','hires.json','provenance.json'))
    files.update(DEST/k for k in ('potential.csv.gz','corrected.csv.gz','receipts.csv','lock.json'))
    for base in (DEST,prior):
        files.update(base/k for k in ('sample.csv','candidates.csv.gz','overlaps.csv.gz','provenance.json','PROTOCOL.md'))
    files.update(prior/k for k in ('plan.json','controls.csv','additional_receipts.csv','clocks.csv'))
    files.update(D/k for k in ('precision/controls.csv','sample.csv','split.json','history.csv','inputs.csv'))
    for category in ('external','blocked'):
        files.update(D/category/n for n in ('sample.csv','split.json','history.csv','inputs.csv','inputs.json'))
    p=NEW/'plan.json';previous=json.loads(p.read_bytes())if p.exists()else {}
    q=dict(utc=previous.get('utc',stamp()),sample=ASSIGNMENT,parent=PRE,earlier=EARLIER,science=441,
           controls=19,known_ephemerides=32,policy='balanced',sample_scope='Existing censored K2SFF discovery files only plus named masked controls. All TESS, additional and withheld data forbidden.',
           inputs={str(k):sha(k.read_bytes())for k in sorted(files)})
    b=(json.dumps(q,indent=2)+'\n').encode()
    pin(p,b)
    authorize(sha(b))
    assert len(catalog())==460
    print(len(files),sha(b))
    pin(NEW/'seal.json',(json.dumps(dict(file=str(p),sha256=sha(b)),indent=2)+'\n').encode())


if __name__=='__main__':main()
