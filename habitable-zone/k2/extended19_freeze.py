"""Seal the additional masked discovery study and control calendar before exposure access."""
from pathlib import Path
import json
from acquire import stamp
from extended19_data import NEW,DEST,OUT,D,ASSIGNMENT,PRE,EXTRA,authorize,catalog,read,pin,sha
from extended19_plan import build
from extended19_controls import controls
from precision_freeze import dependencies

CLEAN='c6ae31ea8e2af0c4edd7a3b36003e4efe5095743b5ac0f5b3da442b5ad9cb463'


def main():
    x=build()
    assert sha((NEW/'sample.csv').read_bytes())==ASSIGNMENT
    assert len(controls())==7
    assert len(read(NEW/'clocks.csv'))==32
    records=read(NEW/'receipts.csv')
    a=records[records.role=='discovery']
    assert len(a)==828 and a.retained.sum()==2005909 and a.excluded.sum()==710662
    assert not set(x.epic).intersection(read(DEST/'sample.csv').epic)
    assert set(read(NEW/'additional_receipts.csv').epic.astype(int))==set(EXTRA)
    assert sha((OUT/'clean/release.json').read_bytes())==CLEAN
    assert json.loads((NEW/'identifiers.json').read_bytes())['assignment']==ASSIGNMENT
    assert json.loads((NEW/'late_coverage.json').read_bytes())['minimum_arcsec']>315.
    files=dependencies(Path('.').glob('extended19_*.py'))
    files.update(NEW/k for k in ('PROTOCOL.md','candidates.csv.gz','controls.csv','sample.csv','identifiers.json',
        'overlaps.csv.gz','provenance.json','late_coverage.json','id_review.json','receipts.csv','additional_receipts.csv','clocks.csv'))
    files.update([Path('clean19.cpp'),Path('coherent.cpp'),Path('singlefold.cpp'),
                  Path('findings/coherent/repository_ids.json'),OUT/'clean/release.json',OUT/'clean/plan.json',OUT/'clean/DESIGN.md'])
    files.update(DEST/k for k in ('potential.csv.gz','corrected.csv.gz','sample.csv','receipts.csv',
                              'candidates.csv.gz','lock.json','PROTOCOL.md'))
    files.update(D/k for k in ('precision/controls.csv','sample.csv','split.json','history.csv','inputs.csv'))
    for category in ('external','blocked'):
        files.update(D/category/n for n in ('sample.csv','split.json','history.csv','inputs.csv','inputs.json'))
    p=NEW/'plan.json';previous=json.loads(p.read_bytes())if p.exists()else {}
    q=dict(utc=previous.get('utc',stamp()),sample=ASSIGNMENT,parent=PRE,earlier=CLEAN,science=828,
           controls=19,known_ephemerides=32,policy='balanced',sample_scope='Existing masked K2SFF training and named spent controls only. No independent or withheld observations.',
           inputs={str(k):sha(k.read_bytes())for k in sorted(files)})
    b=(json.dumps(q,indent=2)+'\n').encode()
    pin(p,b)
    authorize(sha(b))
    assert len(catalog())==847
    print(len(files),sha(b))
    pin(NEW/'seal.json',(json.dumps(dict(file=str(p),sha256=sha(b)),indent=2)+'\n').encode())


if __name__=='__main__':main()
