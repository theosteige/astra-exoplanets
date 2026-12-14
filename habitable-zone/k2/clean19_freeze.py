"""Static registration for the censored reanalysis. Never read observations here."""
import json
from pathlib import Path
from acquire import stamp
from clean19_data import ROOT,OUT,SEAL,PREVIOUS,groups,verify,authorize,emit,pin,read,sha
from block19_catalog import DEST
from precision_freeze import dependencies


def register():
    authorize(SEAL);verify()
    manifest=OUT/'challenge/release.json'
    assert sha(manifest.read_bytes())==PREVIOUS
    for name,digest in json.loads(manifest.read_bytes()).items():assert sha(Path(name).read_bytes())==digest
    ids=[str(e)for g in groups().values()for e in g]
    assert len(set(ids))==len(ids)==256
    assert not {'212359362','246245542'}.intersection(ids)
    q=read(DEST/'receipts.csv')
    dates=q[q.epic.isin(ids)]
    assert len(dates)==256 and (dates.role=='discovery').sum()==244
    emit(ROOT/'visits.csv',dates)
    c=json.loads((ROOT/'chosen.json').read_bytes())
    assert c['policy']=='balanced'
    f=read(ROOT/'panel.csv')
    assert len(f)==112 and f[f.selection].groupby('policy').recovered.sum().to_dict()=={
        'adaptive':28,'balanced':28,'strict':24}
    assert f[~f.selection].recovered.sum()==14
    names=dependencies(Path('.').glob('clean19_*.py'))
    names.update(ROOT/n for n in ['DESIGN.md','visits.csv','panel.csv','synthetic.json','review_original.json','chosen.json'])
    names.update([manifest,OUT/'inventory.csv',OUT/'results.json',OUT/'challenge/plan.json',DEST/'receipts.csv',DEST/'lock.json'])
    names.update(Path(k)for k in ('coherent.cpp','singlefold.cpp','clean19.cpp'))
    path=ROOT/'plan.json'
    existing=json.loads(path.read_bytes())if path.exists()else {}
    doc=dict(utc=existing.get('utc',stamp()),original=SEAL,previous=PREVIOUS,n_discovery=244,n_masked_controls=12,
         scope='Second exploratory pass on spent and masked K2SFF training records only. No new science exposures.',
         choice=c,inputs={str(k):sha(k.read_bytes())for k in sorted(names)})
    b=(json.dumps(doc,indent=2)+'\n').encode()
    pin(path,b)
    pin(ROOT/'seal.json',(json.dumps(dict(sha256=sha(b),file=str(path)),indent=2)+'\n').encode())
    print(len(names),sha(b))


if __name__=='__main__':register()
