"""Freeze comparison observations and scoring code before any fresh evaluation."""
from pathlib import Path
from fill_track_data import (PLAN,OUT,REG,SEAL,SCOPE,SAMPLE,PRIOR,FIRST,PERMIT,validate,sample_records,
                             D,stamp,read,save,sha,json)
from precision_freeze import dependencies


def run():
    if REG.exists():
        validate(sha(REG.read_bytes()))
        return
    assert not OUT.exists()and not PERMIT.exists()
    assert not (FIRST/'c18').exists()and not Path('archive/fill_return').exists()
    earlier=FIRST/'external_comparison/release.json'
    assert sha(earlier.read_bytes())=='267fc1b2f2b2ff9b009a3c35b56153c2252450ab751d8eca2f6d62b78b782759'
    files={earlier,Path('findings/fill_check/verified/stamp.csv'),PRIOR/'challenge/seal.json'}
    for p in (earlier,PRIOR/'challenge/registration.json'):
        index=json.loads(p.read_bytes())
        for name,h in index.get('inputs',index).items():
            f=Path(name)
            assert sha(f.read_bytes())==h
            files.add(f)
    files.update(p for p in PLAN.glob('*')if p.is_file())
    files|=dependencies(Path('.').glob('fill_track*.py'))
    assert {PLAN/s for s in ['sample.csv','known.csv','positive.csv','injections.csv','mock.csv','excluded_examples.csv','PROTOCOL.md']}.issubset(files)
    q=dict(utc=stamp(),scope=SCOPE,campaign=18,epic=list(sample_records()),positive=2,comparisons=77,
        protocol=str(PLAN/'PROTOCOL.md'),previous_failed=sha(earlier.read_bytes()),
        exclusions=['EPIC 211407372 all new data','all TESS','pixels','other campaigns','EVEREST time series'],
        inputs={str(p):sha(p.read_bytes())for p in sorted(files)})
    save(REG,q)
    digest=sha(REG.read_bytes())
    save(SEAL,dict(utc=stamp(),registration_sha256=digest,scope=SCOPE,inputs=len(files)))
    validate(digest)
    print('Seal',sha(SEAL.read_bytes()))


if __name__=='__main__':run()
