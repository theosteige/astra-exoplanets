"""Register the independent comparison-only stage with no new target data."""
from pathlib import Path
from fill_return_verify import (PLAN,OUT,REG,AUTH,SEAL,SCOPE,STAGE,RESERVE,controls,validate,D,sha,
                      read,json,save,DATA,C18,plan)
from precision_freeze import dependencies
from acquire import stamp


def prior_files():
    px=D/'fill_pixels'
    before=[px/'registration.json',px/'seal.json',Path('findings/fill_pixels/release.json'),
             Path('findings/fill/release.json'),Path('findings/fill_check/verified/release.json')]
    files=set(before)
    for p in [before[0],*before[2:]]:
        index=json.loads(p.read_bytes())
        for name,h in index.get('inputs',index).items():
            f=Path(name)
            assert sha(f.read_bytes())==h
            files.add(f)
    for key in ['everest','everest2']:
        files.update([D/key/name for name in ('split.json','receipts.csv')])
    files.update(p for p in PLAN.glob('*')if p.is_file())
    files.update(p for p in STAGE.glob('*')if p.is_file()and p not in (REG,SEAL))
    files.update(p for p in OUT.glob('*')if p.is_file())
    for name in ['controls','challenge']:
        files.update(p for p in (OUT/name).glob('*')if p.is_file())
    programs=['fill_return_data','fill_return_catalog','fill_return_score','fill_return_controls','fill_return_challenge',
        'fill_return_second','fill_return_verify','fill_flare','fill_comparison_seal','fill_orbit','fill_brightness',
        'fill_single_shape','fill_chaincheck']
    files|=dependencies([Path(k+'.py')for k in programs])
    return files


def seal():
    if REG.exists():
        validate(sha(REG.read_bytes()))
        return
    assert not AUTH.exists()and not RESERVE.exists()and not DATA.exists()and not C18.exists()
    plan()
    files=prior_files()
    assert (STAGE/'PROTOCOL.md')in files
    obj=dict(utc=stamp(),scope=SCOPE,campaign=18,n=100,epics=list(controls()),protocol=str(STAGE/'PROTOCOL.md'),
        primary='fixed physical depth 2330 ppm in unscaled curves, both signs',secondary='nominal scatter rescaling',
        reserved=['EPIC 211407372 C18','all other visits and data'],inputs={str(p):sha(p.read_bytes())for p in sorted(files)})
    save(REG,obj)
    code=sha(REG.read_bytes())
    save(SEAL,dict(utc=stamp(),scope=SCOPE,registration_sha256=code,inputs=len(files)))
    validate(code)
    print('Seal',sha(SEAL.read_bytes()))


if __name__=='__main__':seal()
