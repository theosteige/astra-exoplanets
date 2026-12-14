"""Seal an image-only discovery audit. No retrieval."""
from fill_pixels_access import (check,AUTH,roster,PLAN,BASE,REG,SEAL,DATA,OUT,sha,save,stamp,CATCH,Path,
                         TARGET,CTRL,T0,DUR,DEPTH,json,D)
from precision_freeze import dependencies


def seal():
    if REG.exists():
        check(sha(REG.read_bytes()))
        return
    assert not AUTH.exists()and not DATA.exists()
    assert not OUT.exists()or not list(OUT.iterdir())
    x,y=roster()
    other=[Path('findings/fill/release.json'),Path('findings/fill_check/verified/release.json')]
    assert [sha(p.read_bytes())for p in other]==['e30c8911fb6caf4c54bcea9461ddc39120e39f6057898a0d52e5529cf3e8165e',
      '2853d27b5945b916f8bde4e144e427b9a534968c747b141ab2b1efa35f437631']
    files=set(PLAN.glob('*'))|{D/'split.json',D/'stellar.csv',D/'sample.csv',D/'inputs.csv',D/'pdc.json',D/'pdc_inputs.csv',
        BASE/'registration.json',BASE/'seal.json',BASE/'sample.csv',BASE/'gaia/rs_0000.csv.gz',BASE/'k2.csv',BASE/'known.csv',*other}
    for p in other:
        for name,h in json.loads(p.read_bytes()).items():
            assert sha(Path(name).read_bytes())==h,name
            files.add(Path(name))
    for name,h in json.loads((D/'split.json').read_bytes())['files'].items():
        assert sha((D/name).read_bytes())==h
        files.add(D/name)
    files|=dependencies(Path('.').glob('fill_pixels*.py'))
    q=dict(utc=stamp(),scope=CATCH,epic=TARGET,control=CTRL,epoch_bkjd=T0,duration_days=DUR,injection=DEPTH,
        discovery_pixels=2,calibrations=2,reserved=['all K2 campaigns except the stated C5 images','all other data'],
        protocol=str(PLAN/'PROTOCOL.md'),inputs={str(p):sha(p.read_bytes())for p in sorted(files)})
    save(REG,q)
    key=sha(REG.read_bytes())
    save(SEAL,dict(utc=stamp(),scope=CATCH,registration_sha256=key,inputs=len(files)))
    check(key)
    print('Seal',sha(SEAL.read_bytes()))


if __name__=='__main__':seal()
