"""Seal the extended field diagnostics and earlier results before reprocessing."""
from pathlib import Path
import json
from peer_access import PLAN,AUTH,dr,PRE,RELEASE,SCOPE,sha,stamp,info,check
from precision_freeze import dependencies


def run():
    reg=PLAN/'registration.json'
    if reg.exists():
        check(json.loads((PLAN/'seal.json').read_bytes())['sha256'])
        return
    assert not AUTH.exists()and (PLAN/'PROTOCOL.md').exists()and (PLAN/'mock.json').exists()
    x,c,keys,windows=info()
    files=dependencies(list(Path('.').glob('peer_*.py')))|{Path('coherent.cpp'),Path('drift_kernel.cpp')}
    files|={f for f in PLAN.glob('*')if f.is_file()}
    sources=[dr.PLAN/'registration.json',dr.PLAN/'seal.json',dr.OUT/'release.json']
    files|=set(sources)
    for parent,key in zip((sources[0],sources[2]),(PRE,RELEASE)):
        assert sha(parent.read_bytes())==key
        q=json.loads(parent.read_bytes())
        for name,h in q.get('inputs',q).items():
            p=Path(name)
            assert sha(p.read_bytes())==h
            files.add(p)
    for p in files:assert p.is_file()and p.stat().st_size<5000000 and str(Path.home()).encode()not in p.read_bytes(),p
    doc=dict(utc=stamp(),parent=PRE,results=RELEASE,scope=SCOPE,protocol=str(PLAN/'PROTOCOL.md'),
            searches=len(x),controls=len(c),windows=len(windows),visits=len(keys),
            withheld='All C16, K2 visits not explicitly listed, other reductions including K2SFF and FCOR, all other data.',
            inputs={str(p):sha(p.read_bytes())for p in sorted(files)})
    dr.store(reg,doc)
    h=sha(reg.read_bytes())
    dr.store(PLAN/'seal.json',dict(file=str(reg),sha256=h))
    check(h)


if __name__=='__main__':run()
