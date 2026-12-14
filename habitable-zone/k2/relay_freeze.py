"""Freeze only the two named two-minute products plus original controls."""
from pathlib import Path
import json
from relay_access import PLAN,OUT,SCOPE,AUTH,DATA,stamp,D,sha,save,roster,check,PRIOR,KLOCK,TLOCK
from precision_freeze import dependencies


def files():
    extra={PLAN/'PROTOCOL.md',Path('coherent.cpp'),Path('drift_kernel.cpp'),D/'peer/windows.csv',
           D/'nearby/sources.json',D/'stellar.csv',D/'host_inventory/census.csv.gz',
           D/'imaged/checksum.json',Path('findings/imaged/authorized.json')}
    extra|={p for p in PLAN.rglob('*')if p.is_file()and p.name not in ('registration.json','seal.json')}
    extra|=dependencies(Path('.').glob('relay_*.py'))
    for path,lock in ((PRIOR/'split.json',KLOCK),(D/'imaged/registration.json',TLOCK)):
        b=path.read_bytes();assert sha(b)==lock
        extra.add(path)
        for p,h in json.loads(b)['inputs'].items():
            f=Path(p)
            assert sha(f.read_bytes())==h
            extra.add(f)
    return sorted(extra)


def run():
    reg=PLAN/'registration.json'
    if reg.exists():check(json.loads((PLAN/'seal.json').read_bytes())['sha256']);return
    assert not AUTH.exists()and not DATA.exists()and not (OUT/'source.json').exists()
    x,allowed,k,c=roster()
    assert len(allowed)==2 and len(k)==5 and len(c)==108
    items=files()
    for p in items:
        assert p.is_file()and p.stat().st_size<5000000 and str(Path.home()).encode()not in p.read_bytes(),p
    q=dict(utc=stamp(),scope=SCOPE,protocol=str(PLAN/'PROTOCOL.md'),stars=x.epic.tolist(),
          sectors=[dict(tic=tic,sector=s)for tic,s in sorted(allowed)],
          k2_products=len(k),controls_tess=len(c),parent_k2=KLOCK,parent_tess=TLOCK,
          withheld='Both K2 C17, S91 FFI of EPIC 212744106, all additional TESS products, pixels, images, RVs and external time series.',
          inputs={str(p):sha(p.read_bytes())for p in items})
    save(reg,q)
    h=sha(reg.read_bytes())
    save(PLAN/'seal.json',dict(file=str(reg),sha256=h))
    check(h)


if __name__=='__main__':run()
