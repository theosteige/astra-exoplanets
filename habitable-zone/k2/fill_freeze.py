"""Freeze code, prior identities, forecast sensitivity, masks and positive controls."""
import json
from pathlib import Path
from fill_access import roster,check,AUTH,PLAN,DATA,SCOPE,D,OUT,sha,save,stamp
from precision_freeze import dependencies


def files():
    extra={Path('coherent.cpp'),Path('drift_kernel.cpp'),D/'peer/windows.csv',D/'nearby/sources.json',
         D/'stellar.csv',D/'host_inventory/census.csv.gz',D/'inputs.csv',D/'singlefold/products.csv',
         D/'everest/receipts.csv',D/'everest2/receipts.csv',D/'relay/sample.csv',D/'relay/known.csv',
         Path('findings/singlefold/inventory.csv')}
    extra|={p for p in PLAN.rglob('*')if p.is_file()and p.name not in ('registration.json','seal.json')}
    extra|=dependencies(Path('.').glob('fill_*.py'))
    for parent in (D,D/'everest',D/'everest2',D/'singlefold'):
        path=parent/'split.json'
        info=json.loads(path.read_bytes())
        extra.add(path)
        for n,h in info.get('files',{}).items():
            p=parent/n
            assert sha(p.read_bytes())==h
            extra.add(p)
        for n,h in info.get('inputs',{}).items():
            p=Path(n)
            assert sha(p.read_bytes())==h
            extra.add(p)
        if (parent/'sample.csv').exists():extra.add(parent/'sample.csv')
    return sorted(extra)


def run():
    reg=PLAN/'registration.json'
    if reg.exists():check(json.loads((PLAN/'seal.json').read_bytes())['sha256']);return
    assert not AUTH.exists()and not DATA.exists()and not (OUT/'source.json').exists()
    x,v,y,h,cp=roster()
    items=files()
    for p in items:
        assert p.is_file()and p.stat().st_size<5000000 and str(Path.home()).encode()not in p.read_bytes(),p
    assert len(json.loads((PLAN/'mock.json').read_bytes()))==4
    q=dict(utc=stamp(),scope=SCOPE,protocol=str(PLAN/'PROTOCOL.md'),stars=x.epic.tolist(),
          new=[dict(epic=r.epic,tid=r.tid,sector=r.sector,method=r.method)for r in v.itertuples()],
          k2_products=len(y),control_tglc=len(h),control_cutout=len(cp),
          withheld='C17 and C18 returns, all other TESS, ground, RV and imaging products, including all prior reserves.',
          inputs={str(p):sha(p.read_bytes())for p in items})
    save(reg,q)
    h=sha(reg.read_bytes())
    save(PLAN/'seal.json',dict(file=str(reg),sha256=h))
    check(h)


if __name__=='__main__':run()
