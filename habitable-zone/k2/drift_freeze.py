"""Digest the K2 discovery-only position search and all precomputed masks."""
from pathlib import Path
from precision_freeze import dependencies
from drift_access import PLAN,D,AUTH,store,verify,tables,sha,SCOPE,stamp
from drift_plan import PRIOR
from drift_search import blind_sample
import json


def dependencies_all():
    files=dependencies(list(Path('.').glob('drift_*.py')))|{Path('coherent.cpp'),Path('drift_kernel.cpp')}
    files.update(p for p in PLAN.rglob('*')if p.is_file()and p.name not in ('registration.json','seal.json'))
    files.update(D/'reseed/gaia'/p.name for p in (D/'reseed/gaia').glob('rs_*')if p.is_file())
    files.update(D/p for p in ('split.json','sample.csv','history.csv','pdc_inputs.csv','pdc.json',
        'nearby/sources.json','reseed/candidates.csv.gz','reseed/lock.json','coherent/potential.csv',
        'coherent/audit.csv','coherent/controls.csv','coherent/split.json','stellar_context.json','stellar.csv'))
    files.update(Path('findings')/v for v in PRIOR)
    return sorted(files)


def run():
    reg=PLAN/'registration.json'
    if reg.exists():
        verify(json.loads((PLAN/'seal.json').read_bytes())['sha256'])
        return
    assert not AUTH.exists()
    x,c,a,b=tables()
    assert len(b)==295 and len(blind_sample(x))==17
    files=dependencies_all()
    for f in files:assert f.is_file()and f.stat().st_size<5000000 and str(Path.home()).encode()not in f.read_bytes(),f
    doc=dict(utc=stamp(),scope=SCOPE,protocol='design/drift/PROTOCOL.md',stars=len(x),controls=len(c),
             blind_injections=sorted(blind_sample(x)),products=len(a),mask_rows=len(b),
             withheld='All C16 products, campaigns absent from products.csv, all TESS, RV, imaging and ground time series.',
             inputs={str(p):sha(p.read_bytes())for p in files})
    store(reg,doc)
    h=sha(reg.read_bytes())
    store(PLAN/'seal.json',dict(file=str(reg),sha256=h))
    verify(h)


if __name__=='__main__':run()
