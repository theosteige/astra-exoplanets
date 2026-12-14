"""Freeze exact discovery keys, exclusions, models and synthetic controls."""
from uv_extract import *
def seal():
    if REG.exists()or (UV/'D.json').exists():raise FileExistsError
    d,r=discoverable();test=raw(UV/'synthetic.json')
    if test['design']!=dig(Path('uv_scan.py'))or test['n']!=len(d):raise ValueError('dry run')
    deps={Path(k)for k in raw(ADD)['files']};deps.update(Path('.').glob('uv_*.py'))
    deps.update(f for f in UV.rglob('*')if f.is_file())
    deps.update(Path(q)for q in ['UV_DISCOVERY.md','co_model.py','co_data.py','co_search.py'])
    d0=dict(utc=now(),time=CODE,transport=ADD_HASH,selection=SCIENCE,projections=DPROJ,
        D_keys={k:sorted(int(q['recno'])for q in d if q['bank']==k)for k in DROW},
        closed_UVES=sorted(int(q['recno']) for q in r),files={str(f):dig(f)for f in sorted(deps)},
        role='Only historical DRVmlcnzp, DRVmlc, RVdrsnzp and CLS discovery projections on the 187 D keys. All 318 R UVES records, other 168 UVES records, all unassigned records and any new data remain strictly closed.')
    jwrite(REG,d0)
    print(dig(REG),len(deps),len(allow_D(dig(REG))),sum(f.stat().st_size for f in deps))
if __name__=='__main__':seal()
