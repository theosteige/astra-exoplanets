"""Lock both the proposed discovery data filters and the only permitted search."""
import sys
from xm_sim import *
from xm_extended import run as extended
def create():
    if any(v.exists()for v in [LOCK,SRC,PROBE,OUT,XM/'confirm.json']):raise ValueError('prior exposure')
    projected();extended()
    q=queries()
    s=simulations();write(XM/'simulation.csv',s)
    desc={z['path']:z for z in map(json.loads,(XM/'schema.jsonl').read_text().splitlines())}
    extra=json.loads((XM/'gliese12.json').read_bytes());desc[extra['path']]=extra
    for r in q['public']:
        name=r['params']['-source']
        if r['discovery']!=[t['field']for t in desc[name]['fields']]:raise ValueError('discovery schema')
    if not all(k in pa.parquet.read_schema(Path('..')/q['old']['path']).names for k in q['old']['fields']):raise ValueError('old schema')
    paths={Path(k)for k in json.loads(TL.read_bytes())['files']}
    paths.update([TL,Path('XM_PLAN.md')])
    paths.update(f for f in XM.rglob('*')if f.is_file() and not f.name.startswith('.'))
    paths.update(Path('.').glob('xm_*.py'))
    for m in list(sys.modules.values()):
        fn=getattr(m,'__file__',None)
        if not fn:continue
        p=Path(fn).resolve()
        if p.parent==Path.cwd()and p.suffix=='.py':paths.add(p.relative_to(Path.cwd()))
    for f in paths:
        content=gzip.decompress(f.read_bytes())if f.suffix=='.gz'else f.read_bytes()
        if f.is_symlink()or not f.resolve().is_relative_to(Path.cwd())or b'/Us'+b'ers/'in content:raise ValueError('path '+str(f))
    jwrite(LOCK,dict(utc=now(),prior_timing=AUTH,scope='First release restricted to the same three public recno selectors, date/identifier columns only. Require separate confirm.json verification before accessing any discovery science. No R or X data.',queries=q,files={str(p):dig(p)for p in sorted(paths)}))
    print(dig(LOCK),len(paths),sum(p.stat().st_size for p in paths),flush=True)
    permit(dig(LOCK))
if __name__=='__main__':create()
