"""Seal every discovery selector, mask, control, solve and diagnostic before the date preflight."""
from yr_example import *
def create():
    if any(x.exists()for x in [PRE,RELEASE,ALLOC,OBS,OUT]):raise ValueError('prior access')
    q,_=plans();mask=read(MASK/'late_guard.csv')
    if len(mask)!=20 or min(num(x['min_arcsec'])for x in mask)<400.:raise ValueError('fresh directions')
    if len(read(MASK/'knear.csv'))!=10:raise ValueError('K2')
    checks=demo();save('synthetic.csv',checks)
    if not set(q['DR1']['fields'])<=set(pq.read_schema(Path('..')/q['DR1']['path']).names):raise ValueError('projection')
    inputs=set(map(Path,json.loads(TL.read_bytes())['files']))
    inputs.update(Path(p)for p in ['YR_PLAN.md','joint725/aux_geometry.csv.gz','joint1151/sanitized/headers.jsonl.gz','joint1151/sanitized/receipt.json'])
    inputs.update(Path('.').glob('yr_*.py'))
    inputs.update(p for p in YR.rglob('*')if p.is_file()and not p.name.startswith('.'))
    for mod in list(sys.modules.values()):
        path=getattr(mod,'__file__',None)
        if path and Path(path).resolve().parent==Path.cwd()and Path(path).suffix=='.py':inputs.add(Path(path).resolve().relative_to(Path.cwd()))
    for p in inputs:
        if not p.resolve().is_relative_to(Path.cwd())or p.is_symlink()or not p.is_file():raise ValueError('external path '+str(p))
        b=gzip.decompress(p.read_bytes())if p.suffix=='.gz'else p.read_bytes()
        if b'/Us'+b'ers/'in b or b'/min'+b'oc/'in b and p.suffix != '.py':raise ValueError('private '+str(p))
    jwrite(ALLOC,dict(utc=now(),stage='First release authorizes only the HN date-only recno filter. No new measurements until confirm.json. No test, exclusions or other survey directions.',dates=[CODE,HC,PP],requests=q,files={str(f):dig(f)for f in sorted(inputs)}))
    print(dig(ALLOC),len(inputs),sum(x.stat().st_size for x in inputs));approved(dig(ALLOC))
if __name__=='__main__':create()
