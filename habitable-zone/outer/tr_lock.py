"""Bind the forty-star source roster, 17 timing selectors and guard records."""
from tr_clock import *
import gx_public,gx_sky,gx_tess,gx_overlap,gx_power,gx_retry,tr_late
def sources():
    home=Path.cwd().resolve();deps=set()
    for module in sys.modules.copy().values():
        if not getattr(module,'__file__',None):continue
        p=Path(module.__file__).resolve()
        if p.is_relative_to(home)and p.is_file()and p.suffix=='.py':deps.add(p.relative_to(home))
    deps.update(Path('.').glob('gx_*.py'));deps.update(Path('.').glob('tr_*.py'))
    deps.update({Path('TR_PLAN.md'),Path('spirou/sequence.csv')})
    for k in [U,R]:
        deps.update(p for p in k.rglob('*')if p.is_file()and p.suffix in ('.csv','.json','.gz')and p!=TS)
    return deps
def encode():
    tr_safe();files=sources()
    if any(f.is_symlink()or not f.resolve().is_relative_to(Path.cwd())for f in files):raise ValueError('scope')
    y=json.loads((R/'fresh.json').read_bytes())
    if y['blocked']or dig(R/'fresh.csv')!=y['output']:raise ValueError('late guard')
    fake='recno\tNumber\tName\tTime\n\t\t\td\n------\t---\t-----\t------\n1\t1\ta\t6577.658\n'.encode()
    if len(parse(fake,1))!=1:raise ValueError('parser')
    try:parse(fake,4)
    except ValueError:pass
    else:raise ValueError('leak')
    meta=dict(utc=now(),role='TRAPPIST-South. Timing and catalogue names only, no quality, photometric or other measurements. No other archive access.',queries=requests_list(),files={str(p):dig(p)for p in sorted(files)})
    jwrite(TS,meta)
    print('time lock',dig(TS),len(meta['files']),len(preflight(dig(TS))),sum(k.stat().st_size for k in files))
if __name__=='__main__':encode()
