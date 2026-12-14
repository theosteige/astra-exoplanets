"""Seal the exact pre-access roster, discovery logic and synthetic checks."""
import sys
import ll_claims,ll_geometry,ll_plan
from ll_apply import *

def freeze():
    if AL.exists()or (L/'D').exists()or (L/'screen').exists():raise FileExistsError('no reseal')
    scope=scoped();assert [r['sector']for r in scope if r['tic']==HOST]==[24,25]
    ro,ctl=ll_plan.selection()
    if [{k:str(v) for k,v in t.items()}for t in ro]!=read(L/'roles.csv')or ctl!=json.loads((L/'control.json').read_bytes()):raise ValueError('control input drift')
    p=json.loads((L/'lhs.json').read_bytes())['catalogues'][1]['matched'][0]
    if STAR!=tuple(num(p[k])for k in ('st_rad','st_mass','st_teff'))or PB!=num(p['pl_orbper']):raise ValueError('star')
    if dig(L/'sources.csv.gz')!=json.loads((L/'hits.json').read_bytes())['release']:raise ValueError('guards')
    if json.loads((L/'geometry.json').read_bytes())!=ll_geometry.summarize(ll_geometry.model()):raise ValueError('geometry')
    registry={Path(m.__file__).resolve().relative_to(Path.cwd())for m in list(sys.modules.values())
              if getattr(m,'__file__',None)and str(m.__file__).endswith('.py')and Path(m.__file__).resolve().is_relative_to(Path.cwd())}
    registry.update([Path('LL_PLAN.md'),Path('ll_lock.py'),Path('cache_review.csv.gz'),Path('control_corrected_summary.csv'),Path('split.csv')])
    registry.update(Path('observations')/str(CTRL)/('%03d.json'%s)for s in CTRL_SECTORS)
    registry.update(p for p in L.rglob('*')if p.is_file())
    for p in registry:
        if p.is_symlink()or not p.resolve().is_relative_to(Path.cwd()):raise ValueError('guard')
        if p.suffix!='.gz' and b'/Use'+b'rs/'in p.read_bytes():raise ValueError('nonportable '+str(p))
    inputs={str(p):dig(p)for p in sorted(registry)}
    exercise=synthetic()
    result=dict(utc=now(),scope='LHS 3154 24/25 discovery plus exact prior TOI-6002 spent control copies only',
        reserved={str(HOST):[51,78]},requests=scope,fields=TERMS,stellar=STAR,period_bounds=BOUND.tolist(),
        synthetic=exercise,files=inputs)
    jwrite(AL,result);key=dig(AL)
    if scope!=validate(key):raise ValueError('scope')
    print(key,len(registry),len(scope),sum(p.stat().st_size for p in registry),flush=True)
if __name__=='__main__':freeze()
