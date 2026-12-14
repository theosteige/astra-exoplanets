"""Freeze all generated data, active selectors, documented controls and analysis code."""
from ih_apply import *
import ih_catalog,ih_guard,ih_metadata,ih_power,ih_aux,ih_prior
def lock():
    if AL.exists()or (Y/'discovery').exists()or (Y/'screen').exists():raise FileExistsError('sealed')
    a,ctrl=selections();write(Y/'roles.csv',a)
    jobs,reports=scope()
    for k in [*HOSTS,471012250]:
        folder=Y/'public'/str(k)
        if dig(folder/'exofop.json')!=json.loads((folder/'exofop.json.origin').read_bytes())['sha256']:raise ValueError('FOP digest')
    if any(x[0]not in ('known.csv','ps_compact.csv','catalogue-mask')for v in json.loads((Y/'claims.json').read_bytes())['hits'].values()for x in v):raise ValueError('additional priors')
    if len(read(Y/'sources.csv'))<125 or any(x['min_arcsec']<400. for x in json.loads((Y/'additional_guard.json').read_bytes())):raise ValueError('guard')
    if not all(t['guard']=='' for t in read(Y/'power.csv')if int(t['tic']) in HOSTS):raise ValueError('overlap')
    cols=['IH_PLAN.md','target_list.csv','split.csv','control_corrected_summary.csv','cache_review.csv.gz','latecool/public.json']
    paths={Path(f)for f in ctrl+cols}
    paths.update(f for f in Y.rglob('*')if f.is_file()and not f.name.startswith('.'))
    paths.update(Path.cwd().glob('ih_*.py'))
    paths.update(Path(m.__file__)for m in sys.modules.values()if getattr(m,'__file__',None)and Path(m.__file__).suffix=='.py'and Path(m.__file__).resolve().parent==Path.cwd())
    paths=sorted(set(p.resolve().relative_to(Path.cwd())for p in paths))
    for p in paths:
        if p.is_symlink()or p.suffix in ['.fits','.npz']or(p.suffix!='.gz'and (b'/Use'+b'rs/')in p.read_bytes()):raise ValueError('portability '+str(p))
    example=synthetic()
    z=dict(utc=now(),scope='45 early TESS SPOC products, 17 previous controls and three public Robo-AO reports only',
     files={str(p):dig(p)for p in paths},requests=jobs,reports=reports,fields=TERMS,synthetic=example,
     reserve=[dict(tic=t['tic'],sector=t['sector'],role=t['role'])for t in a if t['role']in ('T','other-sealed')])
    jwrite(AL,z);code=dig(AL)
    print(code,len(paths),list(map(len,validate(code))),len(z['reserve']),sum(f.stat().st_size for f in paths))
if __name__=='__main__':lock()
