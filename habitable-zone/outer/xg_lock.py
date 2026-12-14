"""Register the complementary search and all exact product selectors before access."""
from xg_apply import *
from xg_synth import calibration
import xg_guard,xg_aux,xg_receipts,xg_meta,xg_inventory
def lock():
    if AL.exists()or (Y/'discovery').exists()or (Y/'screen').exists():raise FileExistsError('sealed')
    a,ctrl=selections();write(Y/'roles.csv',a);jobs,reports=scope()
    for k in HOSTS:
        folder=Y/'public'/str(k)
        if dig(folder/'exofop.json')!=json.loads((folder/'exofop.json.origin').read_bytes())['sha256']:raise ValueError('FOP digest')
    extras={x[1]for v in json.loads((Y/'claims.json').read_bytes())['hits'].values()for x in v if x[0]not in ('known.csv','ps_compact.csv','catalogue-mask')}
    if extras!={'findings/code/nirps-nir-laser-line-search/PREREG-techno.md','findings/nirps-nir-laser-line-search.md','findings/elg-25-j103239.md','findings/tess-k2-flare-biofluorescence-null.md'}:raise ValueError('review')
    if len(read(Y/'sources.csv'))<131 or json.loads((Y/'audit'/'k2.json').read_bytes())['minimum']<=400.:raise ValueError('guard')
    if any(t['guard']not in ('','new-infr/observed.csv')for t in read(Y/'comparison.csv.gz')if int(t['tic'])in HOSTS):raise ValueError('overlap')
    checks=json.loads((Y/'motion.json').read_bytes())['aliases']
    if len(checks)!=6 or any(len(x['records'])!=1 or len(x['gcns'])!=1 for x in checks):raise ValueError('other identifier')
    cols=['XG_PLAN.md','IH_PLAN.md','target_list.csv','split.csv','control_corrected_summary.csv','cache_review.csv.gz','latecool/public.json','innerhosts/inputs.csv','innerhosts/hosts.csv.gz','innerhosts/screen/summary.json','innerhosts/allocation.json','ultrafaint/calibration.csv.gz','ultrafaint/allocation.json']
    if json.loads(Path('innerhosts/screen/summary.json').read_bytes())['signed_grid']!=370837218624:raise ValueError('prior trials')
    paths={Path(f)for f in ctrl+cols}
    for root in [Y,Path('sparsehosts')]:paths.update(f for f in root.rglob('*')if f.is_file()and not f.name.startswith('.'))
    for name in ['xg_*.py','ifx_*.py']:paths.update(Path.cwd().glob(name))
    paths.update(Path(m.__file__)for m in list(sys.modules.values())if getattr(m,'__file__',None)and Path(m.__file__).suffix=='.py'and Path(m.__file__).resolve().parent==Path.cwd())
    paths=sorted(set(p.resolve().relative_to(Path.cwd())for p in paths))
    for p in paths:
        if p.is_symlink()or p.suffix in ['.fits','.npz']or(p.suffix!='.gz'and (b'/Use'+b'rs/')in p.read_bytes()):raise ValueError('portability '+str(p))
    z=dict(utc=now(),scope='42 early TESS SPOC products, 17 spent controls with exact prior SHA and four public Robo-AO reports only',
     files={str(p):dig(p)for p in paths},requests=jobs,reports=reports,fields=TERMS,synthetic=calibration(),
     reserve=[dict(tic=t['tic'],sector=t['sector'],role=t['role'])for t in a if t['role']in ('T','other-sealed')])
    jwrite(AL,z);code=dig(AL)
    print(code,len(paths),list(map(len,validate(code))),len(z['reserve']),sum(f.stat().st_size for f in paths))
if __name__=='__main__':lock()
