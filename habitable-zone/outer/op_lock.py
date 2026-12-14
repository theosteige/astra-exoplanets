"""Persist selectors and exact inputs before opening any new individual date."""
from op_dates import *
def freeze():
    if LOCK.exists()or OUT.exists():raise ValueError('already locked')
    import op_assess,op_cross,op_catalog,dt_guard
    if any(dig(Path('..')/k)!=h for k,h in GUARDS.items()):raise ValueError('guard')
    if len(read(A/'guard.csv'))!=180 or len(read(A/'history.csv.gz'))!=856 or len(read(A/'hits.csv'))!=10:raise ValueError('tallies')
    if not all(num(v['minimum'])>400. and int(v['identity'])==0 for v in read(A/'last.csv')):raise ValueError('overlap')
    if dig(N/'time_lock.json')!='25c0725900a10c03248732d45cadfad75a930beb00166a019e04f37e645ac004':raise ValueError('ND chronology')
    files=set(Path('.').glob('op_*.py'))
    files.update(Path(z)for z in ['OP_TIME.md','ND_PLAN.md','ND_RESULTS.md','ND_TIME.md','ND_WINDOW.md','ND_ADAPTER.md','HW_RESULTS.md','sporeshwo/history_extra.json','sporeshwo/table3.csv','sporeshwo/columns.csv','spirou/epochs/previous.csv.gz'])
    for f in ['stars.csv','time_lock.json','allocation.json','window_lock.json','confirm.json','adapter.json','plan/schedule.csv.gz','plan/eligible.csv','plan/prior_periods.csv','plan/overlap.csv','plan/neid.csv.gz','plan/vis.csv.gz','adapter/quality.csv','adapter/published.csv','adapter/noise.csv','adapter/screen.csv','adapter/window_screen.csv']:files.add(N/f)
    for k in ['Gl411','cls','dr1','neid','clusters']:
        for ext in ['.csv.gz','.json']:files.add(N/'dates'/(k+ext))
    for f in Path('spjoint/epochs').glob('m0?.csv.gz'):files.add(f)
    files.update(f for f in A.glob('*')if f.is_file()and f.suffix!='.log')
    for module in list(sys.modules.values()):
        p=getattr(module,'__file__',None)
        if p and Path(p).resolve().parent==Path.cwd()and Path(p).suffix=='.py':files.add(Path(p).resolve().relative_to(Path.cwd()))
    for p in files:
        if p.is_symlink()or not p.resolve().is_relative_to(Path.cwd()):raise ValueError('scope')
        b=gzip.decompress(p.read_bytes())if p.suffix=='.gz'else p.read_bytes()
        if b'/Us'+b'ers/'in b:raise ValueError('portability '+str(p))
    jwrite(LOCK,dict(utc=now(),scope='GJ 411 calendar and duplicate reconciliation only',selectors=selectors(),files={str(p):dig(p)for p in sorted(files)}))
    verify(dig(LOCK));print(dig(LOCK),sum(p.stat().st_size for p in files))
if __name__=='__main__':freeze()
