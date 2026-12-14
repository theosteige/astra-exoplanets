"""Bind the timing feasibility inputs and exact selectors before any new dates."""
from sj_dates import *
def lock():
    if ST.exists()or DST.exists():raise ValueError('existing stage')
    import sj_static,sj_public
    ps={Path('SJ_TIME.md'),Path('nv_base.py'),Path('prior_art.py'),Path('quiet/parts.csv'),Path('outerrv/roles.csv'),Path('outerrv/screen/observations.csv')}
    ps.update(Path('.').glob('sj_*.py'))
    ps.update(SP/f for f in ['guard.csv','prior_files.csv','history.json','allocation.csv.gz','epochs/previous.csv.gz','epochs/previous.json','prior_positions.csv','sources.csv'])
    ps.update(f for f in SJ.rglob('*')if f.is_file()and not f.name.startswith('.'))
    for m in list(sys.modules.values()):
        name=getattr(m,'__file__',None)
        if not name:continue
        f=Path(name).resolve()
        if f.parent==Path.cwd()and f.suffix=='.py':ps.add(f.relative_to(Path.cwd()))
    for f in sorted(ps):
        if f.is_symlink()or not f.resolve().is_relative_to(Path.cwd()) or (f.suffix!='.gz'and b'/Us'+b'ers/'in f.read_bytes()):raise ValueError('path '+str(f))
    d=dict(utc=now(),policy='Only date, instrument, prior product, public identity and pointing metadata. No measured science fields.',files={str(f):dig(f)for f in sorted(ps)},cadc=requests_for_dates(),prior=prior())
    jwrite(ST,d);v=validate(dig(ST));print(dig(ST),len(ps),sum(p.stat().st_size for p in ps),len(v['cadc']),len(v['prior']))
if __name__=='__main__':lock()
