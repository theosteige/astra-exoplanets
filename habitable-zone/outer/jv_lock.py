"""Write the exact discovery-only authorization. Remote verification by a separate agent required."""
from jv_sim import *
def lock():
    if OBS.exists()or AUTH.exists():raise ValueError('already locked')
    plans,props=registry()
    if dryrun()!=json.loads((JV/'synthetic.json').read_bytes()):raise ValueError('simulation')
    ps={Path('JV_PLAN.md'),Path('quiet/hosts.csv'),Path('quiet/parts.csv'),Path('quiet/reaudit.json'),Path('g687/nightly.csv.gz')}
    ps.update(Path('quiet')/x for x in ['dates/q02.csv','dates/q02.json','discovery/q00.json','discovery/q01.json','discovery/q05.json','discovery/q01.csv'])
    ps.update(Path('north/time')/(k+'.csv')for k in ['v01','v11'])
    ps.update(Path('.').glob('jv_*.py'));ps.update(Path('.').glob('sj_*.py'))
    for f in [ST,ADD]:
        ps.update(Path(k)for k in json.loads(f.read_bytes())['files'])
    for folder in [SJ,JV]:
        ps.update(f for f in folder.rglob('*') if f.is_file()and not f.name.startswith('.'))
    for m in list(sys.modules.values()):
        f=getattr(m,'__file__',None)
        if not f:continue
        p=Path(f).resolve()
        if p.parent==Path.cwd()and p.suffix=='.py':ps.add(p.relative_to(Path.cwd()))
    for p in sorted(ps):
        if not p.resolve().is_relative_to(Path.cwd()) or p.is_symlink()or (p.suffix!='.gz'and b'/Us'+b'ers/'in p.read_bytes()):raise ValueError('private '+str(p))
    payload=dict(utc=now(),scope='GJ1151 and Gl436 discovery headers, prior DR1/HN rows and single public contrast table only. No q02 observations or other files.',timing=[dig(ST),dig(ADD)],selectors=plans,files={str(p):dig(p)for p in sorted(ps)})
    jwrite(AUTH,payload)
    code=dig(AUTH);approved(code);print(code,len(ps),sum(f.stat().st_size for f in ps))
if __name__=='__main__':lock()
