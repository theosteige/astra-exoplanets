"""Allocate a discovery-only timing subset after the preflight. Never request measurements."""
from tr_search import *
def register():
    if DLOCK.exists():raise FileExistsError('sealed')
    old=json.loads(TS.read_bytes())
    files={Path(k)for k in old['files']}|{TS,Path('TR_DISCOVERY.md'),Path('gx_replay.py'),Path('GX.md'),Path('gx_replay.log')}
    files.update(Path('.').glob('tr_*.py'))
    files.update(k for k in R.glob('*')if k.is_file()and k.suffix in ('.csv','.json'))
    files.update(k for k in (R/'timing').glob('*')if k.suffix in ('.gz','.json'))
    if not Path('gx_replay.log').read_text().endswith('No archive or epoch access.\n'):raise ValueError('Gaia')
    if any(f.is_symlink()or not f.resolve().is_relative_to(Path.cwd())for f in files):raise ValueError('scope')
    if [{k:str(v)for k,v in x.items()}for x in injections()]!=read(R/'injections.csv'):raise ValueError('testing geometry')
    calls,t=roles()
    obj=dict(time=TIME_SHA,utc=now(),role='17 time-approved TRAPPIST-S directions. Discovery only for nine named, 57,056 rows. All other measurements closed.',targets=t,queries=calls,
        synthetic=artificial(),files={str(k):dig(k)for k in sorted(files)})
    jwrite(DLOCK,obj);print('signed',dig(DLOCK),len(files),len(authorized(dig(DLOCK))),sum(f.stat().st_size for f in files))
if __name__=='__main__':register()
