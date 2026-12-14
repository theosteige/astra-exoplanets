"""Bind the three preflight receipts and exact projected prior discovery rows."""
from xr_release import *
ALLOC='6ad928f74b2dfcd4fdf087140bbff25fe996c30d442e0ceb20be52a963df3c42'
def sign():
    if CONF.exists()or OBS.exists()or RESULT.exists():raise ValueError('advanced')
    s=check(ALLOC);ids=[receipt(x,ALLOC,None)for x in s['chosen']]
    paths={Path('xr_confirm.py'),BASE,*PILOT.glob('*.csv.gz'),*PILOT.glob('*.json')}
    if len(paths)!=8 or any(p.is_symlink()or not p.resolve().is_relative_to(Path.cwd())for p in paths):raise ValueError('file count')
    checkspace();jwrite(CONF,dict(utc=now(),allocation=ALLOC,identities=ids,protection='Only the three preflighted discovery projections from prior local archives. No HARPS-N or X retrieval.',files={str(x):dig(x)for x in sorted(paths)}))
    approved(ALLOC,dig(CONF));print(dig(CONF))
if __name__=='__main__':
    if sys.argv[1]=='seal':sign()
    elif sys.argv[1]=='verify':approved(ALLOC,sys.argv[2])
    else:raise ValueError('stage')
