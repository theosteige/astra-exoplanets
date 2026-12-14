"""Bind all four verified metadata-only projections before releasing discovery selectors."""
from nd_release import *
def seal(code):
    if OBS.exists()or RELEASE.exists():raise ValueError('already released')
    q=approved(code);result=proof(q,code)
    files={p:dig(Path(p))for p in ['nd_confirm.py','nd_release.py',str(ALLOC)]}
    for sel in q['queries']:
        for ext in ['.csv.gz','.json']:
            f=PRE/(sel['key']+ext);files[str(f)]=dig(f)
    jwrite(RELEASE,dict(utc=now(),allocation=code,probe=result,files=files))
    print('PASS',len(files),dig(RELEASE))
if __name__=='__main__':
    if sys.argv[1]=='seal':seal(sys.argv[2])
    elif sys.argv[1]=='verify':
        q=allowed(*sys.argv[2:])
        print('PASS',len(q['queries']),sum(len(z['ids'])for z in q['queries']),sum(map(len,q['DR1']['dates'].values())),len(q['protected']))
    else:raise ValueError('mode')
