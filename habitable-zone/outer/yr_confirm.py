"""Issue the second authorization only if every scheduled journal row is exact."""
from yr_release import *
def release(code):
    if RELEASE.exists()or OBS.exists()or OUTPATH.exists():raise ValueError('existing data')
    p,_=approved(code);r=proof(code,p['HN'])
    inputs=[Path('yr_confirm.py'),ALLOC,PRE/'hn.csv',PRE/'hn.json']
    jwrite(RELEASE,dict(allocation=code,utc=now(),scope='159 preflighted HN discovery records, 379 Wolf 359 SPIRou discovery headers, exactly 286 archived CARMENES discovery records, 112 earlier Gl436 control headers only. No other measurements or dates.',probe=r,files={str(f):dig(f)for f in inputs}))
    print(dig(RELEASE));allowed(code,dig(RELEASE))
OUTPATH=YR/'results'
if __name__=='__main__':
    op,*codes=sys.argv[1:]
    if op=='seal':release(*codes)
    elif op=='verify':
        p,a=allowed(*codes);print('PASS',len(p['IR']['ids']),sum(map(len,p['DR1']['dates'].values())),len(p['HN']['ids']),len(p['control']),len(p['protected']))
    else:raise ValueError('mode')
