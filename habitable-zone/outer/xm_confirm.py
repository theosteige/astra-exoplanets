"""Second gate. Verify the metadata preflight without reading velocity columns."""
from xm_release import *
def confirmation(code):
    probe=checkprobes(code)
    files=[Path('xm_confirm.py'),LOCK,*[p for p in sorted(PROBE.iterdir())if p.suffix in ('.json','.csv')]]
    if len(files)!=8 or SRC.exists():raise ValueError('unexpected footprint')
    q=XM/'confirm.json'
    if q.exists():raise ValueError('sealed')
    jwrite(q,dict(utc=now(),allocation=code,preflight=probe,files={str(p):dig(p)for p in files},scope='Three exact public discovery selectors, plus the two past CARMENES DR1 identifiers with exact dates. No reserved data.'))
    print(dig(q),len(files),[v['n']for v in authorized(code,dig(q))['public']])
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('allocation')
    confirmation(p.parse_args().allocation)
