"""Discovery release only after the precise identity response and a second remote check."""
from gg_release import *
FIRST='6b710c01c72b053d382f389c05e1b4ae2a41a3afd6996bb2a2eb63fff80a1daa'
def seal():
    if CONF.exists()or OBS.exists()or RESULT.exists():raise ValueError('advanced')
    q=verify_plan(FIRST)
    successful=[proof(a,FIRST)for a in q['requested']]
    files={ALLOC,Path('gg_confirm.py'),*PRE.glob('*.csv.gz'),*PRE.glob('*.json')}
    if len(files)!=8:raise ValueError('preflight receipt')
    if any(any(part in f.read_bytes()for part in (b'/Us'+b'ers/',b'Bearer'+b' '))for f in PRE.glob('*.json')):raise ValueError('path')
    jwrite(CONF,dict(utc=now(),scope='GJ 649 only. The same 175 individual discovery identities after independent authorization. All 57 prospective HARPS-N exposures remain closed including the 12 and nine stricter subsets. No other data.',allocation=FIRST,identity=successful,files={str(f):dig(f)for f in sorted(files)}))
    authorized(FIRST,dig(CONF));print(dig(CONF),len(files))
if __name__=='__main__':
    if sys.argv[1]=='lock':seal()
    elif sys.argv[1]=='verify':authorized(FIRST,sys.argv[2])
    else:raise ValueError('mode')
