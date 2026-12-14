"""Separate post-identity seal. New measurements require independent remote verification."""
from op_release import *
FIRST='78c98af24fb47e3c4c604d1fc1b433e9fc4a4a0e807e215f8bc2a1eaed527b61'
def make():
    if CONF.exists()or OBS.exists()or RESULT.exists():raise ValueError('already advanced')
    q=check_plan(FIRST);v=[proof(t,FIRST)for t in q['new_D']]
    files={ALLOC,Path('op_confirm.py'),*PRE.glob('*.json'),*PRE.glob('*.csv.gz')}
    if len(files)!=6:raise ValueError('extra files')
    if any(any(part in f.read_bytes()for part in (b'/Us'+b'ers/',b'Bearer'+b' '))for f in PRE.glob('*.json')):raise ValueError('path')
    jwrite(CONF,dict(utc=now(),scope='OP D only, 106 exact SOPHIE and 487 previous CLS plus released D controls. All R remain sealed.',allocation=FIRST,evidence=v,files={str(f):dig(f)for f in sorted(files)}))
    authorized(FIRST,dig(CONF));print(dig(CONF),len(files))
if __name__=='__main__':
    if sys.argv[1]=='verify':authorized(FIRST,sys.argv[2])
    elif sys.argv[1]=='lock':make()
    else:raise ValueError('mode')
