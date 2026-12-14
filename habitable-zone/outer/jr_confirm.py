"""Two-stage release. Issue the science digest only after exact selector evidence."""
from jr_release import *
def create(code):
    if CONFIRM.exists()or OBS.exists()or RESULT.exists():raise ValueError('already open')
    a=verify_plan(code)
    good=[proof(t,code)for t in a['projections']]
    files=[Path('jr_confirm.py'),ALLOC,*sorted(PRE.glob('*.csv')),*sorted(PRE.glob('*.json'))]
    if len(files)!=8:raise ValueError('preflight')
    jwrite(CONFIRM,dict(allocation=code,utc=now(),proof=good,files={str(f):dig(f)for f in files},scope='57 discovery LBL rows, 57 dTemp and 52 Bl. Reuse prior SP discovery headers only. No other science or observations.'))
    value=dig(CONFIRM);valid(code,value);print(value)
if __name__=='__main__':
    if sys.argv[1]=='seal':create(sys.argv[2])
    elif sys.argv[1]=='verify':
        v=valid(*sys.argv[2:]);print('PASS',v['discovery'],v['reserved'],v['excluded'],v['raw_count'])
    else:raise ValueError
