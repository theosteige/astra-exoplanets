"""Restore HADES GJ 625 observation counts from row counts rather than target summary."""
from yr_dates import *
CODE='9949ed5925165e6b2b4b1b80767df0b44956458c88209cbca5859d5c51c11e0c'
FIX=YR/'time_count.json'
def fixed():
    m=verify(CODE);a=m['selectors']['previous']
    if [(s['id'],s['count'],s['fields'])for s in a[3:5]]!=[('had1',78,['bjd']),('had2',78,['bjd'])]:raise ValueError('expected selector')
    a[3]['count']=80;a[4]['count']=84
    return m
def paths():
    return [Path('yr_meta_count.py'),TL]+[DAT/(k+e)for k in ('dr1','cab','hades')for e in ('.csv.gz','.json')]
def revised():
    return dict(scope='Same dates, labels, bjd-only selectors, all GJ625 HADES rows. No velocity, quality or activity fields. Source summaries n_ep1_meta and n_ep2_meta were 78 each. Initial had1 bjd-only projection raised ValueError: local count had1 80 before output. Header-inclusive file line counts are 81 and 85, implying 80+84 measurements consistent with the 164-record schedule. Retain both as previously spent. No new data type or target.',registration=CODE,files={str(p):dig(p)for p in paths()},local=fixed()['selectors']['previous'])
def validate(h):
    if dig(FIX)!=h:raise ValueError('count addendum')
    p=json.loads(FIX.read_bytes());p.pop('utc')
    if p!=revised():raise ValueError('count fix')
    print('PASS',len(p['files']),len(p['local']),sum(q['count']for q in p['local']))
if __name__=='__main__':
    mode=sys.argv[1]
    if mode=='seal':
        if FIX.exists()or(DAT/'had1.csv.gz').exists():raise ValueError('sealed')
        jwrite(FIX,dict(revised(),utc=now()));print(dig(FIX));validate(dig(FIX))
    elif mode in ('verify','local'):
        validate(sys.argv[2])
        if mode=='local':previous(fixed(),CODE)
    else:raise ValueError('mode')
