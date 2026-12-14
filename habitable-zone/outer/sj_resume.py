"""Metadata only. Keep the affected star closed. Complete the six previously authorized, past-ID-only requests."""
import sj_dates as original
from sj_dates import *
CODE='d2357fc0d4533a7b4fcd41f23715baf1691db99ff9b09faa8312db6774dc3ff0'
SKIP='cadc:CFHT/2445928v.fits';ADD=SJ/'resume.json'
def past():
    original_plan=validate(CODE)
    z=original_plan['cadc']
    for x in z[:7]:
        f=DST/(x['id']+'.csv.gz');info=json.loads((DST/(x['id']+'.json')).read_bytes());a=read(f)
        if info['output']!=dig(f)or info['registration']!=CODE:raise ValueError('receipt')
        if x['id']!='a06':
            if 'problem'in info:raise ValueError('different incident')
            verify(a,x);continue
        if info.get('problem')!='source mismatch'or len(a)!=790:raise ValueError('incident')
        match=[r for r in a if r['uri']==SKIP]
        if len(match)!=1:raise ValueError('source')
        good=[r for r in a if r['uri']!=SKIP]
        verify(good,dict(x,count=789))
        try:verify(match,dict(x,count=1))
        except ValueError as err:
            if str(err)!='source mismatch':raise
        else:raise ValueError('expected mismatch')
    v=z[7:]
    if len(v)!=6 or any('star'in t or t['count']!=45 for t in v):raise ValueError('scope')
    return v
def register():
    if ADD.exists()or any(DST.glob('m*.json')):raise ValueError('existing')
    tasks=past();f={ST,Path(__file__).relative_to(Path.cwd()),Path('sj_power.py'),*DST.glob('*.gz'),*DST.glob('*.json')}
    jwrite(ADD,dict(utc=now(),scope='Only finish m00 to m05 of previous date-only plan, same six lists of 45 URIs. No further target query. Keep all Gl617B products ineligible. Exclude prior unknown date if still unresolved.',mismatch=SKIP,original=CODE,files={str(p):dig(p)for p in sorted(f)},cadc=tasks))
    print(dig(ADD),len(f),len(tasks))
def confirm(code):
    d=json.loads(ADD.read_bytes())
    if dig(ADD)!=code or d['original']!=CODE or d['cadc']!=past():raise ValueError('amendment')
    for f,h in d['files'].items():
        if dig(Path(f))!=h:raise ValueError('changed '+f)
    return d
def resume(code):
    d=confirm(code)
    def limited(s):
        if s!=CODE or confirm(code)!=d:raise ValueError('changed selector')
        return d
    original.validate=limited
    original.remote(CODE)
if __name__=='__main__':
    if sys.argv[1:]==['--lock']:register()
    elif sys.argv[1]=='--verify':print('PASS',len(confirm(sys.argv[2])['files']))
    elif sys.argv[1]=='--finish':resume(sys.argv[2])
    else:raise SystemExit('use --verify or --finish with the supplement digest')
