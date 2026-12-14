"""Strict Gl 445 D-only lock. No SPIRou target-reader or late-CLS measurement reader."""
from dt_power import *
from types import SimpleNamespace as NS
ALLOC=U/'allocation.json';SCI=U/'discovery';RESULT=U/'results';PRE=U/'projection.json'
FIELDS_D={'carm':'object bjd a_rv err_a_rv rv err_rv dlw ccf_fwhm ccf_bis halpha berv nad1 nad2 drift spec_flag', 'cls':'CPS Inst ObID BJD recno RVel e_RVel SVal cts'}
CTRL=Path('joint1151/sanitized')
def selection():
    v=roles();old=projections()
    if read(U/'roles.csv')!=[{k:str(x)for k,x in z.items()}for z in v]:raise ValueError('row drift')
    cls=[z for z in v if z['tag']in ('HIk','HIj')];dr=[z for z in v if z['tag']=='DR1'];sp=[z for z in v if z['role']=='R']
    if len(dr)!=66 or len(cls)!=28 or len(sp)!=205:raise ValueError('counts')
    if min(abs(x['jd']-y['jd'])for x in dr+cls for y in sp)<=1.02:raise ValueError('adjacent')
    d,cl=[t for t in proposals()['projections']if 'path'in t]
    d=dict(d,filters={'object':['J11476+786'],'bjd':sorted(num(r['jd'])for r in dr)},data=FIELDS_D['carm'].split())
    cl=dict(cl,n=28,filters={'CPS':['gl445'],'recno':sorted(int(r['identifier'])for r in cls),'BJD':sorted(num(r['jd'])for r in cls)},data=FIELDS_D['cls'].split())
    if max(cl['filters']['BJD'])>=SPLIT or len(set(cl['filters']['recno']))!=28:raise ValueError('late')
    if {int(r['recno'])for r in old['cls']if num(r['BJD'])>=SPLIT}&set(cl['filters']['recno']):raise ValueError('protected')
    c=read('joint1151/potential.csv');allowed=[z['key']for z in c if z['mode']=='control'and z['star']=='Gl436']
    if len(allowed)!=112 or set(allowed)&{x['identifier']for x in sp}:raise ValueError('control')
    if dig(CTRL/'headers.jsonl.gz')!=json.loads((CTRL/'receipt.json').read_bytes())['packed']:raise ValueError('old control')
    if dig(Path('g687/nightly.csv.gz'))!=json.loads(Path('g687/extract.json').read_bytes())['nightly']:raise ValueError('687')
    return dict(D=[d,cl],R=[x['identifier']for x in sp],spent_436=allowed,spent_687='g687/nightly.csv.gz')
def identify(t,v,science):
    fields=t['data']if science else t['columns']
    if len(v)!=t['n']or any(list(r)!=fields for r in v):raise ValueError('shape '+t['id'])
    expected=read(OUT/(t['id']+'.csv.gz'))
    target=[r for r in expected if t['id']=='carm'or num(r['BJD'])<SPLIT]
    key='bjd'if t['id']=='carm'else 'BJD'
    rows=sorted(v,key=lambda z:num(z[key]))
    if sorted(target,key=lambda z:num(z[key]))!=[{k:str(v[k])for k in t['columns']}for v in rows]:raise ValueError('identity '+t['id'])
    if t['id']=='cls'and (max(num(z[key])for z in rows)>=SPLIT or any(r['CPS']!='gl445'for r in rows)):raise ValueError('late')
    return rows
def dry():
    if PRE.exists()or ALLOC.exists()or SCI.exists():raise ValueError('existing preflight')
    pa.set_cpu_count(1);pa.set_io_thread_count(1)
    reg=selection();counts={}
    for t in reg['D']:
        # The same registered identity/date projections. No additional fields.
        rows,_=local(t);u=identify(t,rows,False)
        counts[t['id']]=dict(n=len(u),fields=t['columns'],identity=sha(json.dumps(u,sort_keys=True).encode()))
    jwrite(PRE,dict(utc=now(),parent=CODE,projection=reg,dry=counts))
    print('PREFLIGHT',[(k,z['n'])for k,z in counts.items()])
def approved(code):
    if ALLOC.is_symlink()or dig(ALLOC)!=code:raise ValueError('registration')
    m=json.loads(ALLOC.read_bytes())
    for k,h in m['files'].items():
        p=Path(k)
        if p.is_symlink()or not p.is_file()or not p.resolve().is_relative_to(Path.cwd())or dig(p)!=h:raise ValueError('input '+k)
    a=selection();r=json.loads(PRE.read_bytes())
    if m['parent']!=CODE or r['parent']!=CODE or r['projection']!=a or m['projection']!=a:raise ValueError('wrong selectors')
    print('PASS',len(m['files']),*[t['n']for t in a['D']],len(a['R']),len(a['spent_436']))
    return a
def science(code):
    a=approved(code);pa.set_cpu_count(1);pa.set_io_thread_count(1)
    if not H or any(dig(ROOT/k)!=v for k,v in GUARDS.items()):raise ValueError('stale protections')
    SCI.mkdir(exist_ok=True)
    for t in a['D']:
        dest=SCI/(t['id']+'.csv.gz');g=SCI/(t['id']+'.json')
        if dest.exists()or g.exists():raise ValueError('already opened')
        # Exactly the same predicates as in dry(), with measurement fields added.
        rows,_=local(dict(t,columns=t['data']));v=identify(t,rows,True)
        write(dest,v);jwrite(g,dict(utc=now(),n=t['n'],approved=code,key=t['id'],output=dig(dest)))
        print(t['id'],len(v),dig(dest),flush=True)
def opened(code):
    a=approved(code);out={}
    for t in a['D']:
        f=SCI/(t['id']+'.csv.gz');g=json.loads((SCI/(t['id']+'.json')).read_bytes())
        if g['approved']!=code or g['n']!=t['n']or g['output']!=dig(f):raise ValueError('science receipt')
        out[t['id']]=identify(t,read(f),True)
    return out
if __name__=='__main__':
    if sys.argv[1]=='dry':dry()
    elif sys.argv[1]=='verify':approved(sys.argv[2])
    elif sys.argv[1]=='science':science(sys.argv[2])
    else:raise ValueError('scope')
