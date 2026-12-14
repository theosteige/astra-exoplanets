"""Exact GP649 early discovery identifiers. A second remote receipt is required before science."""
from gg_select import *
ALLOC=U/'allocation.json';PRE=U/'preflight';CONF=U/'confirm.json';OBS=U/'discovery';RESULT=U/'results'
def canon(a):return [{k:str(v)for k,v in r.items()}for r in a]
def request():
    data=summaries()
    if any(canon(v)!=read(OUT/k)for k,v in data.items()):raise ValueError('membership drift')
    hn=data['hn.csv'];old=data['optical.csv']
    active={k:[r for r in hn if r['role']==k]for k in 'DRX'}
    if list(map(len,active.values()))!=[86,57,4]:raise ValueError('HN')
    keys=sorted(int(r['key'])for r in active['D'])
    a=np.asarray(keys);ranges=np.split(a,np.where(np.diff(a)>1)[0]+1)
    expr=','.join(str(x[0])if len(x)==1 else str(x[0])+'..'+str(x[-1])for x in ranges)
    if expr!='131..155,159..180,184..192,196..197,201..203,205..224,226..230':raise ValueError('record selection')
    g=plan()['projections'][-1];params=dict(g['params'],recno=expr)
    del params['-out'];params['-out.max']='87'
    columns='recno Target BJD RV e_RV CaII e_CaII Halpha e_Halpha NaI e_NaI HeI e_HeI'.split()
    if columns!=[x['key']for x in read(GP/'dictionary.csv')]:raise ValueError('dictionary')
    hnreq=dict(id='gaps',n=86,url=g['endpoint'],query=params,keys=keys,identity=g['columns'],science=columns)
    cls=[x for x in old if x['source']=='cls'and x['role']=='D']
    vis=[x for x in old if x['source']=='vis'and x['role']=='D']
    c,v=plan()['projections'][:2]
    first=dict(id='cls',n=34,path=c['path'],filters={'CPS':['hip83043'],'BJD':sorted(x['t']for x in cls),'recno':sorted(int(x['key'])for x in cls),'Inst':['j','k']},identity=c['columns'],science=c['columns']+'RVel e_RVel SVal cts'.split())
    second=dict(id='vis',n=55,path=v['path'],filters={'object':['J16581+257'],'bjd':sorted(x['t']for x in vis)},identity=v['columns'],science=v['columns']+'a_rv err_a_rv rv err_rv dlw ccf_fwhm ccf_bis halpha berv nad1 nad2 drift spec_flag'.split())
    if len(cls)!=34 or len(vis)!=55 or max(first['filters']['BJD'])>=SPLIT-.05:raise ValueError('local')
    return dict(time=CODE,repair=CODE2,requested=[first,second,hnreq],held=[x['key']for x in active['R']],shield=[x['key']for x in hn if x['shield']],strict=[x['key']for x in hn if x['strict']],omitted=[x['key']for x in active['X']])
def verify_plan(code):
    v=once(ALLOC,code);q=request()
    if v['scope']!=q:raise ValueError('allocation')
    print('PASS GG',len(v['files']),[x['n']for x in q['requested']],len(q['held']),len(q['shield']),len(q['strict']),flush=True)
    return q
def validate_rows(a,rows,stage):
    if len(rows)!=a['n']or any(list(x)!=a[stage]for x in rows):raise ValueError('shape')
    old=read(D/(a['id']+'.csv.gz'))
    if a['id']=='gaps':selected=[x for x in old if int(x['recno'])in a['keys']]
    else:selected=[x for x in old if all((num(x[k])if k in ('BJD','bjd','recno')else x[k])in v for k,v in a['filters'].items())]
    signature=lambda r:tuple(str(r[k])for k in a['identity'])
    if sorted(map(signature,selected))!=sorted(map(signature,rows)):raise ValueError('identity drift')
    if a['id']=='cls'and max(num(x['BJD'])for x in rows)>=SPLIT-.05:raise ValueError('reserve')
def proof(a,code,release=None):
    d,stage=(OBS,'science')if release else(PRE,'identity')
    f=d/(a['id']+'.csv.gz');m=d/(a['id']+'.json');proof=json.loads(m.read_bytes())
    if proof['selection']!=a or proof['code']!=code or proof['confirmation']!=release or proof['phase']!=stage or proof['output']!=dig(f):raise ValueError('receipt')
    rows=read(f);validate_rows(a,rows,stage)
    return dict(id=a['id'],n=len(rows),sha=dig(f),receipt=dig(m))
def payload(a,code,release=None):
    d,stage=(OBS,'science')if release else(PRE,'identity')
    m=d/(a['id']+'.json');f=d/(a['id']+'.csv.gz');d.mkdir(exist_ok=True)
    if m.exists():return proof(a,code,release)
    if f.exists():raise ValueError('partial')
    log=dict(code=code,selection=a,confirmation=release,utc=now(),phase=stage,http=[])
    try:
        if a['id']=='gaps':
            params=dict(a['query'],**{'-out':','.join(a[stage])})
            for i in range(3):
                r,b=get(a['url'],params,95);log['http'].append(r)
                if r.get('status')in (403,429):raise ValueError('cooldown')
                if r.get('status')==200 and b.strip().startswith(b'#'):break
                if i<2:time.sleep(8.+8.*i)
            if r.get('status')!=200:raise ValueError('transport')
            rows=parse_tsv(b,a[stage])
        elif a['id']in ('vis','cls'):
            rows,_=local(dict(a,columns=a[stage]));rows.sort(key=lambda r:num(r['bjd'if a['id']=='vis'else'BJD']))
        else:raise ValueError('scope')
        validate_rows(a,rows,stage)
    except Exception as e:
        jwrite(m,dict(log,error=type(e).__name__));raise
    write(f,rows);jwrite(m,dict(log,output=dig(f)))
    print(stage,a['id'],len(rows),dig(f),flush=True)
    return proof(a,code,release)
def authorized(code,release):
    q=verify_plan(code);m=once(CONF,release)
    if m['allocation']!=code or m['identity']!=[proof(a,code)for a in q['requested']]:raise ValueError('confirmation mismatch')
    print('PASS confirmed',sum(a['n']for a in q['requested']),flush=True)
    return q
def retrieve(code,release=None):
    if any(dig(Path('..')/k)!=v for k,v in GUARDS.items()):raise ValueError('external')
    if RESULT.exists()or (release is None and (OBS.exists()or CONF.exists())):raise ValueError('advanced')
    q=authorized(code,release)if release else verify_plan(code)
    pa.set_cpu_count(1);pa.set_io_thread_count(1)
    for a in q['requested']:payload(a,code,release)
def load(code,release):
    q=authorized(code,release);out={}
    for a in q['requested']:
        proof(a,code,release);out[a['id']]=read(OBS/(a['id']+'.csv.gz'))
    return out
if __name__=='__main__':
    cmd,*args=sys.argv[1:]
    if cmd=='verify':verify_plan(*args)
    elif cmd=='confirm':authorized(*args)
    elif cmd=='probe'and len(args)==1:retrieve(*args)
    elif cmd=='fetch'and len(args)==2:retrieve(*args)
    elif cmd=='dry':print([x['n']for x in request()['requested']])
    else:raise ValueError('mode')
