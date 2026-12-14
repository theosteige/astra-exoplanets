"""Preflight exact journal identifiers and timestamps. A second, distinct lock gates measurements."""
from jr_calendar import *
ALLOC=J/'allocation.json';PRE=J/'preflight';CONFIRM=J/'confirm.json';OBS=J/'discovery';RESULT=J/'results'
SCI={'rv':'recno BJD RV e_RV V1 V2 V3 BERV','dtemp':'recno BJD dtemp e_dtemp','bl':'recno BJD Bl e_Bl'}
def once(p,code):
    if p.is_symlink()or dig(p)!=code:raise ValueError('seal')
    d=json.loads(p.read_bytes())
    for k,w in d['files'].items():
        f=Path(k)
        if f.is_symlink()or not f.resolve().is_relative_to(Path.cwd())or dig(f)!=w:raise ValueError('dependency '+k)
    return d
def plan():
    s,rows,count=match()
    if [x['rv']for x in count]!=[57,49,22]:raise ValueError('dates')
    assert read(J/'identifiers.csv')==[{k:str(v)for k,v in r.items()}for r in rows]
    d,r,x=([z for z in rows if z['role']==k]for k in ('D','R','X'))
    def products(t):return {s for e in t for s in e['products'].split('|')}
    if len(d)!=166 or len(r)!=147 or products(d)&(products(r)|products(x)):raise ValueError('arm split')
    if min(abs(float(u['bjd'])-float(v['bjd']))for u in d for v in r)<160.:raise ValueError('separation')
    req=[]
    for key in LAYERS:
        items=[t for t in d if t['table']==key]
        ids={z['recno']:z['raw']for z in items}
        v=np.array(sorted(map(int,ids)))
        if len(v)!=len(items):raise ValueError('indirection')
        possible=sorted(set(int(z['recno'])for z in r+x if z['table']==key))
        if set(v)&set(possible):raise ValueError('recno overlap')
        parts=np.split(v,np.flatnonzero(np.diff(v)>1)+1)
        ex=','.join(str(u[0])if len(u)==1 else str(u[0])+'..'+str(u[-1])for u in parts)
        q={'-source':REF+key,'recno':ex,'-out.max':str(len(items)+1),'-out.form':'TSV'}
        fields=SCI[key].split()
        if fields!=[v['key']for v in read(J/'dictionary.csv')if v['path']==REF+key]:raise ValueError('schema')
        req.append(dict(key=key,url=ENDPOINT,params=q,identity=['recno','BJD'],science=fields,expect=ids))
    return dict(trial='JR',time=CODE,projections=req,reserved=len(r),excluded=len(x),discovery=len(d),archive='D-only products in verified SP receipt',raw_count=2407)
def verify_plan(code):
    v=once(ALLOC,code);a=plan()
    if v['requests']!=a:raise ValueError('allocation')
    return a
def identity(t,rows,fields):
    v={z.get('recno'):z.get('BJD')for z in rows}
    if len(rows)!=len(v)or v!=t['expect']or not all(list(z)==fields for z in rows):raise ValueError('row IDs or fields')
def fetch(t,code,second=None):
    phase='science'if second else'identity';root=OBS if second else PRE
    fields=t[phase];q=dict(t['params'],**{'-out':','.join(fields)})
    root.mkdir(exist_ok=True);f=root/(t['key']+'.csv');h=f.with_suffix('.json')
    if h.exists():
        z=json.loads(h.read_bytes())
        if z['allocation']!=code or z['release']!=second or z['params']!=q or z.get('digest')!=dig(f):raise ValueError('receipt')
        identity(t,read(f),fields);return
    if f.exists():raise ValueError('orphan')
    m=dict(phase=phase,allocation=code,release=second,params=q,requests=[])
    for i in range(3):
        r,b=get(t['url'],q,80);m['requests'].append(r)
        if r.get('status')in (403,429):jwrite(h,dict(m,error='cooldown'));raise RuntimeError('cooldown')
        if r.get('status')==200 and b.strip().startswith(b'#'):break
        if i<2:time.sleep((i+1)*7)
    try:
        if r.get('status')!=200:raise ValueError('transport')
        a=parse_tsv(b,fields);identity(t,a,fields)
    except Exception as e:
        jwrite(h,dict(m,error=type(e).__name__));raise
    write(f,a);jwrite(h,dict(m,n=len(a),digest=dig(f)))
    print(phase,t['key'],len(a),dig(f),flush=True);time.sleep(1.9)
def proof(t,code):
    f=PRE/(t['key']+'.csv');p=json.loads(f.with_suffix('.json').read_bytes())
    if p['allocation']!=code or p['release']is not None or p['digest']!=dig(f)or p['params']!=dict(t['params'],**{'-out':','.join(t['identity'])}):raise ValueError('metadata preflight')
    identity(t,read(f),t['identity']);return dict(key=t['key'],n=p['n'],digest=dig(f),params=p['params'])
def valid(code,second):
    a=verify_plan(code);v=once(CONFIRM,second)
    if v['allocation']!=code or [proof(t,code)for t in a['projections']]!=v['proof']:raise ValueError('release')
    return a
def run():
    mode,*args=sys.argv[1:]
    if mode=='verify':
        z=verify_plan(args[0]);print('PASS',z['discovery'],z['reserved'],z['excluded'],[len(x['expect'])for x in z['projections']])
    elif mode=='probe':
        if CONFIRM.exists()or OBS.exists():raise ValueError('post release')
        for t in verify_plan(args[0])['projections']:fetch(t,args[0])
    elif mode=='fetch':
        for t in valid(*args)['projections']:fetch(t,*args)
    else:raise ValueError('scope')
if __name__=='__main__':run()
