"""Two-stage prior-discovery loader. There is no function here to retrieve HARPS-N measurements."""
from xr_power import *
BASE=XR/'allocation.json';PILOT=XR/'preflight';CONF=XR/'confirm.json';OBS=XR/'discovery';RESULT=XR/'results'
HARPS='drs_ccf_rvc drs_ccf_noise drs_dvrms drs_ccf_fwhm drs_ccf_contrast drs_bis_span drs_berv drs_snr'.split()
CLS='RVel e_RVel SVal cts'.split()
def labels():
    d=build(dates());compare(d);roles=plan_rows(d)
    if canonical(roles)!=read(OUT/'plan.csv.gz'):raise ValueError('calendar')
    return roles
def selection():
    roles=labels()
    active=[x for x in roles if x['role']=='D'];R=[x for x in roles if x['role']=='R']
    if [sum(q['host']==k for q in active)for k in ['164','994']]!=[731,285]:raise ValueError('D')
    if [sum(q['host']==k for q in R)for k in ['164','994']]!=[213,149]or any(q['arm']!='N'for q in R):raise ValueError('R')
    if any(x['arm']=='N'for x in active):raise ValueError('closure')
    guards=[]
    for h in ['164','994']:
        dd=[q for q in active if q['host']==h];rr=[q for q in R if q['host']==h]
        if min(abs(u['bjd']-v['bjd'])for u in dd for v in rr)<=TAU:raise ValueError('clock overlap')
        for arm in list('KJA'if h=='164'else'KJH')+['N']:
            selected=[v for v in dd+rr if v['arm']==arm]
            a=min(abs((v['bjd']+DEG[arm]/360.+.5)%1.-.5)for v in selected)
            if a<.08:raise ValueError('near boundary')
            guards.append(dict(host=h,arm=arm,n=len(selected),nights=len(set(v['night']for v in selected)),longitude=DEG[arm],closest_noon=a))
    qr=[]
    for spec in plan()['scope']:
        key=spec['id']
        if key not in ('cls164','cls994','harps'):continue
        pick=[v for v in active if v['src']==key];filters={**spec['filters']}
        if key=='harps':
            filters['adp_dpid']=sorted(q['identifier']for q in pick)
            filters['tel_object']=['HD99492','HD099492']
            targets=HARPS
        else:
            filters.update(recno=sorted(int(q['recno'])for q in pick),Inst=sorted(set({'K':'k','J':'j','A':'apf'}[q['arm']]for q in pick)),ObID=sorted(set(q['identifier']for q in pick)))
            targets=CLS
        qr.append(dict(id=key,path=spec['path'],filters=filters,n=len(pick),identity=spec['columns'],measurement=spec['columns']+targets))
    if [q['n']for q in qr]!=[731,197,88]:raise ValueError('product counts')
    return dict(chosen=qr,bins=guards,roles=Counter(q['role']for q in roles),timing=CODE,embargo='All HARPS-N, all companion data, all X rows, all older treatment/test exposures including the two ESPRESSO IDs and equivalents, every additional measurement. No use of the two GJ 429-labeled nights.')
def check(code):
    m=once(BASE,code);s=selection()
    if m['scope']!=s:raise ValueError('selectors')
    print('PASS XR',len(m['files']),[x['n']for x in s['chosen']],s['roles'],flush=True)
    return s
def order(q,r):return r['adp_dpid']if q['id']=='harps'else str(int(r['recno'])).zfill(8)
def validate(q,rows,name):
    if len(rows)!=q['n']or any(list(v)!=q[name]for v in rows):raise ValueError('projection')
    spec,=[a for a in plan()['scope']if a['id']==q['id']]
    old=inspect(spec,CODE)[0]
    if name=='measurement':
        orig=read(PILOT/(q['id']+'.csv.gz'))
        if [{k:v[k]for k in q['identity']}for v in rows]!=orig:raise ValueError('identity preflight')
    old={order(q,r):r for r in old}
    if len(set(order(q,r)for r in rows))!=len(rows):raise ValueError('duplicate')
    for r in rows:
        if {k:r[k]for k in q['identity']}!=old[order(q,r)]:raise ValueError('identity drift')
        if any(str(r[k])not in set(map(str,f))for k,f in q['filters'].items()):raise ValueError('incorrect target')
def receipt(q,code,sealed):
    dest,name=(PILOT,'identity')if sealed is None else(OBS,'measurement')
    f=dest/(q['id']+'.csv.gz');m=json.loads((dest/(q['id']+'.json')).read_bytes())
    if (m['name'],m['scope'],m['code'],m['sealed'],m['sha'])!=(name,q,code,sealed,dig(f)):raise ValueError('receipt mismatch')
    rows=read(f);validate(q,rows,name)
    return dict(id=q['id'],n=len(rows),sha=dig(f))
def approved(code,sealed):
    q=check(code);doc=once(CONF,sealed)
    if doc['allocation']!=code or doc['identities']!=[receipt(x,code,None)for x in q['chosen']]:raise ValueError('pilot')
    print('PASS released',len(doc['files']),sum(x['n']for x in q['chosen']),flush=True)
    return q
def checkspace():
    if shutil.disk_usage(Path.cwd()).free<10*1024**3+4*1024**2:raise ValueError('space')
def request(q,code,sealed):
    dest,name=(PILOT,'identity')if sealed is None else(OBS,'measurement')
    f=dest/(q['id']+'.csv.gz');j=f.with_suffix('').with_suffix('.json')
    if j.exists():return receipt(q,code,sealed)
    if f.exists():raise ValueError('uncommitted')
    checkspace();d=dict(utc=now(),name=name,scope=q,code=code,sealed=sealed)
    try:
        raw,_=local(dict(q,columns=q[name]));rows=canonical(sorted(raw,key=lambda r:order(q,r)));validate(q,rows,name)
        checkspace();write(f,rows);d.update(sha=dig(f))
    except Exception as e:
        jwrite(j,dict(d,error=type(e).__name__));raise
    jwrite(j,d);print(name,q['id'],len(rows),d['sha'],flush=True)
    return receipt(q,code,sealed)
def fetch(code,sealed=None):
    checkspace()
    if not H or any(dig(Path('..')/k)!=h for k,h in GUARDS.items()):raise ValueError('previous roles')
    if RESULT.exists()or(sealed is None and (OBS.exists()or CONF.exists())):raise ValueError('advanced')
    s=check(code)if sealed is None else approved(code,sealed)
    pa.set_cpu_count(1);pa.set_io_thread_count(1)
    (PILOT if sealed is None else OBS).mkdir(exist_ok=True)
    for q in s['chosen']:request(q,code,sealed)
def load(code,sealed):
    z=approved(code,sealed);out={}
    for q in z['chosen']:
        receipt(q,code,sealed);out[q['id']]=read(OBS/(q['id']+'.csv.gz'))
    return out
if __name__=='__main__':
    cmd,*args=sys.argv[1:]
    if cmd=='verify':check(*args)
    elif cmd=='probe'and len(args)==1:fetch(*args)
    elif cmd=='fetch'and len(args)==2:fetch(*args)
    elif cmd=='audit'and not args:print(selection()['bins'])
    else:raise ValueError('stage')
