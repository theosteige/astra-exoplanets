"""Two-stage RO reader. Every RV request requires its own matching preflight seal."""
from ro_cond import *
import shutil
BASE=RO/'allocation.json';PILOT=RO/'preflight';CONF=RO/'confirm.json';DATA=RO/'discovery';RESULT=RO/'results'
def queries():
    data=mk();hosts=['HD','GJ']
    if canonical(data)!=read(COND/'calendar.csv'):raise ValueError('role change')
    src=projected()[0];obs,ts=receipt(T2)
    sel=[]
    for host,cat,start,stop in [('HD','J/A+A/705/A252/yararava',99,289),('GJ',CAT,1,97)]:
        if host=='HD':
            anchor={int(k):(inst,t)for inst,t,k in src}
            allc=[r['field']for r in read(RO/'dictionary.csv')if r['table']==cat]
            ident=['recno','BJD','Inst'];sci=[k for k in allc if k not in ('Model','Ver')]
            if len(sci)!=23:raise ValueError('CCF')
        else:
            anchor={int(r['recno']):(r['Target'],t)for r,t in zip(obs,ts)}
            ident=['recno','Target','BJD'];sci=[r['key']for r in read('gaps/dictionary.csv')]
            if len(sci)!=13:raise ValueError('HN')
        d=sorted((r for r in data if r['host']==host and r['role']=='D'),key=lambda r:r['key'])
        if [r['key']for r in d]!=list(range(start,stop+1)):raise ValueError('D membership')
        for r in d:
            label,t0=anchor[r['key']]
            if abs(t0-r['time'])>1.e-8 or label!={'A':'HARPS03_3.2.5','B':'HARPS15_3.2.5','G':'GJ328'}[r['arm']]:raise ValueError('position')
        item=dict(id=host,table=cat,n=len(d),ids=[r['key']for r in d],identity=ident,science=sci,requests={})
        for k,cols in [('identity',ident),('science',sci)]:
            params={'-source':cat,'recno':str(start)+'..'+str(stop),'-out':','.join(cols),'-out.max':str(len(d)+1),'-out.form':'TSV'}
            primary=dict(service='asu',url=ENDPOINT,params=params)
            fieldlist=','.join('"'+x+'"'for x in cols);stmt='SELECT '+fieldlist+' FROM "'+cat+'" WHERE recno BETWEEN '+str(start)+' AND '+str(stop)+' ORDER BY recno'
            fallback=dict(service='tap',url='https://tapvizier.cds.unistra.fr/TAPVizieR/tap/sync',params=dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=stmt,MAXREC=len(d)+1))
            item['requests'][k]=[primary,primary,fallback,primary]
        sel.append(item)
    return dict(timing=TLOCK,resend=T2,requests=sel,roles={h:{k:[r['key']for r in data if r['host']==h and r['role']==k]for k in 'DRX'}for h in hosts})
def verify_base(code):
    doc=once(BASE,code);verify2(T2);q=queries()
    if doc['scope']!=q:raise ValueError('change')
    print('PASS RO',len(doc['files']),[x['n']for x in q['requests']],{k:[len(v[i])for i in 'DRX']for k,v in q['roles'].items()},flush=True)
    return q
def check(x,rows,phase):
    if len(rows)!=x['n']or any(list(r)!=x[phase]for r in rows):raise ValueError('columns')
    if sorted(int(r['recno'])for r in rows)!=x['ids']:raise ValueError('records')
    ref={y['key']:y for y in mk()if y['host']==x['id']and y['role']=='D'}
    for r in rows:
        role=ref[int(r['recno'])]
        t=num(r['BJD'])+2400000.
        if not np.isfinite(t)or abs(t-role['time'])>1.e-7:raise ValueError('clock')
        if r.get('Inst',r.get('Target'))!={'A':'HARPS03_3.2.5','B':'HARPS15_3.2.5','G':'GJ328'}[role['arm']]:raise ValueError('arm')
    if phase=='science':
        prev={int(y['recno']):y for y in read(PILOT/(x['id']+'.csv.gz'))}
        for r in rows:
            for k,w in prev[int(r['recno'])].items():
                if r[k]!=w and not(k=='BJD'and abs(num(r[k])-num(w))<=1.e-7):raise ValueError('preflight')
def proof(x,code,sealed=None):
    dest,phase=(DATA,'science')if sealed else(PILOT,'identity')
    m=json.loads((dest/(x['id']+'.json')).read_bytes());p=dest/(x['id']+'.csv.gz')
    if (m['phase'],m['code'],m['sealed'],m['name'],m['sha'])!=(phase,code,sealed,x['id'],dig(p)):raise ValueError('ledger')
    raw=read(p);check(x,raw,phase)
    return dict(host=x['id'],sig=dig(p),n=len(raw),receipt=dig(dest/(x['id']+'.json')))
def authorized(code,sealed):
    q=verify_base(code);doc=once(CONF,sealed)
    if doc['allocation']!=code or doc['identity']!=[proof(x,code)for x in q['requests']]:raise ValueError('identity')
    print('PASS confirmed',len(doc['files']),sum(x['n']for x in q['requests']),flush=True)
    return q
def parse_rows(request,x,phase,b):
    cols=x[phase]
    if request['service']=='asu':
        if not b.startswith(b'#'):return
        ls=[k for k in b.splitlines()if k and not k.startswith(b'#')]
        if not ls:return
        return parse_tsv(b,cols)
    if not b.strip()or b.lstrip().startswith((b'<',b'#')):return
    r=csv.DictReader(io.StringIO(b.decode('utf-8-sig')))
    if not r.fieldnames or [k.lower()for k in r.fieldnames]!=[k.lower()for k in cols]:raise ValueError('TAP schema')
    out=[]
    for row in r:
        if len(row)!=len(cols)or None in row:raise ValueError('length')
        out.append({k:(row[v]or'').strip()for k,v in zip(cols,r.fieldnames)})
    return out
def enough():
    if shutil.disk_usage(Path.cwd()).free<10*1024**3+2*1024**2:raise ValueError('space')
def request(x,code,sealed=None):
    dest,phase=(DATA,'science')if sealed else(PILOT,'identity')
    enough();dest.mkdir(exist_ok=True)
    file=dest/(x['id']+'.csv.gz');j=dest/(x['id']+'.json')
    if j.exists():return proof(x,code,sealed)
    if file.exists():raise ValueError('uncommitted')
    log=dict(phase=phase,code=code,sealed=sealed,name=x['id'],utc=now(),attempts=[])
    try:
        for i,m in enumerate(x['requests'][phase]):
            if i:time.sleep(25.)
            enough();meta,b=get(m['url'],m['params'],125);log['attempts'].append(meta)
            if meta.get('status')in (403,429):raise ValueError('cooldown')
            if meta.get('status')!=200:continue
            rows=parse_rows(m,x,phase,b)
            if rows is None:continue
            check(x,rows,phase);break
        else:raise ValueError('transport')
        rows.sort(key=lambda r:int(r['recno']))
        write(file,rows);log['sha']=dig(file)
    except Exception as e:
        jwrite(j,dict(log,error=type(e).__name__));raise
    jwrite(j,log);print('OK',x['id'],phase,len(rows),dig(file),flush=True)
    return proof(x,code,sealed)
def fetch(code,sealed=None):
    if any(dig(Path('..')/k)!=h for k,h in GUARDS.items()):raise ValueError('guards')
    if RESULT.exists()or(sealed is None and(DATA.exists()or CONF.exists())):raise ValueError('advanced')
    q=authorized(code,sealed)if sealed else verify_base(code)
    for i,x in enumerate(q['requests']):
        if i:time.sleep(6.)
        request(x,code,sealed)
def load(code,sealed):
    q=authorized(code,sealed);out={}
    for x in q['requests']:
        proof(x,code,sealed);out[x['id']]=read(DATA/(x['id']+'.csv.gz'))
    return out
if __name__=='__main__':
    cmd,*args=sys.argv[1:]
    if cmd=='verify':verify_base(*args)
    elif cmd=='probe'and len(args)==1:fetch(*args)
    elif cmd=='fetch'and len(args)==2:fetch(*args)
    elif cmd=='check'and not args:print([x['n']for x in queries()['requests']])
    else:raise ValueError('mode')
