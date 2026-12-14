"""Exact ADQL statement-level preflight and separately sealed discovery-only release."""
from nd_select import *
ALLOC=ND/'allocation.json';RELEASE=ND/'confirm.json';PRE=ND/'preflight';OBS=ND/'observed'
A='cntr expid l2filename l2procversion swversion obsmjd exptime obsmode object qobject sciobj simbadmainid qrad qdecd'.split()
B=A+'ccfjdsum ccfrvmod ccfrvsum ccfnoise dvrms ccflines driftval extsnr airmass flagged rejected l2infobits'.split()
V='object bjd a_rv err_a_rv rv err_rv dlw ccf_fwhm ccf_bis halpha berv nad1 nad2 drift spec_flag'.split()
URL='https://neid.ipac.caltech.edu/TAP/sync'
def params(ids,cols):
    if cols not in [A,B]or len(ids)>36 or not all(type(x)==int and 0<x<10**8 for x in ids):raise ValueError('selector')
    return dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY='SELECT '+','.join(cols)+' FROM neidl2 WHERE cntr IN ('+','.join(map(str,ids))+') ORDER BY cntr',MAXREC=str(len(ids)+1))
def plan():
    rows=read(CAL)
    if rows!=[{k:str(v)for k,v in r.items()}for r in desired()]:raise ValueError('schedule')
    roster=[x for x in rows if x['role']=='D']
    sealed=[x['id']for x in rows if x['role']=='R']
    idx={x['cntr']:x for x in read(DAT/'neid.csv.gz')}
    taps={x['column_name']:x for x in read(PLAN/'tap.csv')}
    if any(k not in taps for k in B)or any(taps[k]['unit']!='km/s'for k in ['ccfrvmod','ccfrvsum','ccfnoise','dvrms']):raise ValueError('schema')
    q=[];dates={}
    for star in ACTIVE:
        dates[CAR[star]]=sorted(num(x['id'])for x in roster if x['star']==star and x['inst']=='V')
        ids=sorted(int(x['id'])for x in roster if x['star']==star and x['inst']=='N')
        for i in range(0,len(ids),36):
            sel=ids[i:i+36]
            q.append(dict(key='q%02d'%len(q),star=star,url=URL,ids=sel,metadata=params(sel,A),science=params(sel,B),rows=[{k:idx[str(j)][k]for k in A}for j in sel]))
    if len(q)!=4 or sum(len(x['ids'])for x in q)!=134 or sum(map(len,dates.values()))!=692 or len(sealed)!=138:raise ValueError('allocation')
    return dict(columns=dict(metadata=A,science=B),queries=q,DR1=dict(path='rv_neon/data/carmenes_rvs.parquet',fields=V,dates=dates),protected=sealed)
def check(path,digest):
    if path.is_symlink()or dig(path)!=digest:raise ValueError('manifest')
    m=json.loads(path.read_bytes())
    for key,h in m['files'].items():
        f=Path(key)
        if f.is_symlink()or not f.resolve().is_relative_to(Path.cwd())or dig(f)!=h:raise ValueError('input '+key)
    return m
def approved(code):
    m=check(ALLOC,code);q=plan()
    if m['timing']!=CODE or m['allowed']!=q:raise ValueError('unregistered selector')
    return q
def match(q,a,fields):
    if len(a)!=len(q['ids'])or any(list(x)!=fields for x in a)or [r['cntr']for r in a]!=[str(k)for k in q['ids']]:raise ValueError('columns or identifiers')
    for x,y in zip(a,q['rows']):
        for k in A:
            if k in ['obsmjd','exptime','qrad','qdecd']:
                if not abs(num(x[k])-num(y[k]))<={'obsmjd':1.e-6,'exptime':1.e-3,'qrad':1.e-6,'qdecd':1.e-6}[k]:raise ValueError('numeric mismatch '+k)
            elif x[k].strip()!=y[k].strip():raise ValueError('label mismatch '+k)
def evidence(q,code,second):
    kind='science'if second else'metadata';root=OBS if second else PRE
    log=root/(q['key']+'.json');table=root/(q['key']+'.csv.gz')
    m=json.loads(log.read_bytes())
    if m.get('status')!=200 or m['selector']!=q[kind]or m.get('release')!=second or m['allocation']!=code or m['output']!=dig(table):raise ValueError('receipt')
    a=read(table);match(q,a,B if second else A)
    return dict(key=q['key'],digest=dig(table),n=len(a))
def tap(q,code,second=None):
    root=OBS if second else PRE
    root.mkdir(exist_ok=True);kind='science'if second else'metadata'
    f=root/(q['key']+'.csv.gz');note=root/(q['key']+'.json')
    if note.exists():return evidence(q,code,second)
    if f.exists():raise ValueError('projection collision')
    time.sleep(1.5)
    meta,b=get(URL,q[kind],90);meta.update(selector=q[kind],release=second,allocation=code)
    try:
        if meta.get('status')!=200 or b.lstrip().startswith(b'<'):raise ValueError('transport or ADQL')
        rows=list(csv.DictReader(io.StringIO(b.decode('utf-8-sig'))))
        match(q,rows,B if second else A)
        write(f,rows);meta.update(output=dig(f),n=len(rows));jwrite(note,meta)
        print(q['key'],len(rows),kind,'PASS',flush=True)
    except (ValueError,KeyError,TypeError)as err:
        jwrite(note,dict(meta,failure=str(err)[:60]));raise
def proof(q,code):return [evidence(z,code,None)for z in q['queries']]
def allowed(code,second):
    m=check(RELEASE,second);q=approved(code)
    if m['allocation']!=code or m['probe']!=proof(q,code):raise ValueError('preflight seal')
    return q
def optical(cfg,code,second):
    p=Path('..')/cfg['path'];dest=OBS/'dr1.csv.gz';note=OBS/'dr1.json'
    if note.exists():
        m=json.loads(note.read_bytes())
        if dig(dest)!=m['output']or m['release']!=second or m['allocation']!=code:raise ValueError('old DR1')
        return
    if dest.exists()or p.is_symlink()or not p.resolve().is_relative_to(Path('..').resolve()):raise ValueError('path')
    pa.set_cpu_count(1);pa.set_io_thread_count(1);rows=[]
    for label,keys in cfg['dates'].items():
        filters=[('object','=',label),('bjd','in',keys)]
        a=pq.read_table(p,columns=cfg['fields'],filters=filters,use_threads=False).to_pylist()
        if sorted(x['bjd']for x in a)!=keys or any(r['object']!=label or list(r)!=cfg['fields']for r in a):raise ValueError('DR1 selection')
        rows+=sorted(a,key=lambda r:r['bjd'])
    if len(rows)!=692:raise ValueError('DR1 count')
    write(dest,rows);jwrite(note,dict(allocation=code,release=second,utc=now(),output=dig(dest),n=len(rows),source=cfg['path']))
def main(argv):
    cmd,code=argv[:2]
    if cmd=='release':
        q=allowed(code,argv[2])
        for item in q['queries']:tap(item,code,argv[2])
        optical(q['DR1'],code,argv[2])
    elif cmd in ['verify','preflight']:
        q=approved(code);print('PASS',len(q['queries']),sum(len(r['ids'])for r in q['queries']),sum(map(len,q['DR1']['dates'].values())),len(q['protected']))
        if cmd=='preflight':
            for item in q['queries']:tap(item,code)
    else:raise ValueError('mode')
if __name__=='__main__':main(sys.argv[1:])
