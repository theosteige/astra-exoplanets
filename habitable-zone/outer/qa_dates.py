"""Gl 725 AB historical public product validation. No spectra or science fields."""
from sj_dates import *
QA=Path('joint725');TL=QA/'time_lock.json';CAL=QA/'dates'
OLD_QR='a6ee4500efd4a30ddfb9277cc589a04bcd1f0e12914b9e560b7d36853004c86c'
BANK='rv_neon/data/carmenes_rvs.parquet'
N='J18427+596N';S='J18427+596S'
def previous():
    v=read(OLD);k={}
    for h in ('Gl725A','Gl725B'):
        a=[r for r in v if h in r['source']and r['bjd']and not r['source'].startswith('prior-lock/')]
        d={r['key']:num(r['bjd'])for r in a}
        if len(a)!=len(d)or len(a)!={'Gl725A':426,'Gl725B':217}[h]or not np.all(np.isfinite(list(d.values()))):raise ValueError('IR identity')
        if any(not re.fullmatch('[0-9]{5,10}',y)for y in d):raise ValueError('id')
        k[h]=d
    if set(k['Gl725A'])&set(k['Gl725B']):raise ValueError('mixed IDs')
    return k
def q05():
    p=Path('joint1151/qr_manifest.json');prior=json.loads(p.read_bytes())['files']
    if dig(p)!=OLD_QR:raise ValueError('QR')
    for k in ('quiet/dates/q05.csv','quiet/dates/q05.json','quiet/parts.csv','quiet/historical.csv.gz','quiet/reaudit.json','quiet/discovery/q05.json'):
        if dig(Path(k))!=prior[k]:raise ValueError('old QR '+k)
    v=[r for r in read('quiet/parts.csv')if r['id']=='q05'];z=read('quiet/dates/q05.csv')
    old=json.loads(Path('quiet/discovery/q05.json').read_bytes())
    discovery=[r for r in v if r['role']=='discovery']
    sel={r['recno']for r in discovery}
    if Counter(r['role']for r in v)!={'discovery':84,'reserve':60,'exclude':20}:raise ValueError('prior groups')
    if len(z)!=164 or {(r['raw_time'],r['recno'])for r in z}!={(r['raw_time'],r['recno'])for r in v}:raise ValueError('prior dates')
    if old['n']!=84 or dig(Path('quiet/discovery/q05.csv'))!=old['extracted']:raise ValueError('old D hash')
    return v,sel
def requests_only():
    q05();k=previous();q=[]
    for name,d in k.items():
        ids=sorted(d)
        for j in range(0,len(ids),45):
            keys=ids[j:j+45];vals=','.join("'"+u+"v'"for u in keys)
            q.append(dict(id='p%02d'%len(q),name=name,keys=keys,fields=EXPECT,
                 query='SELECT '+FIELDS+BASE+'p.productID IN ('+vals+') ORDER BY p.time_bounds_lower ASC'))
    return dict(cadc=q,local=dict(path=BANK,object=[N,S],columns=['object','bjd']))
def allowed(code):
    if TL.is_symlink()or dig(TL)!=code:raise ValueError('time registration')
    info=json.loads(TL.read_bytes())
    for k,v in info['files'].items():
        p=Path(k)
        if p.is_symlink()or not p.resolve().is_relative_to(Path.cwd())or dig(p)!=v:raise ValueError('input changed '+k)
    q=requests_only()
    if info['requests']!=q:raise ValueError('selectors')
    return q
def local(code):
    item=allowed(code)['local'];p=ROOT/item['path']
    if not p.resolve().is_relative_to(ROOT.resolve())or p.is_symlink():raise ValueError('source')
    CAL.mkdir(exist_ok=True);note=CAL/'optical.json'
    if note.exists():raise FileExistsError('old date projection')
    pa.set_cpu_count(1);pa.set_io_thread_count(1)
    table=pq.read_table(p,columns=item['columns'],filters=[('object','in',item['object'])],use_threads=False)
    a=table.to_pylist();old=[num(r['bjd_proxy'])for r in read('quiet/historical.csv.gz')if r['host']=='Gl 725 A'and r['source']=='neon']
    if len(a)!=len(old) or sorted(num(r['bjd'])for r in a)!=sorted(old):raise ValueError('historical overlap')
    f=CAL/'optical.csv';write(f,a);jwrite(note,dict(seal=code,utc=now(),digest=dig(f),counts=Counter(r['object']for r in a)))
    print(len(a),'old optical identities')
def check(a,z):
    if sorted(z['keys'])!=sorted(product(t['uri'])for t in a)or any(list(t)!=EXPECT for t in a):raise ValueError('IDs and fields')
    d=previous()[z['name']]
    for t in a:
        m=.5*(num(t['mjd_start'])+num(t['mjd_end']))+2400000.5
        if t['target_name']!=z['name']or t['product_id']!=product(t['uri'])+'v'or not abs(m-d[product(t['uri'])])<.012:raise ValueError('timing')
        if not t['public_date']or t['public_date'][:10]>'2026-12-13':raise ValueError('private')
def request(code):
    q=allowed(code)['cadc'];CAL.mkdir(exist_ok=True)
    for z in q:
        f=CAL/(z['id']+'.csv.gz');note=CAL/(z['id']+'.json')
        if note.exists():
            r=json.loads(note.read_bytes())
            if r.get('digest')!=dig(f)or r.get('problem')or r['seal']!=code:raise ValueError('prior failure')
            check(read(f),z);continue
        params=dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=z['query'],MAXREC='100')
        for i in range(2):
            m,b=get(CADC,params,50)
            if m.get('status')in (200,401,403,429):break
            if not i:time.sleep(8.)
        rec=dict(meta=m,seal=code)
        try:
            if m.get('status')!=200:raise ValueError('service failure')
            a=[{k.lower():v for k,v in r.items()}for r in csv.DictReader(io.StringIO(b.decode('utf-8-sig')))]
            if not a or any(list(t)!=EXPECT for t in a):raise ValueError('fields')
            write(f,a);rec.update(digest=dig(f),n=len(a));check(a,z)
        except ValueError as exc:
            jwrite(note,dict(rec,problem=str(exc)));raise
        jwrite(note,rec);print(z['id'],z['name'],len(a),flush=True);time.sleep(1.7)
if __name__=='__main__':
    op,code=sys.argv[1:]
    if op=='--verify':
        d=allowed(code);print('PASS',len(d['cadc']),sum(len(z['keys'])for z in d['cadc']),d['local']['columns'])
    elif op=='--local':local(code)
    elif op=='--cadc':request(code)
    else:raise ValueError('mode')
