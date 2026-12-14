"""Release exactly the prechecked 57,056 ground rows, nothing from other surveys."""
from tr_schedule import *
DLOCK=R/'allocation.json'
D_KEYS=(8,10,11,17,19,20,28,29,36)
ALL_FIELDS=ALLOWED+['alc','dlc','FWHM','dlcc']
def roles():
    candidate=[int(t['number'])for t in read(R/'schedule.csv')if num(t['full1'])>=.19]
    if tuple(candidate)!=D_KEYS:raise ValueError('target list')
    data=[dict(c,params=dict(c['params'],**{'-out':','.join(ALL_FIELDS)}))for c in preflight(TIME_SHA)if c['number']in D_KEYS]
    fields=json.loads((GROUND/'fields_times.json').read_bytes())['fields']
    if [r['field']for r in fields]!=ALL_FIELDS:raise ValueError('published schema')
    rows=[];total=0;nights=0
    for q,t,rec in source_times():
        i=int(q['number']);dis=i in D_KEYS
        nnight=len(set(np.floor(t)));total+=dis*len(rec);nights+=dis*nnight
        rows.append(dict(number=i,name=q['name'],role='D'if dis else 'closed',n=len(t),nights=nnight,
                  index_sha256=sha(('\n'.join(sorted(map(str,rec)))+'\n').encode()),
                  timing_file=dig(R/'timing'/('%02d.csv.gz'%i))))
    if (total,nights)!=(57056,100):raise ValueError('scope counts')
    return data,rows
def authorized(code):
    if DLOCK.is_symlink()or dig(DLOCK)!=code:raise ValueError('ground release')
    z=json.loads(DLOCK.read_bytes());base=Path.cwd()
    for name,expect in z['files'].items():
        p=Path(name)
        if p.is_symlink()or not p.resolve().is_relative_to(base)or expect!=dig(p):raise ValueError('changed '+name)
    queries,targets=roles()
    if z['queries']!=queries or z['targets']!=targets or z['time']!=TIME_SHA:raise ValueError('roles')
    return queries
def check_rows(number,rows):
    if number not in D_KEYS:raise ValueError('closed')
    old=read(R/'timing'/('%02d.csv.gz'%number));expected={x['recno']:x for x in old}
    if len(expected)!=len(rows)or set(expected)!={x['recno']for x in rows}:raise ValueError('index')
    for q in rows:
        if list(q)!=ALL_FIELDS or any(q[k]!=expected[q['recno']][k]for k in ALLOWED):raise ValueError('identity')
        for k in ALL_FIELDS[4:]:
            if q[k].strip()and not np.isfinite(num(q[k])):raise ValueError('unsupported value')
def projected(i,b):
    x=[s for s in b.decode('utf-8').splitlines()if s.strip()and not s.startswith('#')]
    if len(x)<3 or x[0].split('\t')!=ALL_FIELDS:raise ValueError('column order')
    q=next(j for j,s in enumerate(x)if re.fullmatch(r'[\s-]+',s))
    out=[]
    for line in x[q+1:]:
        v=[s.strip()for s in line.split('\t')]
        if len(v)!=8 or v[1]!=str(i):raise ValueError('off roster')
        out.append(dict(zip(ALL_FIELDS,v)))
    check_rows(i,out);return out
def retrieve(code):
    queries=authorized(code);dest=R/'D';dest.mkdir(exist_ok=True)
    with requests.Session()as con:
        for c in queries:
            i=c['number'];f=dest/('%02d.csv.gz'%i);s=dest/('%02d.json'%i)
            if s.exists():
                old=json.loads(s.read_bytes())
                if old['seal']!=code or old['selector']!=c or dig(f)!=old.get('output'):raise ValueError('partial or damaged request')
                continue
            if f.exists():raise FileExistsError('partial')
            j=dict(utc=now(),selector=c,seal=code,failed=[])
            for attempt in (1,2):
                try:r=con.get(c['url'],params=c['params'],headers={'User-Agent':'CoolHostArchiveStudy/1.0'},timeout=(28,100),allow_redirects=False)
                except requests.RequestException as e:
                    j['failed'].append(dict(utc=now(),error=type(e).__name__))
                    if attempt==1:time.sleep(4.)
                    continue
                j.update(status=r.status_code,sha256=sha(r.content),nbytes=len(r.content),url=r.url)
                if r.status_code==200:
                    try:
                        out=projected(i,r.content);write(f,out);j.update(output=dig(f),n=len(out))
                    except (UnicodeError,ValueError,StopIteration,KeyError)as err:j['error']=type(err).__name__
                break
            jwrite(s,j)
            print(i,j.get('status'),j.get('n'),j.get('error',''),flush=True)
            if 'output'not in j:break
            time.sleep(1.5)
def verified(code):
    for c in authorized(code):
        i=c['number'];f=R/'D'/('%02d.csv.gz'%i);s=R/'D'/('%02d.json'%i)
        m=json.loads(s.read_bytes());a=read(f)
        if m['seal']!=code or m['selector']!=c or dig(f)!=m.get('output')or len(a)!=m['n']:raise ValueError('data digest')
        check_rows(i,a)
        yield i,sorted(a,key=lambda z:(float(z['Time']),int(z['recno'])))
if __name__=='__main__':
    if len(sys.argv)==3 and sys.argv[1]=='--discovery':retrieve(sys.argv[2])
    elif len(sys.argv)==2:print('Verified discovery requests',len(authorized(sys.argv[1])))
    else:raise SystemExit('Pass a registered SHA-256 to check the selectors.')
