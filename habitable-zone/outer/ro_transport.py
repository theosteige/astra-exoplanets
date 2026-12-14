"""Transport-only addendum for the already-registered GJ 328 time query."""
from ro_cross import *
RETRY=RO/'transport.json';NEXT=RO/'alternate'
def requests_only():
    specs=verify(TLOCK);q=specs[-1]
    for a in specs[:-1]:inspect(a,TLOCK)
    bad=json.loads((DATES/'gaps328.json').read_bytes())
    if bad['scope']!=q or bad['error']!='ValueError'or [h.get('status') for h in bad['http']]!=[200,404,404]or(DATES/'gaps328.csv.gz').exists():raise ValueError('failed receipt')
    sql='SELECT recno,Target,BJD FROM "J/A+A/677/A122/mjump" WHERE recno BETWEEN 1 AND 130 AND Target=\'GJ328\' ORDER BY recno'
    return dict(original=TLOCK,meta=q,fields=q['columns'],attempts=[dict(method='asu',url=q['sites'][0],params=q['params']),dict(method='tap',url='https://tapvizier.cds.unistra.fr/TAPVizieR/tap/sync',params=dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=sql,MAXREC=131)),dict(method='asu',url=q['sites'][0],params=q['params'])],policy='Same exact 130 IDs, Target and BJD. Up to three requests 25 seconds apart, respecting 403 and 429. Stop on unexpected table or identifier mismatch.')
def verify2(code):
    seal=once(RETRY,code);q=requests_only()
    if q!=seal['scope']:raise ValueError('request')
    print('PASS alternate',len(seal['files']),q['fields'],q['meta']['n'],flush=True)
    return q
def freeze():
    if RETRY.exists()or NEXT.exists()or(RO/'allocation.json').exists():raise ValueError('advanced')
    files={LOCK,Path('ro_transport.py'),Path('ro_cross.py'),GG/'late.json'}
    files.update(DATES.iterdir())
    for v in list(sys.modules.values()):
        p=getattr(v,'__file__',None)
        if p and Path(p).resolve().parent==Path.cwd()and Path(p).suffix=='.py':
            w=Path(p).resolve().relative_to(Path.cwd())
            if str(w)not in json.loads(LOCK.read_bytes())['files']:files.add(w)
    if any(p.is_symlink()or not p.resolve().is_relative_to(Path.cwd())for p in files):raise ValueError('paths')
    jwrite(RETRY,dict(utc=now(),scope=requests_only(),files={str(p):dig(p)for p in sorted(files)}))
    print(dig(RETRY));verify2(dig(RETRY))
def parse(spec,meta,b):
    c=meta['columns']
    if spec['method']=='asu':
        if not b.startswith(b'#'):return
        ls=[x for x in b.splitlines()if x and not x.startswith(b'#')]
        if not ls:return
        return parse_tsv(b,c)
    if b.lstrip().startswith((b'<',b'#'))or not b.strip():return
    d=csv.DictReader(io.StringIO(b.decode('utf-8-sig')))
    if not d.fieldnames or [k.lower()for k in d.fieldnames]!=[k.lower()for k in c]:raise ValueError('TAP schema')
    rows=[]
    for r in d:
        if len(r)!=3 or None in r:raise ValueError('columns')
        rows.append({key:r[k].strip()for key,k in zip(c,d.fieldnames)})
    return rows
def receipt(code):
    f=NEXT/'gaps328.csv.gz';j=NEXT/'gaps328.json';d=json.loads(j.read_bytes())
    if d['sha']!=dig(f)or d['code']!=code or d['parent']!=TLOCK or d['scope']!=plan()['projections'][-1]:raise ValueError('transport receipt')
    rows=read(f);return rows,validate(d['scope'],rows)
def fetch(code):
    if NEXT.exists()or (RO/'allocation.json').exists():raise ValueError('already tried')
    if any(dig(Path('..')/p)!=h for p,h in GUARDS.items()):raise ValueError('external')
    q=verify2(code);a=q['meta'];NEXT.mkdir()
    f=NEXT/'gaps328.csv.gz';j=NEXT/'gaps328.json';log=dict(utc=now(),code=code,parent=TLOCK,scope=a,http=[])
    try:
        for i,r in enumerate(q['attempts']):
            if i:time.sleep(25)
            meta,b=get(r['url'],r['params'],150)
            log['http'].append(meta)
            if meta.get('status')in (403,429):raise ValueError('cooldown')
            if meta.get('status')!=200:continue
            rows=parse(r,a,b)
            if rows is None:continue
            validate(a,rows);break
        else:raise ValueError('transport')
        write(f,rows);log['sha']=dig(f)
    except Exception as e:
        jwrite(j,dict(log,error=type(e).__name__));raise
    jwrite(j,log);receipt(code);print(len(rows),dig(f),flush=True)
if __name__=='__main__':
    if sys.argv[1]=='freeze':freeze()
    elif sys.argv[1]=='verify':verify2(sys.argv[2])
    elif sys.argv[1]=='fetch':fetch(sys.argv[2])
    else:raise ValueError('mode')
