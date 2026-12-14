"""Preserve C2 failure, recover just eight dates from explicit identity/time metadata."""
from gg_check import *
import pyarrow.dataset as ds
import pyarrow.parquet as pq
AMEND=U/'repair.json';FIX=U/'repair'
def basis():
    details=json.loads((U/'c2_issue.json').read_bytes())
    if details['parent']!=CODE or details['failed']!=dig(D/'guard_C2.json'):raise ValueError('failed scope')
    q=verify(CODE)
    if details['selector']!=q[5]or details['stats']['affected']!={'K00072':4,'K00087':4}:raise ValueError('failed IDs')
    for z in q[:5]:inspect(CODE,z)
    spec=dict(table=q[5]['path'],targets=['K00072','K00087'],filter_missing='obs_start_mjd',columns='target_catname obs_start_mjd date_night file_rootname'.split(),n=8,valid_n=2888)
    return dict(parent=CODE,repeat=q[5],repair=spec,unchanged=q[6:])
def verify2(code):
    v=once(AMEND,code)
    b=basis()
    if b!=v['projection']:raise ValueError('modified')
    print('PASS repair',len(v['files']),b['repair']['n'],[q['n']for q in b['unchanged']],flush=True)
    return b
def datevalues(v):
    if v is None:return []
    text=str(v)
    tokens=re.findall(r'(?<!\d)((?:19|20)\d{2})[-_.:/]?(\d{2})[-_.:/]?(\d{2})(?!\d)',text)
    dates=[]
    for y,m,d in tokens:
        try:
            dt=datetime.date(int(y),int(m),int(d));t=dt.toordinal()-datetime.date(1858,11,17).toordinal()
            if 55000<t<62000:dates.append(t)
        except ValueError:continue
    return sorted(set(dates))
def validate(spec,rows):
    if len(rows)!=spec['n']or any(list(x)!=spec['columns']or np.isfinite(num(x['obs_start_mjd']))for x in rows):raise ValueError('problem scope')
    if any(sum(r['target_catname']==k for r in rows)!=4 for k in spec['targets']):raise ValueError('problem labels')
    masked=[]
    for x in rows:
        a,b=map(datevalues,[x['date_night'],x['file_rootname']])
        if len(a)>1 or len(b)>1 or not(a or b)or np.ptp(a+b)>1:raise ValueError('unresolved guard')
        for day in sorted(set(a+b)):
            masked.append(dict(target=x['target_catname'],file=x['file_rootname'],jd_noon=day+2400001.,exclusion=2.1))
    return masked
def prior_valid(v,q):
    if len(v)!=2888 or any(list(x)!=q['columns']or not 48499.5<num(x['obs_start_mjd'])<61999.5 for x in v):raise ValueError('timestamp')
    cnt=json.loads((U/'late.json').read_bytes())['other_HN'][0]['counts']
    if (Counter(x['target_catname']for x in v)+Counter({'K00072':4,'K00087':4}))!=Counter(cnt):raise ValueError('inventory')
def recover(b):
    v,_=local(b['repeat'])
    if len(v)!=2896 or any(list(r)!=b['repeat']['columns']for r in v):raise ValueError('C2 prior projection')
    finite=[r for r in v if np.isfinite(num(r['obs_start_mjd']))]
    prior_valid(finite,b['repeat'])
    spec=b['repair']
    p=Path('..')/spec['table']
    if p.is_symlink()or not p.resolve().is_relative_to(Path('..').resolve()):raise ValueError('scope')
    gate=ds.field('target_catname').isin(spec['targets'])&ds.field(spec['filter_missing']).is_null(nan_is_null=True)
    extra=pq.read_table(p,columns=spec['columns'],filters=gate,use_threads=False).to_pylist()
    write(FIX/'valid.csv.gz',finite)
    if len(extra)!=8:raise ValueError('filter')
    write(FIX/'eight.csv',extra);z=validate(spec,extra);write(FIX/'exclusions.csv',z)
    return z
def validate_artifacts(code,b):
    doc=json.loads((FIX/'receipt.json').read_bytes())
    if doc['repair']!=code or doc['scope']!=b:raise ValueError('provenance')
    for k,h in doc['outputs'].items():
        if dig(FIX/k)!=h:raise ValueError('changed')
    prior_valid(read(FIX/'valid.csv.gz'),b['repeat'])
    tags=validate(b['repair'],read(FIX/'eight.csv'))
    if [{k:str(v)for k,v in r.items()}for r in tags]!=read(FIX/'exclusions.csv'):raise ValueError('repaired intervals')
    return tags
def resume(code):
    if any(dig(Path('..')/p)!=h for p,h in GUARDS.items()):raise ValueError('external')
    b=verify2(code);pa.set_cpu_count(1);pa.set_io_thread_count(1)
    FIX.mkdir(exist_ok=True);p=FIX/'receipt.json'
    if not p.exists():
        if list(FIX.iterdir()):raise ValueError('previous attempt')
        try:tags=recover(b)
        except Exception as e:
            jwrite(FIX/'failure.json',dict(problem=type(e).__name__,utc=now(),seal=code));raise
        jwrite(p,dict(utc=now(),repair=code,scope=b,outputs={q.name:dig(q)for q in FIX.iterdir()if q.is_file()}))
    print('repaired',len(validate_artifacts(code,b)),flush=True)
    for a in b['unchanged']:
        m=D/(a['id']+'.json');p=D/(a['id']+'.csv.gz')
        if m.exists():inspect(CODE,a);continue
        if p.exists():raise ValueError('partial')
        log=dict(utc=now(),scope=a,seal=CODE,repair=code,attempts=[])
        try:
            if a['id']!='gaps':v,_=local(a)
            else:
                for i in range(3):
                    r,z=get(a['endpoint'],a['params'],95)
                    log['attempts'].append(r)
                    if r.get('status')in (403,429):raise ValueError('cooldown')
                    if r.get('status')==200 and z.strip().startswith(b'#'):break
                    if i<2:time.sleep(8.+8.*i)
                if r.get('status')!=200:raise ValueError('transport')
                v=parse_tsv(z,a['columns'])
            off=columns(a,v)
        except Exception as e:
            jwrite(m,dict(log,issue=type(e).__name__));raise
        write(p,v);jwrite(m,dict(log,sha=dig(p),n=len(v),offset=off))
        inspect(CODE,a);print(a['id'],len(v),off,flush=True)
def freeze():
    if AMEND.exists()or FIX.exists()or (D/'gaps.json').exists()or (D/'guard_D.json').exists():raise ValueError('previous attempt')
    b=basis()
    files={Path('GG_FIX.md'),Path('gg_check.py'),Path('gg_repair.py'),LOCK,U/'c2_issue.json',*D.glob('*.json'),*D.glob('*.csv.gz')}
    if len(files)!=16:raise ValueError('dependency count')
    jwrite(AMEND,dict(utc=now(),projection=b,scope='Eight missing C2 calendar labels only. Remaining two timing projections identical to original. No measurements.',files={str(f):dig(f)for f in sorted(files)}))
    verify2(dig(AMEND));print(dig(AMEND))
if __name__=='__main__':
    if sys.argv[1]=='lock':freeze()
    elif sys.argv[1]=='verify':verify2(sys.argv[2])
    elif sys.argv[1]=='resume':resume(sys.argv[2])
    else:raise ValueError('scope')
