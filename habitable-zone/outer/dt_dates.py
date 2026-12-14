"""Exact ID/date projection on two CFHT fields and two prior optical ledgers."""
from jr_dates import GUARDS,local,CADC,FIELDS,BASE,EXPECT,product
from nv_base import *
import pyarrow as pa,sys
ROOT=Path('..');U=Path('pairir');LOCK=U/'time_lock.json';OUT=U/'epochs'
def proposals():
    keys=[('Gl445','358615829','1129149723913123456',597),('TOI2120','389900760','513299860904522752',327)]
    req=[]
    for star,tic,sid,n in keys:
        q='SELECT '+FIELDS+BASE+"o.target_name = '"+star+"' ORDER BY p.time_bounds_lower ASC"
        req.append(dict(id=star,tic=tic,gaia=sid,n=n,url=CADC,columns=EXPECT,parameters=dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=q,MAXREC=str(n+1))))
    for k,path,cols,field,label,n in [('carm','rv_neon/data/carmenes_rvs.parquet','object bjd','object','J11476+786',66),('cls','legacy/data/rv/cls6.parquet','CPS Inst ObID BJD recno','CPS','gl445',64)]:
        req.append(dict(id=k,path=path,n=n,columns=cols.split(),filters={field:[label]}))
    return dict(projects=GUARDS,projections=req)
def verify(code):
    if LOCK.is_symlink()or dig(LOCK)!=code:raise ValueError('seal')
    data=json.loads(LOCK.read_bytes());claim=proposals()
    if data['selectors']!=claim:raise ValueError('selection drift')
    for name,s in data['files'].items():
        p=Path(name)
        if p.is_symlink()or not p.resolve().is_relative_to(Path.cwd())or dig(p)!=s:raise ValueError('changed file '+name)
    p=claim['projections']
    if len(p)!=4 or sum(z['n']for z in p)!=1054:raise ValueError('counts')
    print('PASS',len(data['files']),len(p),[z['n']for z in p],flush=True)
    return p
def remote(t):
    d,b=get(t['url'],t['parameters'],100)
    if d.get('status')!=200:raise RuntimeError('status '+str(d.get('status',d.get('error'))))
    ls=csv.DictReader(io.StringIO(b.decode('utf-8-sig')))
    if [v.lower()for v in ls.fieldnames]!=t['columns']:raise ValueError('CADC columns')
    rows=[{k.lower():x for k,x in r.items()}for r in ls]
    return rows,d
def check(t,v):
    if len(v)!=t['n']or any(list(z)!=t['columns']for z in v):raise ValueError('shape '+str(len(v)))
    if 'url'in t:
        if len({z['uri']for z in v})!=len(v)or len({z['obs_id']for z in v})!=len(v):raise ValueError('duplicate ID')
        a,=[s for s in read(U/'named.csv.gz')if s['target_name']==t['id']]
        for r in v:
            if r['target_name']!=t['id']or product(r['uri'])+'v'!=r['product_id']or not r['public_date']or r['public_date'][:10]>'2026-12-13':raise ValueError('catalog')
            if not 57500<=num(r['mjd_start'])<=num(r['mjd_end'])<=num(r['mjd_start'])+.25:raise ValueError('date')
            if any(not num(a[k+'min'])-1.e-6<num(r[j])<num(a[k+'max'])+1.e-6 for k,j in [('c1','ra'),('c2','dec')]):raise ValueError('position')
    elif any(r[k]not in labels for k,labels in t['filters'].items()for r in v):raise ValueError('identity')
def run(code):
    allowed=verify(code)
    if not H or any(dig(ROOT/k)!=s for k,s in GUARDS.items()):raise ValueError('prior experiment')
    pa.set_cpu_count(1);pa.set_io_thread_count(1)
    OUT.mkdir(exist_ok=True)
    for t in allowed:
        k=t['id'];f=OUT/(k+'.csv.gz');meta=OUT/(k+'.json');e=OUT/(k+'_error.json')
        if e.exists():raise ValueError('prior problem')
        if meta.exists():
            old=json.loads(meta.read_bytes())
            if old['lock']!=code or old['output']!=dig(f):raise ValueError('receipt')
            check(t,read(f));continue
        if f.exists():raise ValueError('orphan')
        try:
            rows,d=remote(t)if 'url'in t else local(t)
            check(t,rows)
        except Exception as exc:
            msg=str(exc)[:100]if isinstance(exc,(ValueError,RuntimeError))else type(exc).__name__
            jwrite(e,dict(utc=now(),lock=code,problem=msg));raise
        write(f,rows);jwrite(meta,dict(d,lock=code,utc=now(),output=dig(f),n=len(rows)))
        print('dates',k,len(rows),flush=True)
        if 'url'in t:time.sleep(2.)
if __name__=='__main__':
    if sys.argv[1]=='verify':verify(sys.argv[2])
    elif sys.argv[1]=='dates':run(sys.argv[2])
    else:raise ValueError('unknown')
