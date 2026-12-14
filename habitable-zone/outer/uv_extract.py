"""Exact historical D records only. Nothing in this program queries an external archive."""
from uv_masks import *
SCIENCE=['u00','u02','u03']
REG=UV/'allocation.json'
DPROJ={
 'rvbank2':'recno Target BJD DRVmlcnzp e_DRVmlcnzp RVdrsnzp e_RVdrsnzp DRVmlc e_DRVmlc CRX dLW Halpha NaD1 NaD2 Flag FWHMDRS Contrast BIS SNRDRS BERV NZPmlc NZPdrs ExpTime RHKp e_RHKp',
 'cls6':'recno CPS Inst ObID BJD RVel e_RVel SVal'}
DROW={'rvbank2':(81,252615,'rvbank2/table4'),'cls6':(106,104720,'cls6')}
DRY={'rvbank2':'recno Target BJD','cls6':'recno CPS Inst ObID BJD'}
SCENARIO=('GJ 433','GJ 357','GJ 821')
def discoverable():
    c,b,a,h,u,z=all_data()
    candidates=[x for x in c if x['id']in SCIENCE and x['use']==1]
    reserves=[x for x in u if x['id']in SCIENCE and x['reserve']==1]
    if any(len(rows)!=n for rows,n in [(c,588),(u,486),(candidates,187),(reserves,318)]):raise ValueError('roster count')
    if [sum(x['id']==k for x in candidates)for k in SCIENCE]!=[81,58,48]:raise ValueError('D')
    if [sum(x['id']==k for x in reserves)for k in SCIENCE]!=[161,54,103]:raise ValueError('R')
    if [x['target_name']for x in chosen()if x['id']in SCIENCE]!=list(SCENARIO):raise ValueError('hosts')
    for x in candidates+reserves:
        for y in b:
            if y['id']==x['id']and (abs(y['when']-x['bjd'])<=.60 or y['night']==x['night']):raise ValueError('prior date')
    for x in candidates:
        if x['bank']=='rvbank2'and (not x['legacy']or num(x['dt_s'])>100.):raise ValueError('historical match')
        if any(x['id']==y['id']and (abs(x['bjd']-y['bjd'])<=.60 or x['night']==y['night'])for y in reserves):raise ValueError('same night')
    def code(v):return [(x['id'],x.get('bank','UVES'),int(x['recno']),num(x['bjd']))for x in v]
    if code(candidates)!=code([x for x in read(UV/'legacy_mask.csv.gz')if x['id']in SCIENCE and x['use']=='1']):raise ValueError('D changed')
    if code(reserves)!=code([x for x in read(UV/'uv_mask.csv.gz')if x['id']in SCIENCE and x['reserve']=='1']):raise ValueError('R changed')
    return candidates,reserves
def allow_D(code):
    if not REG.exists()or dig(REG)!=code:raise ValueError('data allocation')
    s=raw(REG)
    if s['projections']!=DPROJ or s['selection']!=SCIENCE or s['time']!=CODE:raise ValueError('selector')
    for k,h in s['files'].items():
        p=Path(k)
        if not p.resolve().is_relative_to(Path.cwd())or dig(p)!=h:raise ValueError('dependency '+k)
    c,r=discoverable()
    if s['D_keys']!={k:sorted(int(q['recno'])for q in c if q['bank']==k)for k in DROW}:raise ValueError('row list')
    if s['closed_UVES']!=sorted(int(q['recno'])for q in r):raise ValueError('reserve')
    return c
def validate(q,x):
    if int(q['recno'])!=int(x['recno'])or q.get('Target',q.get('CPS'))!=x['target']or abs(jd(q['BJD'])-num(x['bjd']))>1.e-7:raise ValueError('metadata mismatch')
    if x['bank']=='cls6'and (q['Inst']!=x['inst']or q['ObID']!=x['legacy']):raise ValueError('instrument mismatch')
def retrieve(code):
    c=allow_D(code);pa.set_cpu_count(1);pa.set_io_thread_count(1)
    if not H or (UV/'D.json').exists()or any((UV/('D_'+k+'.csv.gz')).exists()for k in DROW):raise FileExistsError
    stats=[]
    for key,(size,n,source)in DROW.items():
        path=H/'data/rv'/(source+'.parquet')
        if pq.ParquetFile(path).metadata.num_rows!=n:raise ValueError('table size')
        sel={int(x['recno']):x for x in c if x['bank']==key}
        if len(sel)!=size:raise ValueError('row count')
        result=[]
        for fields in [DRY[key],DPROJ[key]]:
            t=pq.read_table(path,columns=fields.split(),filters=[('recno','in',sorted(sel))],use_threads=False)
            if len(t)!=size or set(t['recno'].to_pylist())!=set(sel)or 'RV'in t.column_names:raise ValueError('projection')
            for q in sorted(t.to_pylist(),key=lambda r:int(r['recno'])):
                x=sel[int(q['recno'])];validate(q,x)
                if fields==DPROJ[key]:result.append(dict(id=x['id'],**q))
        f=UV/('D_'+key+'.csv.gz');write(f,result)
        stats.append(dict(bank=key,count=len(result),fields=DPROJ[key],output=dig(f),utc=now()))
        print(key,size,dig(f),flush=True)
    jwrite(UV/'D.json',dict(lock=code,files=stats,utc=now()))
def audit_D(code):
    c=allow_D(code);s=raw(UV/'D.json');out={}
    if s['lock']!=code or [k['bank']for k in s['files']]!=list(DROW):raise ValueError('integrity')
    for r in s['files']:
        k=r['bank'];f=UV/('D_'+k+'.csv.gz')
        if dig(f)!=r['output']or r['fields']!=DPROJ[k]:raise ValueError('projection changed')
        x=read(f);a={int(q['recno']):q for q in c if q['bank']==k}
        if len(a)!=len(x)or set(a)!={int(q['recno'])for q in x}:raise ValueError('roster mismatch')
        for v in x:
            y=a[int(v['recno'])]
            if v['id']!=y['id']:raise ValueError('host')
            validate(v,y)
        out[k]=x
    return out
if __name__=='__main__':
    import sys
    retrieve(sys.argv[1])
