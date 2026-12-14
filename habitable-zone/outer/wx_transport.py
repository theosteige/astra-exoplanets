"""Fail-closed selector preflight and exact-projection reader for a prospective public test."""
from wx_predict import *
from uv_time import BASE,PATH
from uv_roster import parse
from collections import OrderedDict
FZ=W/'forecast.json';API=W/'receipt';TIMING='recno,Star,BJD';OBSERVATION=TIMING+',RV,e_RV'
RANGES=[(CAL,1,119),(CAL,123,125),(CAL,129,167),(WOLF,788,872),(WOLF,876,893)]
def keyset():
    D,R=discoverable();subset={(z['id'],int(z['recno'])):z for z in R if z['id']in (CAL,WOLF)}
    if len(subset)!=264:raise ValueError('role count')
    ranges={(k,i)for k,l,r in RANGES for i in range(l,r+1)}
    if set(subset)!=ranges:raise ValueError('range mismatch')
    if any(x['night']==r['night']or abs(x['bjd']-r['bjd'])<=.6 for r in subset.values()for x in D if x['id']==r['id']):raise ValueError('date reuse')
    return subset
def requests_plan():
    a=keyset();out=[]
    for k,l,r in RANGES:
        z=a[k,l];label=z['Star'];tag=k+'_'+str(l)+'_'+str(r)
        item=dict(id=k,tag=tag,first=l,last=r,star=label,expected=r-l+1)
        for role,fields in [('preflight',TIMING),('science',OBSERVATION)]:
            params={'-source':PATH,'-out':fields,'-out.max':str(r-l+2),'Star':label,'recno':str(l)+'..'+str(r)}
            item[role]=requests.Request('GET',BASE,params=params).prepare().url
        out.append(item)
    return out
def check(code):
    if dig(FZ)!=code:raise ValueError('forecast')
    seal=raw(FZ)
    if seal['parent']!=DISC or seal['requests']!=requests_plan():raise ValueError('requests')
    for n,h in seal['files'].items():
        p=Path(n)
        if not p.resolve().is_relative_to(Path.cwd())or dig(p)!=h:raise ValueError('dependency '+n)
    return seal
def verify(rows,z,items,role):
    k=z['id'];keys=[int(r['recno'])for r in rows]
    if sorted(keys)!=list(range(z['first'],z['last']+1)):raise ValueError('identity')
    fields=TIMING if role=='preflight'else OBSERVATION
    for r in rows:
        entry=items[k,int(r['recno'])]
        if list(r)!=fields.split(',')or r['Star']!=entry['Star']or r['Star']!=z['star']or abs(num(r['BJD'])-entry['bjd'])>1.e-7 or not np.isfinite(num(r['BJD'])):raise ValueError('identity')
    return sorted(rows,key=lambda x:int(x['recno']))
def receipt(role,z):
    p=API/role;f=p/(z['tag']+'.csv');return p,f,f.with_suffix('.json')
def replay(code,role):
    seal=check(code);items=keyset();pool=[]
    for z in seal['requests']:
        _,f,r=receipt(role,z)
        h=raw(r)
        if h['lock']!=code or h['url']!=z[role]or h['output']!=dig(f)or h['role']!=role:raise ValueError('integrity')
        data=verify(read(f),z,items,role)
        pool.extend(dict(id=z['id'],**v)for v in data)
    return pool
def release(code,role,passcode=None):
    if role not in ('preflight','science'):raise ValueError('role')
    seal=check(code);items=keyset()
    if role=='science':
        p=API/'clearance.json'
        if not passcode or dig(p)!=passcode:raise ValueError('preflight clearance')
        h=raw(p);seen=replay(code,'preflight')
        if h['forecast']!=code or len(seen)!=264 or h['projected']!=sha(json.dumps(seen,sort_keys=True).encode()):raise ValueError('selector drift')
    for z in seal['requests']:
        folder,dest,rec=receipt(role,z);folder.mkdir(exist_ok=True,parents=True)
        if dest.exists()or rec.exists():
            if dest.exists()and rec.exists()and dig(dest)==raw(rec)['output']:continue
            raise FileExistsError('partial')
        for i in range(3):
            err=folder/(z['tag']+'_failed_'+str(i)+'.json')
            if err.exists():continue
            info,b=get(z[role],None,100)
            if info['url']!=z[role]:raise ValueError('transport')
            info.update(utc_end=now(),lock=code,role=role,clearance=passcode,attempt=i)
            fields=TIMING if role=='preflight'else OBSERVATION
            try:
                if info.get('status')!=200:raise ValueError('request')
                lines=b.decode('utf8',errors='replace').splitlines()
                if [q.split('\t')[1]for q in lines if q.startswith('#Column\t')]!=fields.split(','):raise ValueError('schema')
                rows=verify(parse(b,fields.split(','),z['expected']),z,items,role)
            except Exception as exc:
                why=str(exc)if isinstance(exc,ValueError)and str(exc)in ('count','identity','schema','request')else type(exc).__name__
                info.update(failure=why);jwrite(err,info);print(role,z['tag'],i,info.get('status'),why,flush=True)
                if info.get('status')in (403,429)or why in ('identity','count') or (role=='science'and info.get('status')==200 and any(x.startswith('#Column')for x in lines)):raise RuntimeError('stop on scope or service restriction')
                if i<2:time.sleep(6.*(i+1))
                continue
            write(dest,rows);jwrite(rec,dict(info,output=dig(dest),n=len(rows)))
            print(role,z['tag'],len(rows),dig(dest),flush=True);break
        if not rec.exists():raise RuntimeError('bounded retries exhausted')
        time.sleep(2.)
    all0=replay(code,role)
    if role=='preflight':
        p=API/'clearance.json'
        if p.exists():raise FileExistsError
        jwrite(p,dict(forecast=code,projected=sha(json.dumps(all0,sort_keys=True).encode()),utc=now(),n=len(all0),
            files={str(p):dig(p)for p in sorted((API/'preflight').glob('*'))if p.is_file()}))
        print('clearance',dig(p),len(all0))
    print('verified',role,len(all0))
if __name__=='__main__':
    import sys
    release(*sys.argv[1:])
