"""Recover only failed exact time projections, after positive identifier-only evidence."""
from uv_time import *
from uv_join import CODE
from uv_index import LOCK,allow_index
import sys
IDX='c3c5a121da6ff12320a8055fa83bdc8eca567ddab41de2bc20ca8b0236dfd49e'
ADD=UV/'transport_lock.json'
def wanted():
    allow_index(IDX)
    d=raw(UV/'label_receipt.json');q=UV/'label_index.csv'
    if d['digest']!=IDX or d['output']!=dig(q)or d['records']!=1695:raise ValueError('names')
    lookup={v['token']:int(v['n'])for v in read(q)}
    if len(lookup)!=39 or sum(lookup.values())!=1695:raise ValueError('index')
    rows=allow(CODE)['requests'];out=[]
    for r in rows:
        n=lookup[r['params']['Star']];k=r['id'];f=UET/(k+'.csv')
        if k in ('u00','u03'):
            if (k,n)not in [('u00',167),('u03',106)]:raise ValueError('label')
            out.append(dict(request=r,expected=n))
        else:
            h=raw(UET/(k+('_retry'if k=='u01'else'')+'.json'))
            if h['rows']!=n or h['sha_output']!=dig(f)or h['lock']!=CODE:raise ValueError(k)
    return out
def allow2(code):
    if dig(ADD)!=code:raise ValueError('addendum hash')
    a=raw(ADD)
    for k,h in a['files'].items():
        p=Path(k)
        if not p.resolve().is_relative_to(Path.cwd())or dig(p)!=h:raise ValueError(k)
    if a['requests']!=wanted():raise ValueError('requests changed')
    return a['requests']
def seal():
    if ADD.exists():raise FileExistsError
    deps=set(Path(k)for k in raw(LOCK)['files'])
    deps.update([LOCK,UV/'label_receipt.json',UV/'label_index.csv',Path('uv_finish_dates.py')]);deps.update(UET.glob('*'))
    jwrite(ADD,dict(utc=now(),time=CODE,names=IDX,requests=wanted(),files={str(f):dig(f)for f in sorted(deps)},role='Only the same two timestamp projections. No altered URL, label, column, source, product or measurement. The Star-only inventory reports 39 unique labels despite the description of 35, including 167 GL433 and 106 HIP104432. Retry a missing projection at most twice with timeout and backoff, stop on rate limit or unexpected column or identifier.'))
    print(dig(ADD),len(deps),len(allow2(dig(ADD))))
def run(code):
    for u in allow2(code):
        z=u['request'];k=z['id'];dest=UET/(k+'.csv');first=raw(UET/(k+'.json'))
        for i in range(2):
            r=UET/(k+'_repeat'+str(i)+'.json')
            if dest.exists()or r.exists():raise FileExistsError
            info,b=get(BASE,z['params'],100)
            if info['url']!=first['url']:raise ValueError('URL mismatch')
            info.update(lock=CODE,addendum=code,id=k,header=[s[:170]for s in b.decode(errors='replace').splitlines()if s.startswith(('#Column','#ERROR','#INFO','#Warning','#!'))])
            try:
                if info.get('status')!=200:raise ValueError('request')
                a=uvdates(z,b)
                if len(a)!=u['expected']:raise ValueError('count')
                write(dest,a);info.update(rows=len(a),sha_output=dig(dest))
            except Exception as e:
                info.update(failure=str(e)if type(e)is ValueError and len(str(e))<=25 else type(e).__name__)
            jwrite(r,info)
            print(k,i,info.get('status'),info.get('rows'),info.get('failure'),info['header'][-1:],flush=True)
            if info.get('status')==429 or info.get('failure')=='unapproved label' or any('RV' in s for s in info['header']if s.startswith('#Column')):return
            if info.get('rows'):break
            if i==0:time.sleep(6.)
        time.sleep(2.)
if __name__=='__main__':
    if sys.argv[1]=='seal':seal()
    else:run(sys.argv[1])
