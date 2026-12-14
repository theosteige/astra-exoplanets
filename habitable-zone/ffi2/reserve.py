"""Single per-source reserve evaluation. Require a previously recorded forecast."""
from seal_forecast import *
from acquisition import guard,session
from cutout import decode
import time,requests
def request(g,r,plan,spec,digest,commit):
    s=spec['sec'];p=V/f'{g}_{s}.npz';m=p.with_suffix('.json')
    assert spec in plan['tests'] and spec['url']==endpoint(r,s)
    if p.exists():
        record=read(m)
        assert sha(p)==record['sha256']and record['commit']==commit and record['forecast']==digest and record['sec']==s
        return record
    guard();stamp=utc();assert stamp>plan['utc']
    errors=[]
    for attempt in range(3):
        try:
            resp=session().get(spec['url'],timeout=(12,165));resp.raise_for_status()
            data,q=decode(resp.content,r,s,spec['cam'],spec['ccd'])
            b=io.BytesIO();np.savez_compressed(b,**data);b=b.getvalue()
            report=dict(**q,sha256=hashed(b),forecast=digest,commit=commit,g=g,sec=s,role='R',requested=stamp,received=utc(),errors=errors,url=spec['url'])
            atomic(m,encode(report));atomic(p,b)
            print('R received',s,q['n'],q['science_sha256'],flush=True)
            return report
        except (requests.RequestException,ValueError,RuntimeError,OSError)as e:
            errors.append(dict(utc=utc(),error=repr(e)[:255]))
            if attempt<2:time.sleep(2**attempt)
    record=dict(forecast=digest,commit=commit,g=g,sec=s,role='R',requested=stamp,errors=errors,failed=True,url=spec['url'])
    atomic(m,encode(record))
    print('R unavailable',s,errors[-1],flush=True)
    return record
def aliases(raw,clock):
    if not raw:return []
    p=clock['period'];ep=clock['epoch'];d=clock['dur']
    tests=[]
    for k in range(2,21):
        if p/k<8*d/24:continue
        extra,rows=measure(raw,ep,p/k,d,.10,1,exclude=k)
        if extra['n']:tests.append(dict(factor=k,period=p/k,**extra))
    sec,rows=measure(raw,ep+p/2,p,d,.10,1)
    return dict(additional=tests,half=sec)
def score(record,arrays):
    raw=[];phot={};complete=True
    for item in record['tests']:
        s=item['sec']
        if s not in arrays:complete=False;continue
        v,a=aperture(arrays[s],record['gaussian_norm'])
        phot[s]=a
        if v:raw.append((s,*v))
    result=test_series(raw,record['clock'],record['opposite'])
    result.update(aliases=aliases(raw,record['clock']),photometry=phot,complete=complete)
    if not complete:result['passed']=False
    return result
def brief(test,label):
    print('OUTCOME',label,'passed',test['passed'],'archive complete',test['complete'],flush=True)
    for key in ['point','integrated','opposite']:
        q=test.get(key,{})
        print(key,{k:q.get(k)for k in ['n','nsec','z','adjusted','adjdrop','adjsec','phase_p','phase_count','passed']},flush=True)
        print('sector score or contribution',q.get('sector',q.get('sectors')),flush=True)
def execute(g,commit):
    if not __debug__:raise RuntimeError('Run without -O')
    forecast=H/f'{g}.json'
    assert not(V/f'{g}_result.json').exists()and not(V/f'{g}_attempt.json').exists()
    v,r=verify_record(g,commit)
    digest=sha(forecast)
    V.mkdir(exist_ok=True)
    with (V/f'{g}_attempt.json').open('xb')as fp:
        fp.write(encode(dict(utc=utc(),source_id=g,commit=commit,digest=digest,remote_verified=True,launched=True)))
    # Request all assigned visits before evaluating any transit.
    meta={x['sec']:request(g,r,v,x,digest,commit)for x in v['tests']}
    arrays={}
    for s,q in meta.items():
        if q.get('failed'):continue
        source=V/f'{g}_{s}.npz'
        assert q['sha256']==sha(source) and q['forecast']==digest and q['role']=='R'
        with np.load(source)as data:arrays[s]={name:data[name]for name in data.files}
    answer=score(v,arrays)
    result=dict(source_id=g,tic=v['tic'],utc=utc(),forecast=digest,commit=commit,visits=meta,stats=answer)
    with (V/f'{g}_result.json').open('xb')as fp:fp.write(encode(result))
    brief(answer,v['tic'])
if __name__=='__main__':
    if len(sys.argv)!=3:raise SystemExit('Supply Gaia DR3 ID and the parent-acknowledged remote commit')
    execute(int(sys.argv[1]),sys.argv[2])
