"""One prospective test of the later sectors for all 26 forecasts.

Reuse frozen Frontier measurements, scores and decisions. Only the
cohort, cache location, pacing, and disk floor change. The test needs
the independently recorded digest of lock.json.
"""
from far_bench import HERE,TOP,FIELDS,sample,fd,read,geometry,prev
from far_search import LOCK as EARLY
from frontier_scenes import write,hashf,utc,save,digest
from frontier_score import test
from unittest.mock import patch
from concurrent.futures import ThreadPoolExecutor
from threading import Lock
from pathlib import Path
import ast,io,json,sys,time,shutil
import numpy as np
import pandas as pd
LOCK=HERE/'lock.json'
RESULT=HERE/'result'
CACHE=fd.W.parent/'test'
registered=read
trial_path=sample
decisions=prev.decisions
mutex=Lock()
pause=0.

def dependencies():
    """Bind imported project files recursively."""
    root=TOP/'src'
    stack=list(root.glob('far_*.py'))
    done=set()
    while stack:
        f=stack.pop()
        if f in done:continue
        done.add(f)
        for a in ast.walk(ast.parse(f.read_text())):
            keys=([m.name for m in a.names] if isinstance(a,ast.Import) else
                  [a.module] if isinstance(a,ast.ImportFrom)and a.module else [])
            for k in keys:
                p=root/(k.split('.')[0]+'.py')
                if p.is_file() and p not in done:stack.append(p)
    return done

def bindings():
    files={p for p in fd.D.rglob('*')if p.is_file() and p not in
            (LOCK,LOCK.with_suffix('.sha256')) and not p.is_relative_to(RESULT)}
    files.update(dependencies())
    for r in read(HERE/'priority.json'):
        for k,h in r['sources'].items():
            p=TOP/k
            assert fd.sha(p)==h
            files.add(p)
    files.add(prev.HERE/'control_scores.json')
    for k in read(fd.LOCK)['inputs']:files.add(TOP/k)
    assert all(p.resolve().is_relative_to(TOP) and not p.is_symlink() and p.name!='.DS_Store'for p in files)
    return {str(f.relative_to(TOP)):fd.sha(f)for f in sorted(files)}


def validate():
    assert fd.sha(fd.LOCK)==EARLY
    jobs=geometry()
    assert jobs==read(HERE/'access.json')
    train=read(HERE/'discovery.json')
    st,ear=fd.authorize(EARLY)
    tics={r['tic']for r in jobs}
    assert len(tics)==21 and len(jobs)==276
    assert len(train)==549 and {(x['tic'],x['sector'])for x in train}=={(t,s)for t in tics for s in ear[t]}
    for x in train:
        h=x['meta']
        assert (h['assignment'],h['tic'],h['sector'])==(EARLY,x['tic'],x['sector'])
        assert len(x['npz'])==64
    inst=read(HERE/'instrument.json')
    assert len(inst)==len(jobs)
    for r in jobs:
        assert r['sector']>max(ear[r['tic']]) and r['role']=='reserve'
        assert f"{r['tic']}/{r['sector']}" in inst
    tab=pd.read_csv(HERE/'forecast.csv.gz',dtype={'source_id':str})
    assert tab.tic.nunique()==21 and set(tab.tic)==tics and list(tab.index_)==list(range(1,27))
    assert tab.loc[tab.sign==1,'tic'].size==12
    assert set(tab.loc[tab.sign==1,'tic'])=={r['tic']for r in read(HERE/'priority.json')}
    assert len(read(HERE/'controls.json'))==6
    assert len(pd.read_csv(HERE/'cycles.csv'))==173
    for r in tab.itertuples():
        assert r.source_id==str(st[r.tic].source_id)==read(FIELDS/f'{r.tic}.json')['source_id']
        assert fd.sha(FIELDS/f'{r.tic}.csv.gz')==read(FIELDS/f'{r.tic}.json')['sha256']
        d=pd.read_csv(sample(r.index_)).to_numpy()
        assert d.shape==(2048,5)and np.isfinite(d).all() and r.sign in [-1,1]
        assert (np.sign(d[:,4])==r.sign).all()
        assert np.abs(np.median(d[:,1])-r.p_p)<.0005
    return jobs


def seal():
    assert not LOCK.exists()and not RESULT.exists() and not CACHE.exists()
    jobs=validate()
    for h in read(HERE/'discovery.json'):assert fd.sha(fd.key(h['tic'],h['sector']))==h['npz']
    files=bindings()
    x=dict(utc=utc(),scope='Only access.json after external verification. No clock changes.',
      tic_count=21,clocks=26,reserved=len(jobs),early=EARLY,inputs=files)
    fd.put(LOCK,fd.fixed(x))
    h=fd.sha(LOCK)
    fd.put(LOCK.with_suffix('.sha256'),(h+'  lock.json\n').encode())
    print(h,len(files),len(verify(h)))

def verify(proof):
    assert proof==fd.sha(LOCK)==LOCK.with_suffix('.sha256').read_text().split()[0]
    c=read(LOCK)
    assert c['early']==EARLY
    for p,h in c['inputs'].items():assert fd.sha(TOP/p)==h,p
    jobs=validate()
    assert len(jobs)==c['reserved']
    return jobs

def cache(r):
    return CACHE/str(r['tic'])/str(r['sector'])

def reduce(r,buf,m):
    return prev.reduce(r,buf,m)

def download(r):
    global pause
    with mutex:
        hold=pause-time.monotonic()
        if hold>0:time.sleep(hold)
        pause=time.monotonic()+1.16
    return prev.download(r)

def fetch(r,m,sha,ordinal):
    p=cache(r);f=p.with_suffix('.npz');a=p.with_suffix('.json');bad=p.with_suffix('.error')
    if a.exists():
        x=registered(a)
        assert x['job']==r and x['lock']==sha and x['npz']==hashf(f)
        return 'available'
    if shutil.disk_usage(fd.W.parent).free<10.0*2**30:raise RuntimeError('disk reserve')
    started=utc()
    receipt=dict(started=started,job=r,lock=sha,ordinal=ordinal)
    retry=registered(bad)if bad.exists()else []
    try:
        name,buf=download(r)
        receipt.update(retrieved=utc(),product=name,sha256=digest(buf))
        d,params=reduce(r,buf,m)
        stream=io.BytesIO();np.savez_compressed(stream,**d)
        b=stream.getvalue()
        if f.is_file():assert hashf(f)==digest(b)
        else:save(f,b)
        receipt.update(params)
        receipt.update(complete=utc(),npz=digest(b),retries=retry)
        write(a,receipt)
        return 'ok'
    except Exception as e:
        x=dict(**receipt,failed=utc(),error=type(e).__name__+': '+str(e)[:180])
        write(bad,retry+[x])
        print(ordinal,r['tic'],r['sector'],x['error'],flush=True)
        return 'failed'
def acquire(sha,part):
    jobs=verify(sha);m=registered(HERE/'instrument.json')
    choose=list(enumerate(jobs,1))[:part];n=0
    with ThreadPoolExecutor(2)as pool:
        for j,status in enumerate(pool.map(lambda q:fetch(q[1],m,sha,q[0]),choose),1):
            n+=status=='failed'
            if j<=4 or j%10==0 or j==len(choose):
                print(utc(),j,status,'missing',n,flush=True)
            if j==4 and n==4:raise RuntimeError('all initial visits failed')
def score(sha):
    jobs=verify(sha);source=registered(LOCK)
    tab=pd.read_csv(HERE/'forecast.csv.gz',dtype={'source_id':str});allres=[];receipts=[]
    for tic,rows in tab.groupby('tic',sort=True):
        sets={};missing=[]
        for r in jobs:
            if r['tic']!=tic:continue
            p=cache(r);f=p.with_suffix('.npz');a=p.with_suffix('.json')
            if not a.exists():
                bad=p.with_suffix('.error')
                assert bad.is_file()
                missing.append(r['sector']);receipts.append(dict(job=r,failures=registered(bad)))
                continue
            rec=registered(a)
            assert rec['lock']==sha and rec['job']==r and rec['npz']==hashf(f)
            assert source['utc']<rec['started']<=rec['retrieved']<=rec['complete']
            with np.load(f,allow_pickle=False)as q:sets[r['sector']]={k:q[k]for k in q.files}
            receipts.append(rec)
        for r in rows.itertuples(index=False):
            d=pd.read_csv(trial_path(r.index_)).to_numpy()
            s,events=test(d,sets)
            r0=dict(tic=int(tic),order=r.order,source_id=str(r.source_id),index_=r.index_,sign=r.sign,
              depth_ppm=r.sign*r.p_d,period=r.p_p,radius=r.p_r,missing=missing,**decisions(s),scores=s,events=events)
            allres.append(r0)
        print('scored',tic,len(allres),len(sets),len(missing),flush=True)
    assert len(receipts)==276 and len(allres)==26
    RESULT.mkdir(exist_ok=True)
    for tag,data in [('receipts',receipts),('test',allres)]:
        f=RESULT/(tag+'.json')
        if f.exists():assert registered(f)==data
        else:write(f,data)
    print('passed',[(r['tic'],r['index_'])for r in allres if r['pass_test']])

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions required')
    cmd,*args=sys.argv[1:]
    if cmd=='seal':seal()
    elif cmd=='verify':print(len(verify(*args)),'verified')
    elif cmd=='fetch':
        with patch.object(prev,'FIELDS',FIELDS):
            acquire(args[0],int(args[1])if len(args)>1 else 276)
    elif cmd=='score':score(*args)
    else:raise ValueError(cmd)
