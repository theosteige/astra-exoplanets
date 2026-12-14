"""Rate-limited restoration of verified discovery files from the TESS archive."""
import sys,json,shutil,time,requests,os
from pathlib import Path
from functools import lru_cache
import pandas as pd,numpy as np
from unittest.mock import patch
from coherent_plan import H,D,W,ROOT
import period_grid as pg, period_window as window, tess_receipts as tr, get_lc as lc
ORDER='548aef7292049d4184af198e01ba190dc837b232814b599d23278f16f3a744f1'

@lru_cache(None)
def sequence():
    path=D/'preselection'/'order.json'
    assert H(path)==ORDER
    x=json.loads(path.read_bytes())
    assert H(ROOT/'src/period_window.py')==x['script'] and x['split']==pg.BASE
    for k,h in x['inputs'].items():assert H(path.parent/k)==h
    stars=pg.stars()
    scores=pd.read_csv(path.parent/'probabilities.csv.gz').query('eligible')
    q=stars.merge(scores[['tic','priority','batch','bytes','cache_bytes','evidence']],validate='one_to_one').sort_values('priority')
    assert all(q.wave=='restore') and all(q.hash==q.evidence)
    assert q.priority.tolist()==list(range(1,len(q)+1)) and len(q)==x['eligible']
    return q
class Halt(BaseException):pass
class Paced:
    def __init__(self,log,limit):
        self.last=0;self.allow=set();self.log=log
        self.client=requests.Session()
        self.client.headers.update({'User-Agent':lc.session().headers['User-Agent']})
        self.limit=int(limit);self.amount=0
    def event(self,url,code,size,digest):
        a,b=self.allow[url]
        self.log.write(json.dumps([time.time(),a,b,url,code,size,digest])+'\n')
        self.log.flush()
    def get(self,url,**kw):
        if url not in self.allow:raise Halt('non-discovery URL')
        if self.amount>=self.limit:raise Halt('batch transfer budget')
        if shutil.disk_usage('.').free<10.7*2**30:raise Halt('free space')
        dt=.94-(time.monotonic()-self.last)
        if dt>0:time.sleep(dt)
        self.last=time.monotonic()
        try:res=self.client.get(url,allow_redirects=False,**kw)
        except requests.RequestException:
            self.event(url,'transport',0,None)
            raise
        self.amount+=len(res.content)
        self.event(url,res.status_code,len(res.content),lc.digest(res.content))
        if res.status_code==429:raise Halt('rate limit')
        if res.status_code in (401,403):raise Halt('access status '+str(res.status_code))
        if not 200<=res.status_code<300:raise IOError(res.status_code)
        return res

def fetch(batch,lower=1,upper=10000):
    q=sequence()
    q=q[(q.batch==batch)&q.priority.between(lower,upper)]
    assert len(q)
    jobs={x['tic']:x for x in window.records(q)}
    assert set(jobs)==set(q.tic)
    d=(window.cp.tables()[1],None,None)
    for r in q.itertuples(index=False):
        item=jobs[r.tic]
        tr.allowed('spoc',r.tic,item['m'],d)
        window.visits(r,item)
        assert item['n']==r.cache_bytes and item['h']==r.hash
    logs=W/'reacquire';logs.mkdir(exist_ok=True,parents=True)
    with (logs/f'{batch}_{time.time_ns()}.jsonl').open('x')as log:
        net=Paced(log,int(q.bytes.sum()*1.08)+10_000_000)
        for r in q.itertuples(index=False):
            job=jobs[r.tic]
            net.allow={u:(r.tic,m['SECTOR'])for m in job['m'] for u in lc.sources(r.tic,m['SECTOR'],m['filename'])}
            p=lc.path(r.tic)
            if p.exists():
                assert H(p)==r.hash
                print('cached',r.priority,r.tic,flush=True)
                continue
            try:
                with patch.object(lc,'session',lambda:net):
                    tr.restore(job,d,False)
            except (IOError,requests.RequestException,TimeoutError) as e:
                print('failed',r.priority,r.tic,type(e).__name__,flush=True)
                continue
            assert H(p)==r.hash and p.stat().st_size==job['n']
            print('verified',r.priority,r.tic,len(job['m']),net.amount,flush=True)
if __name__=='__main__':
    if not __debug__:raise RuntimeError
    if sys.argv[1]=='test':
        q=sequence();print(len(q),q.groupby('batch').n.sum().tolist());print(H(__file__))
    else:fetch(*map(int,sys.argv[1:]))

