"""Reuse each fresh discovery series in RAM for the frozen local screen.

The scan, stellar cuts, masks and fitted statistics are unchanged. This
avoids a second request for exposures not kept in the optional cache.
"""
import types
import temper_discovery as d
import temper_review as v
import temper_prior as p
import sys
from temper_discovery import hashf,read,cached,receipt,Path,np,pd,save,json,shutil

def from_memory(r,rec,data,cal,plan):
    def series(one,meta):
        assert one.KIC==r.KIC and meta is plan
        v.kr.known=d.known
        return v.kr.spec(v.kr.lightcurves(one,data))
    assert rec['KIC']==r.KIC
    assert [j[0]['QUARTER'] for j in data]==[x['QUARTER']for x in rec['records']]
    assert rec['extracted']==[d.hashlib.sha256(a.tobytes()).hexdigest()for a in d.arrays(data)]
    # Bind only this call's data loader. The source function remains intact.
    fn=types.FunctionType(v.inspect.__code__,{**vars(v),'pieces':series})
    a=fn(r,rec,cal,plan,rec['lock'])
    return json.dumps(a,default=float).encode()

def context():
    x,plan=d.verify_plan();d.mask_setup()
    return x,plan,v.calendar(x,plan)

def check(n):
    x,plan,cal=context()
    done=0
    for r in x.itertuples(index=False):
        out=v.WORK/f'{r.KIC}.json'
        if not (out.exists() and cached(r.KIC).exists()):continue
        data=d.recover(r,plan,False)
        same=from_memory(r,read(r.KIC),data,cal,plan)
        assert out.read_bytes()==same,r.KIC
        done+=1
        if done>=n:break
    assert done>=n
    print('Byte-identical local discovery reviews',done)
def output(r,rec,data,cal,plan,allow=True):
    b=from_memory(r,rec,data,cal,plan)
    out=v.WORK/f'{r.KIC}.json'
    if out.exists():assert out.read_bytes()==b
    else:save(out,b)
    rows=json.loads(b)
    if not (allow and rows and any('p_z'in z for z in rows)):return
    t=v.rate(pd.DataFrame(rows))
    if ((len(p.triage(t)) or len(p.triage(t,-1))) and not cached(r.KIC).exists() 
          and shutil.disk_usage('.').free>13.3*2**30):
        d.store(r,{},data)
def run(first,last,n):
    x,plan,cal=context()
    def local(r,part,lock,limit):
        z,b=d.process(r,part,lock,np.inf)
        output(r,read(r.KIC),part[1],cal,plan)
        return z,b
    types.FunctionType(d.run.__code__,{**vars(d),'process':local})(first,last,n,13.3)
def backfill(first,last,n):
    x,plan,cal=context()
    tasks=[r for r in x.iloc[first:last].itertuples(index=False)
         if receipt(r.KIC).exists() and not(v.WORK/f'{r.KIC}.json').exists()]
    print(len(tasks),'missing discovery reviews')
    remaining=iter(tasks)
    pending={}
    with d.ThreadPoolExecutor(max_workers=n)as pool:
        count=0
        while True:
            while len(pending)<n:
                r=next(remaining,None)
                if r is None:break
                pending[pool.submit(d.recover,r,plan,False)]=r
            if not pending:break
            for future in d.wait(pending,return_when=d.FIRST_COMPLETED)[0]:
                r=pending.pop(future)
                data=future.result()
                output(r,read(r.KIC),data,cal,plan)
                count+=1
                if count%50==0:print(count)
                if shutil.disk_usage('.').free<12.5*2**30:raise IOError('storage low')
    print('done',count)
if __name__=='__main__':
    {'check':check,'run':run,'backfill':backfill}[sys.argv[1]](*map(int,sys.argv[2:]))
