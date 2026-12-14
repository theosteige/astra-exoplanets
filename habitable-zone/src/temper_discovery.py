"""Train-only Kepler search. Fetch and process in bounded memory."""
import time,os,shutil
from concurrent.futures import ThreadPoolExecutor,wait,FIRST_COMPLETED
from collections import defaultdict
import kepler_search as ks
from kepler_get import fetch_one,save
from temper_design import C,TOP,verify_plan,hashf,Path,pd,np,io,gzip,json,sys
from functools import lru_cache
RAW=Path('temper_cache')
LOG=Path('temper_results')
@lru_cache(None)
def catalogue():
    out=defaultdict(list)
    for r in pd.read_csv(C/'published.csv.gz').itertuples(index=False):
        if np.isfinite(r.koi_period+r.koi_time0bk)and r.koi_period>.09:out[r.kepid].append(r)
    return out
def known(k):
    return [(z.koi_period,z.koi_time0bk,(z.koi_duration if z.koi_duration>0 else 3.)/24.) for z in catalogue()[k] if not z.benchmark]
def mask_setup():
    ks.known=known
    ks.kernel()
    catalogue()
def receipt(k):
    return LOG/f'{k}.json.gz'
def read(k):
    return json.loads(gzip.decompress(receipt(k).read_bytes()))
def cached(k):
    return RAW/f'{k}.npz'
def get(r,plan,ref=None):
    q=list(map(int,r.train.split()))
    assert set(q).isdisjoint(map(int,r.test.split()))
    assert len(q)==len(set(q)) and all(r.st_quarters[j-1]=='1'for j in q)
    if ref is not None:
        assert ref['KIC']==r.KIC and ref['train']==q
        check={m['QUARTER']:m['sha256']for m in ref['records']}
        assert sorted(list(check)+ref['missing'])==sorted(q)
    records=[];missing=[];data=[]
    for j in q:
        if ref is not None and j in ref['missing']:missing.append(j);continue
        part=fetch_one(r.KIC,j,plan['quarter_dates'],check[j]if ref is not None else None)
        if part is None:
            if ref is not None:raise IOError('Quarter no longer available')
            missing.append(j);continue
        m,t,p,s=part
        assert m['QUARTER']==j and m['KEPLERID']==r.KIC
        records.append(m)
        data.append((m,np.rint(t*1.e6)/1.e6,p.astype('d'),s.astype('d')))
    return dict(KIC=r.KIC,train=q,records=records,missing=missing),data
def arrays(data):
    return [np.concatenate(b).astype(ty)for b,ty in zip(zip(*[p[1:] for p in data]),['<f8','<f4','<f4'])]
def store(r,rec,data):
    parts=arrays(data)
    rec['extracted']=list(hashlib.sha256(a.tobytes()).hexdigest()for a in parts)
    if not data:return
    t,p,s=parts
    out=io.BytesIO()
    np.savez_compressed(out,t=np.rint(t*1.e6).astype('u4'),p=p,s=s)
    save(cached(r.KIC),out.getvalue())
def recover(r,plan,keep=True):
    rec=read(r.KIC)
    assert rec['lock']==hashf(C/'allocation.json') and rec['train']==list(map(int,r.train.split()))
    if not cached(r.KIC).exists():
        _,data=get(r,plan,rec)
        if keep and shutil.disk_usage('.').free>12.1*2**30:store(r,{},data)
    else:
        with np.load(cached(r.KIC))as a:
            t=a['t'].astype('d')/1.e6;p=a['p'].astype('d');s=a['s'].astype('d')
        data=[];i=0
        for m in rec['records']:
            assert m['QUARTER']in rec['train']and m['KEPLERID']==r.KIC
            j=i+m['valid'];data.append((m,t[i:j],p[i:j],s[i:j]));i=j
        assert i==len(t)
    assert rec['extracted']==[hashlib.sha256(a.tobytes()).hexdigest()for a in arrays(data)]
    return data
import hashlib
def tabulate(r,data):
    x=ks.discover(r,data,nmax=9,seeds=110)
    return json.loads(x.to_json(orient='records',double_precision=13))
def process(r,part,lock,limit):
    rec,data=part
    rows=tabulate(r,data)
    rec.update(lock=lock,scans=rows)
    z=max([0.]+[row['z']for row in rows])
    # The cache is optional. Source digests and extracted-array digests are mandatory.
    if data and (r.control or z>=7.25 or r.nknown>0 and z>6.25)and shutil.disk_usage('.').free>limit*2**30:
        store(r,rec,data)
    else:
        rec['extracted']=[hashlib.sha256(a.tobytes()).hexdigest()for a in arrays(data)]
    save(receipt(r.KIC),gzip.compress(json.dumps(rec,separators=(',',':'),allow_nan=False).encode(),mtime=0))
    return z,sum(a['bytes']for a in rec['records'])
def run(first,last,n,limit=12.85):
    st=time.monotonic()
    x,v=verify_plan();mask_setup();lock=hashf(C/'allocation.json')
    rs=iter(r for r in x.iloc[first:last].itertuples(index=False)if not receipt(r.KIC).exists())
    assert 1<=n<=10
    p={};i=bad=total=0
    with ThreadPoolExecutor(max_workers=n)as w:
        while True:
            while len(p)<n+1:
                r=next(rs,None)
                if r is None:break
                if shutil.disk_usage('.').free<11.9*2**30:raise IOError('Storage low')
                p[w.submit(get,r,v)]=r
            if not p:break
            for item in wait(p,return_when=FIRST_COMPLETED)[0]:
                r=p.pop(item)
                try:
                    z,b=process(r,item.result(),lock,limit)
                except Exception as e:
                    print('error',r.KIC,repr(e)[:400],flush=True);bad+=1
                    if bad>12+.03*i:raise
                    continue
                i+=1;total+=b
                if i%25==0 or r.control or z>9.:
                    print(i,r.KIC,round(z,2),len(read(r.KIC)['records']),round(total/2**20,1),round(time.monotonic()-st,2),bad,flush=True)
    print('done',i,bad,total,round(time.monotonic()-st,2),flush=True)
if __name__=='__main__':
    if sys.argv[1]=='discover':run(*map(int,sys.argv[2:5]))
    if sys.argv[1]=='reproduce':
        x,v=verify_plan();mask_setup()
        for k in map(int,sys.argv[2:]):
            [r]=x[x.KIC==k].itertuples(index=False)
            data=recover(r,v,False)
            rows=tabulate(r,data)
            assert rows==read(k)['scans']
            print(k,len(rows),'reproduced')

