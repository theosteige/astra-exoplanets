"""Stream individual archive products into masked bins, keep verifiable source manifests."""
from prepare import *
from collections import defaultdict
SIDE=Path('data/manifests')
def populate(r,orders):
    tic=int(r.tic)
    dst=ROOT/f'{tic}.npz'
    if dst.exists():return 0
    guard()
    files=orders[tic]
    if len(files)!=r.n:raise ValueError(('manifest length',tic,len(files),r.n))
    hdrs={};payload={}
    for t,s,name in files:
        path=cache(t,s)
        if path.exists():
            h=json.loads(path.with_suffix('.json').read_text())
            with np.load(path) as inp:
                keep={k:inp[k] for k in ['TIME','QUALITY','PDCSAP_FLUX']}
        else:
            a,h=readproduct((t,s,name))
            keep={k:a[k] for k in ['TIME','QUALITY','PDCSAP_FLUX']}
        payload[s]=keep;hdrs[s]=h
    z,met,tau1=prepare(tic,r.rad,r.mass,products=payload)
    out=io.BytesIO()
    np.savez_compressed(out,**z,tau1=tau1)
    st={'tic':tic,'n':len(files),'source':hdrs,'sha256':sha(out.getvalue()),'size':len(out.getvalue()),'rad':r.rad,'mass':r.mass,'tau1':tau1}
    save(SIDE/f'{tic}.json.gz',gzip.compress(json.dumps(st,default=str).encode()))
    save(dst.with_suffix('.csv'),met.to_csv(index=False).encode())
    save(dst,out.getvalue())
    return len(files)
def run(src,lo,hi,n):
    q=pd.read_csv(R/(src+'.csv')).iloc[lo:hi]
    q=q[~q.tic.isin([int(p.stem) for p in ROOT.glob('*.npz')])]
    rows=getobs(q.tic)
    catalogue()
    order=defaultdict(list)
    for v in rows:order[v[0]].append(v)
    print('start',len(q),'stars',len(rows),'sectors',n,'workers',flush=True)
    t=time.monotonic();fails=[];done=0;total=0
    with ThreadPoolExecutor(n) as pool:
        jobs={pool.submit(populate,r,order):r.tic for r in q.itertuples()}
        for x in as_completed(jobs):
            try:total+=x.result()
            except Exception as err:
                fails.append(jobs[x]);print('FAILED',jobs[x],repr(err)[:160],flush=True);traceback.print_exc(limit=2)
                if len(fails)>12 or isinstance(err,RuntimeError):
                    for f in jobs:f.cancel()
                    raise
            done+=1
            if done%20==0:print('stars',done,'sectors',total,'errors',len(fails),'wall',round(time.monotonic()-t,1),'GiB',round(disk_usage('.').free/2**30,2),flush=True)
    print('final',done,total,'failures',fails,flush=True)
if __name__=='__main__':run(sys.argv[1],*map(int,sys.argv[2:5]))
