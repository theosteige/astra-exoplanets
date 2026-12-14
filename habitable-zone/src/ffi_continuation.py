"""Continue FFI discovery without touching previously receipted targets.

Use the original sector assignments and product repair rules. A prior is
checked before each campaign. The survey only opens footprints allocated to
discovery. Previously compressed targets are reconstituted separately.
"""
import cloud_products as cp
from tess_receipts import BASE,catalog,hf
import numpy as np,sys,time,shutil
from concurrent.futures import ThreadPoolExecutor,as_completed
def missing(mode='priority',lo=0,hi=6000):
    x,vis=hf.check_inputs()
    known={z['tic'] for a in BASE.glob('*.jsonl.gz') for z in catalog(a) if z['typ']=='ffi'}
    computed={int(p.name.split('.')[0])for p in cp.Path('hybrid_scan').glob('*.csv.gz')}
    present={int(p.stem)for p in hf.FF.glob('*.npz')}
    if mode=='priority':q=x[(x.nf>0)&(x.group!='control')].reset_index(drop=True).iloc[lo:hi]
    elif mode=='cloud':q=cp.predictions(x).iloc[lo:hi]
    else:raise ValueError(mode)
    w=q[~q.tic.isin(known|computed|present)].copy()
    cache={int(p.stem) for p in hf.HERE.glob('*.npz')}
    ready=w[(w.group=='single')|w.tic.isin(cache)]
    print(mode,lo,hi,'prior',len(known),'already scanned',len(computed),'cached',len(present),
        'unopened',len(w),'eligible',len(ready),'visits',int(ready.nf.sum()),flush=True)
    return ready,vis
def run(mode,lo,hi,workers):
    w,vis=missing(mode,lo,hi)
    if not workers:return
    start=time.monotonic()
    todo=list(w.itertuples(index=False))
    stats=np.zeros(4,dtype='i8')
    with ThreadPoolExecutor(workers)as ex:
        for base in range(0,len(todo),40):
            if shutil.disk_usage('.').free<14.05*2**30:
                print('Paused at',base,'for space',flush=True)
                return
            tasks=[ex.submit(cp.download,r,vis[r.tic])for r in todo[base:base+40]]
            for k,f in enumerate(as_completed(tasks),base+1):
                stats+=np.asarray(f.result())
            print(k,'got',stats[0],'empty',stats[1],'AWS',stats[3],'MiB',round(stats[2]/2**20,1),
                'seconds',round(time.monotonic()-start,1),'free',round(shutil.disk_usage('.').free/2**30,2),flush=True)
if __name__=='__main__':run(sys.argv[1],*map(int,sys.argv[2:]))
