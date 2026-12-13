"""Parallel blind transit search of independent stars, including brightening trials."""
from prepare import *
from bls import search,kernel
from concurrent.futures import ProcessPoolExecutor,as_completed
import multiprocessing as mp
SEARCH=R/'periods'
def one(tic,scheme='main'):
    fn=SEARCH/scheme/f'{tic}.csv'
    if fn.exists():return
    start=time.monotonic()
    with np.load(ROOT/(str(tic)+'.npz')) as h:
        t,y,w,sec=[h[k] for k in ['t','y','w','sec']]
        tau1=float(h['tau1'])
    if scheme=='main':
        q=search(t,y,w,tau1,plo=.47,phi=42.,step=.30,res=5.,keep=65)
    elif scheme=='late':
        sel=sec>=75
        if sel.sum()<1500:return
        t=t[sel];y=y[sel];w=w[sel];sec=sec[sel]
        q=search(t,y,w,tau1,plo=.6,phi=18.,step=.22,res=6.,keep=50)
    elif scheme=='early':
        sel=sec<75
        if sel.sum()<1500:return
        t=t[sel];y=y[sel];w=w[sel];sec=sec[sel]
        q=search(t,y,w,tau1,plo=.6,phi=24.,step=.26,res=5.,keep=50)
    else:raise ValueError(scheme)
    q['tic']=tic;q['baseline']=t.max()-t.min();q['n']=len(t);q['tau1']=tau1;q['nsec']=len(np.unique(sec))
    q['wallsec']=time.monotonic()-start
    q.to_csv(fn.with_suffix('.tmp'),index=False);fn.with_suffix('.tmp').replace(fn)
    a,b=[q[q.sign==i].iloc[0] for i in (1,-1)]
    return tic,len(t),np.round(a.wallsec,1),round(a.period,7),round(a.depth*1.e6,1),round(a.snr,2),round(b.snr,2)
def run(targets,scheme,nproc=3):
    kernel();(SEARCH/scheme).mkdir(exist_ok=True,parents=True)
    names=[int(v) for v in targets if not (SEARCH/scheme/f'{v}.csv').exists() and (ROOT/(str(v)+'.npz')).exists()]
    print('start',len(names),scheme,nproc,flush=True)
    with ProcessPoolExecutor(max_workers=nproc,mp_context=mp.get_context('spawn')) as pool:
        jobs={pool.submit(one,k,scheme):k for k in names}
        for f in as_completed(jobs):
            try:print('result',f.result(),flush=True)
            except Exception:print('FAILED',jobs[f],flush=True);traceback.print_exc()
if __name__=='__main__':
    src,lo,hi,tag,parallelism=sys.argv[1:]
    tab=pd.read_csv(R/(src+'.csv')).iloc[int(lo):int(hi)]
    run(tab.tic.to_list(),tag,int(parallelism))

