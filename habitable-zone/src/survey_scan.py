"""Read only existing discovery files, keep both signs and a manifest."""
from find import *
from multiprocessing import get_context
from select_stars import sha
import argparse
DD=Path('scan'); DD.mkdir(exist_ok=True)
def do_one(r):
    tic=int(r.tic)
    p=DD/f'{tic}.csv.gz'
    if p.exists():return (tic,0,0,0)
    st=time.monotonic()
    if not path(tic).exists():return (tic,-1,-1,-1)
    try:
        data=list(unpack(tic))
        secs=[m['SECTOR'] for m,*_ in data]
        reserved=set(map(int,r.reserve.split()))
        if set(secs)!=set(map(int,r.sectors.split()))-reserved:raise RuntimeError('split')
        parts=grid(data)
        a=search(r,parts,nmax=7,nsmax=44)
        if not len(a):a=pd.DataFrame(columns=['tic','sign','kind','rank']+KE+['rp','dr','flux'])
        if len(a):a['raw_sha256']=sha(path(tic))
        save(p,gzip.compress(a.to_csv(index=False,float_format='%.11g').encode(),compresslevel=4,mtime=0))
        return tic,len(a),time.monotonic()-st,len(parts)
    except Exception as exc:
        print('error on',tic,repr(exc),flush=True);traceback.print_exc(limit=3)
        raise
import gzip
def run(workers,lim):
    s=stars();todo=set(int(p.stem)for p in HERE.glob('*.npz'))-set(int(p.name.split('.')[0])for p in DD.glob('*.csv.gz'))
    s=s[s.tic.isin(todo)].copy()
    s['order']=np.log(s.n)*.65-np.minimum(s.score,6.)+.4*s.auto
    s=s.sort_values('order')
    if lim:s=s.iloc[:lim]
    if len(s)==0:return
    print(time.strftime('%FT%TZ',time.gmtime()),'starting',len(s),'stars',s.n.sum(),'visits incl. holdout',flush=True)
    kernel()
    st=time.monotonic()
    with get_context('fork').Pool(workers) as pool:
        jobs=pool.imap_unordered(do_one,( SimpleNamespace(**k)for k in s.to_dict('records')),chunksize=1)
        for i,(t,n,d,ns) in enumerate(jobs,1):
            if i%25==0 or i<=8 or i==len(s):print(i,t,n,ns,round(d,2),round(time.monotonic()-st,2),flush=True)
    print('done',len(s),time.strftime('%FT%TZ',time.gmtime()),flush=True)
from types import SimpleNamespace
if __name__=='__main__':
    for j in range(int(sys.argv[3]) if len(sys.argv)>3 else 1):
        run(int(sys.argv[1]),int(sys.argv[2]))
