"""Public stellar metadata, published periods and alert catalogues for nu2 Lupi only."""
from hw_inventory import *
from uf_prior import report
import sp_claims,prior_art,pyarrow as pa
def select():
    r,=[v for v in read(HW/'stars.csv')if v['hd']=='136352']
    r.update(tm=r['name_2mass'],aliases='|'.join(['HD136352','HD 136352','nu2 Lup','nu02 Lup','ν² Lup','nu2 Lupi','nu.02 Lup','TOI-2011','TOI 2011','HIP 75181','GJ 582','HR 5699']))
    return [r]
def start():
    if (HW/'time_lock.json').exists():raise ValueError('sealed')
    pa.set_cpu_count(1);pa.set_io_thread_count(1)
    v=select();star,=v
    p=HW/'priority.csv'
    if not p.exists():write(p,v)
    if read(p)!=v:raise ValueError('changed')
    d=HW/'public';d.mkdir(exist_ok=True)
    sp_claims.PUBLIC=d;sp_claims.roster=select
    sp_claims.orbital();sp_claims.astrometry()
    prior_art.root=d;prior_art.linked=lambda *a:[]
    f=d/star['tic']/'metadata.json'
    if not f.exists():
        try:prior_art.check(int(star['tic']),star['hostname'])
        except Exception as e:
            print(type(e).__name__,flush=True)
            if '429'in str(e):raise
    q=HW/'claims.json'
    if not q.exists():jwrite(q,report(v,{star['tic']:star['aliases'].split('|')}))
    x=json.loads(q.read_bytes());print('reports',len(x['sources']),len(x['hits'][star['tic']]))
if __name__=='__main__':start()
