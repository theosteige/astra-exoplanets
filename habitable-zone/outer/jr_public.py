"""Archive priorities only, never retrieve linked target files, time series or spectra."""
from jr_guard import *
from uf_prior import report
import sp_claims,prior_art
def select():
    return [r for r in read(J/'stars.csv')if r['hostname']in ('GJ 4274','Gl 410','Gl 388','TOI-4860')]
def main():
    if (J/'time_lock.json').exists():raise ValueError('sealed')
    pa.set_cpu_count(1);pa.set_io_thread_count(1)
    v=select()
    d=J/'public';d.mkdir(exist_ok=True)
    sp_claims.PUBLIC=d;sp_claims.roster=select
    sp_claims.orbital();sp_claims.astrometry()
    prior_art.root=d;prior_art.linked=lambda *a:[]
    for r in v+[dict(v[0],tic='471012250')]:
        f=d/r['tic']/'metadata.json'
        if f.exists():continue
        try:prior_art.check(int(r['tic']),r['hostname'])
        except Exception as e:
            print(type(e).__name__,flush=True)
            if '429'in str(e):raise
        time.sleep(1.2)
    q=J/'claims.json'
    if not q.exists():
        extra={s['tic']:list(dict.fromkeys([s['hostname'],s['target_name']]+s['aliases'].split('|')+[s['hd_name'],s['hip_name']]))for s in v}
        for k in extra:
            extra[k]=[x for x in extra[k]if x]
            f=d/k/'metadata.json'
            if f.exists():extra[k].extend(n.strip()for n in (json.loads(f.read_bytes()).get('names')or '').split(',')if len(n.strip())>3)
        extra[v[0]['tic']].extend(['471012250','UCAC4 362-201027'])
        jwrite(q,report(v,extra))
    x=json.loads(q.read_bytes());print('reports',len(x['sources']),{k:len(z)for k,z in x['hits'].items()})
if __name__=='__main__':main()
