"""Static-only planet claims and host identities for the six RV priorities."""
from xm_reg import *
from uf_prior import report
import sp_claims,prior_art,pyarrow as pa,pyarrow.parquet as pq
HEAD=['Gliese 12','GJ 3512','GJ 9773','GJ 463','LHS 3154','TOI-1266']
def identify():
    q=[t for t in read(XM/'stars.csv')if t['hostname']in HEAD]
    loc=H/'data/index/local.parquet'
    a=pq.read_table(loc,columns=['tic','source_id','ra16','dec16','pmra','pmdec','ruwe','ipd_frac_multi_peak','name_2mass','tmag'],filters=[('source_id','in',[int(t['source_id']) for t in q])],use_threads=False).to_pylist()
    if len(a)<len(q):print('local matches',len(a))
    for t in q:
        m=[z for z in a if str(z['tic'])==t['tic'] and t['source_id']==str(z['source_id'])]
        if len(m)>1:raise ValueError('identity')
        if t['hostname']=='Gliese 12':t['aliases']+='|G 32-5|G 032-005'
        if t['hostname']=='TOI-1266':t['aliases']+='|UCAC4 780-025091'
        u=m[0] if m else {}
        t.update(tm=u.get('name_2mass')or t['hostname'],ra16=u.get('ra16',t['ra']),dec16=u.get('dec16',t['dec']),pmra=u.get('pmra',t['sy_pmra']),pmdec=u.get('pmdec',t['sy_pmdec']),target_name=t['hostname'],catalog_match=int(bool(m)))
    if a:write(XM/'tic.csv',a)
    write(XM/'priority.csv',q)
    return q
def run():
    if (XM/'time_lock.json').exists():raise RuntimeError('closed')
    pa.set_cpu_count(1);pa.set_io_thread_count(1)
    q=identify()
    out=XM/'public';out.mkdir(exist_ok=True)
    sp_claims.PUBLIC=out;sp_claims.roster=lambda:q
    sp_claims.orbital();sp_claims.astrometry()
    prior_art.root=out;prior_art.linked=lambda *args:[]
    for z in q:
        tic=z['tic'];d=out/tic/'metadata.json'
        if d.exists():continue
        try:prior_art.check(int(tic),z['hostname'])
        except Exception as e:
            if '429'in str(e):raise
            print('metadata unavailable',tic,type(e).__name__,flush=True)
        time.sleep(1.7)
    p=XM/'claims.json'
    if not p.exists():
        terms={z['tic']:sorted({k for k in z['aliases'].split('|')+[z['hostname'],z['hip_name'],z['hd_name']]if len(k)>=4})for z in q}
        jwrite(p,report(q,terms))
    v=json.loads(p.read_bytes())
    print('prior-report archives',len(v['sources']),'hits',{k:len(w)for k,w in v['hits'].items()})
if __name__=='__main__':run()
