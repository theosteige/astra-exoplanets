"""Match existing aggregate HARPS/CLS coverage by position before assigning discovery roles."""
from uv_positions import *
from kp_guard import src_rows
def sep(r,z,ra='ra',dec='dec'):
    return math.hypot((num(r.get(ra))-num(z['ra0']))*math.cos(math.radians(num(z['de0']))),num(r.get(dec))-num(z['de0']))*3600.
def eligible():
    return [z for z in read(UV/'guard.csv')if z['active']=='0'and z['valid']=='1' and int(z['n0'])>=12]
def contexts():
    z=eligible()
    pa.set_cpu_count(1);pa.set_io_thread_count(1)
    src=pq.read_table(H/'data/rv/stars.parquet',columns='name ra dec pmra pmdec nrv survey span ra17 de17 sptype'.split(),use_threads=False).to_pylist()
    hits=[]
    for q in z:
        for r in src:
            d=sep(r,q)
            if d<=30.:hits.append(dict(target_name=q['target_name'],**r,separation=round(d,5)))
    write(UV/'historical.csv',hits)
    v=[{k:r.get(k,'')for k in 'ra dec ra16 dec16 tic cls_name harps_name harps_sep cls_sep hn cn rvn'.split()}for r in src_rows(H/'results/rv_targets.csv')]
    names={idstring(x['name'])for x in hits};zrel=[r for r in v if r['tic']in {x['tic']for x in z}or any(idstring(r[k])in names for k in ('harps_name','cls_name'))]
    if zrel:write(UV/'previous.csv',zrel)
    for q in z:
        p=q['target_name'];print(p,q['n0'],[(r['name'],r['survey'],r['nrv'],round(num(r['span'],0.)),r['separation'])for r in hits if r['target_name']==p])
    for r in zrel:print('past',r['tic'],r['harps_name'],r['cls_name'])
    for n in ('prongG_harps_temporal_lock','prongF_cls_northern_lock'):
        all0=raw(Path('../rv_coord/locks')/(n+'.json'))['stars'];out=[]
        for r in all0:
            for q in z:
                d=sep(r,q,'ra_deg','dec_deg')
                if d>30. or not np.isfinite(d):continue
                m={k:r[k]for k in ('main_id','name','CPS','ra_deg','dec_deg','n_ep1_meta','n_ep2_meta','span_ep1_d','span_ep2_d')if k in r}
                out.append(dict(target_name=q['target_name'],sep=d,**m))
        if out:write(UV/(n+'.csv'),out)
        print(n,len(out),all0[0].keys())
if __name__=='__main__':
    contexts()
