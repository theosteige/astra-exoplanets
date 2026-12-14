"""Coordinate- and identity-based guard for static UVES programme directions."""
from nr_guard import groups,ids,track
from uv_positions import *
def coverage():
    yield from groups()
    yield 'block','NIRPS-current',src_rows(Path('nirps/scope.csv'))
    yield 'block','prime-short',src_rows(Path('../ttv/short/metadata.csv'))
    ticset={int(x['tic'])for x in src_rows(H/'results/search_cohorts.csv')}
    site=H/'data/index/local.parquet';a=pq.read_table(site,columns=['tic','source_id','ra16','dec16'],use_threads=False,filters=[('tic','in',list(ticset))])
    yield 'prior','previous-search-cohorts',a.to_pylist()
    yield 'prior','previous-search-by-ID',[dict(tic=z)for z in sorted(ticset)]
def run():
    if (UV/'time_lock.json').exists():raise FileExistsError
    if dig(Path('../k2/design/block19/sample.csv'))!='e2785f9c7e9481443b2ef2807595e47be538b8294fe5d7ee2b3cbc669c32754f':raise ValueError('new roster')
    pa.set_cpu_count(1);pa.set_io_thread_count(1)
    a=read(UV/'identities.csv');n=len(a)
    aliases=[ids(x)|{idstring(x[k])for k in ('label','alias','alt')if x[k]}for x in a]
    points=np.vstack([np.array([pos(x,yr)for x in a])for yr in (2000.,2004.,2008.,2016.,2022.,2027.)])
    hits=[];log=[]
    for mode,name,rows in coverage():
        h=hashlib.sha256();nt=0;src=[];tags=set()
        for r in rows:
            pt=sky(r);codes=ids(r);tags.update(codes);v=[]if pt is None else track(r,pt)
            src.extend(v);nt+=1
            h.update(json.dumps([sorted(codes),[p.tolist()for p in v]]).encode())
        d=np.full(n,np.inf)
        if src:d=cKDTree(src).query(points)[0].reshape(6,n).min(axis=0)*206265.
        total=0
        for j,x in enumerate(a):
            common=aliases[j]&tags
            if d[j]>400. and not common:continue
            hits.append(dict(target_name=x['target_name'],mode=mode,origin=name,ids=' '.join(sorted(common)),distance=round(d[j],4)if np.isfinite(d[j])else''));total+=1
        log.append(dict(origin=name,mode=mode,count=nt,positions=len(src),matches=total,projection=h.hexdigest()))
    write(UV/'projects.csv',log);write(UV/'overlap.csv',hits)
    if not {'K2-reseed','K2-return19','K2-tail19','K2-block19','FFI-ridge','prime-short','SPIRou-current','NIRPS-current','south','neid'}<={v['origin']for v in log}:raise ValueError('guard')
    out=[]
    for x in a:
        f=[r for r in hits if r['target_name']==x['target_name']]
        sources={k:' '.join(r['origin']for r in f if r['mode']==k)for k in ('block','prior','campaign')}
        active=any(r['mode']=='block'or r['origin'].startswith('K2-')for r in f)
        out.append(dict(**x,**sources,active=int(active)))
        if int(x['n0'])>=15:print(x['target_name'],x['n0'],active,sources['block'],sources['prior'][:75])
    write(UV/'guard.csv',out)
if __name__=='__main__':run()
