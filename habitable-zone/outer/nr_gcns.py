"""Match all aggregate pointings to nearby moving stellar systems. No individual observation access."""
from sp_positions import *
from nr_group import *
def catalog():
    lock();pa.set_cpu_count(1);pa.set_io_thread_count(1)
    if (N/'gcns.json').exists():return
    f=H.parent/'data/derived/gcns.parquet';h=H/'data/index/local.parquet'
    original=raw(SP/'gcns.json')
    if original['full']!=dig(f)or original['local']!=dig(h):raise ValueError('comparison data changed')
    fields=original['fields'];g=pq.read_table(f,columns=fields,use_threads=False)
    coords=[g[k].to_numpy().astype(float)for k in ('ra','dec','pmra','pmdec')]
    ra,dec,u,v=coords
    ix=np.flatnonzero(np.isfinite(ra+dec+u+v));p=vec(ra[ix],dec[ix]);tree=cKDTree(p)
    a=read(N/'grouped.csv');pts=np.asarray([sky(r)for r in a]);selections=tree.query_ball_point(pts,r=370./206264.8)
    ids=sorted(set(int(ix[j])for jset in selections for j in jset))
    vs=g.take(pa.array(ids)).to_pylist()
    data=pq.read_table(h,columns=['tic','source_id'],use_threads=False,filters=[('source_id','in',[r['source_id']for r in vs])])
    mapping=defaultdict(list)
    for x in data.to_pylist():mapping[str(x['source_id'])].append(str(x['tic']))
    rows=[dict(**v,tic=' '.join(sorted(set(mapping[str(v['source_id'])]))))for v in vs]
    write(N/'gcns.csv.gz',rows)
    jwrite(N/'gcns.json',dict(utc=now(),full=original['full'],local=original['local'],rows=len(vs),labels=len(a),fields=fields,output=dig(N/'gcns.csv.gz')))
    print(len(vs),len(a))
def join():
    lock()
    a=read(N/'grouped.csv');stars=read(N/'gcns.csv.gz')
    if raw(N/'gcns.json')['output']!=dig(N/'gcns.csv.gz'):raise ValueError('changed stellar catalog')
    coords=[dict(ra16=v['ra'],dec16=v['dec'],pmra=v['pmra'],pmdec=v['pmdec'])for v in stars]
    pts=np.array([sky(x)for x in coords]);tree=cKDTree(pts)
    out=[];tally=[]
    for r in a:
        tag=r['target_name'];uv=sky(r);near=tree.query_ball_point(uv,r=368./206264.8)
        diag=np.hypot((num(r['rhi'])-num(r['rlo']))*np.cos(np.deg2rad(num(r['dec']))),num(r['dhi'])-num(r['dlo']))*3600.
        matches=[]
        for j in near:
            v=stars[j];b=coords[j];d=[dist(uv,pos(b,yr))for yr in [2000.,2016.,2023.,2025.,2027.]]
            pm=np.hypot(num(v['pmra']),num(v['pmdec']))/1000.
            if min(d)>max(30.,pm*4.+5.):continue
            matches.append(dict(source_id=v['source_id'],tic=v['tic'],tm=v['name_2mass'],**b,plx=v['parallax'],G=v['phot_g_mean_mag'],K=v['k_m_2mass'],pm=pm,ruwe=v['ruwe'],ipd=v['ipd_frac_multi_peak'],d00=d[0],d16=d[1],d23=d[2],d25=d[3],d27=d[4],dmin=min(d),**prop(v)))
        matches.sort(key=lambda v:v['dmin'])
        if not matches or not tag or diag>220.:
            tally.append(dict(target_name=tag,nights=r['nights'],diag=diag,reason='inconsistent'if diag>220. else'no match'));continue
        best=matches[0];amb=len(matches)>1 and matches[1]['dmin']<max(12.,best['dmin']+7.)
        g=bool(best['dmin']<=max(8.,2.*best['pm']+4.)and not amb)
        ok=g and .075<best['mass']<=.62 and 2600.<=best['teff']<=3900.
        out.append(dict(target_name=tag,n=r['n'],nights=r['nights'],span=r['span'],mean_ra=r['ra'],mean_de=r['dec'],diag=diag,**best,neighbors=len(matches),ambig=int(amb),matched=int(g),cool=int(ok)))
    write(N/'matched.csv',out);write(N/'dropped.csv',tally)
    print('nearby',len(out),'cool',sum(v['cool']for v in out),'30 nights',sum(int(v['nights'])>=30 and v['cool']for v in out))
    print('excluded label issues',[(x['target_name'],x['nights'])for x in tally if int(x['nights'])>50])
if __name__=='__main__':catalog();join()
