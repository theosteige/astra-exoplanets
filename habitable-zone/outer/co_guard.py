"""Guard aggregate CORALIE directions before any per-spectrum query. Static coordinates only."""
from co_query import *
from kp_guard import sky,src_rows,records
from nv_guard import ident,keynames
from scipy.spatial import cKDTree
def labels(r):
    z=keynames(r)|{ident(r.get(s,''))for s in ['host','target','dace_query_target','alias','carm','hip','hd','hipname','HD','TIC','TICID','harps_name','cls_name','source','tic_id']}
    for field,prefix in [('source_id','GAIADR3'),('TIC','TIC'),('CPS','HD'),('HD','HD'),('HIP','HIP')]:
        if field in r and str(r[field]).isdigit()and int(r[field])>0:z.add(prefix+str(r[field]))
    return {x for x in z if len(x)>=4 and re.search(r'[A-Z]',x)}
def guard():
    if (C/'time_lock.json').exists():raise FileExistsError
    q=read(C/'grouped.csv');assert len(q)==1702 and sum(int(x['n'])for x in q)==65502
    pos=np.array([sky(x)for x in q])
    width=np.array([3600*np.hypot((num(x['rhi'])-num(x['rlo']))*np.cos(np.radians(num(x['dec']))),num(x['dhi'])-num(x['dlo']))for x in q])
    aliases=[labels(x)for x in q];flags=defaultdict(set)
    for i in np.where(width>180.)[0]:flags[i].add('ambiguous-pointing')
    summary=[];hits=[]
    def screen(name,rows):
        ids=defaultdict(set);points=[];idx=[];k=0;digest=hashlib.sha256()
        for row in rows:
            names=labels(row);pt=sky(row)
            for s in names:ids[s].add(k)
            if pt is not None:points.append(pt);idx.append(k)
            digest.update(json.dumps([sorted(names),pt.tolist()if pt is not None else []],sort_keys=True).encode());k+=1
        if points:
            tree=cKDTree(points);dist,j=tree.query(pos)
        else:dist=np.full(len(q),np.inf)
        count=0
        for i,x in enumerate(q):
            same=sorted(s for s in aliases[i]if s in ids)
            near=dist[i]*206265.
            if not same and near>400.+min(width[i],180.):continue
            flags[i].add(name); count+=1
            hits.append(dict(target=x['target_name'],source=name,alias=' '.join(same),separation=round(float(near),3)if np.isfinite(near)else ''))
        summary.append(dict(source=name,n=k,positions=len(points),hits=count,digest=digest.hexdigest()))
    known=read(Path('quiet/defaults.csv.gz'))+read(Path('north/hosts.csv.gz'))
    old=records(H/'data/rv/stars.parquet','name ra dec sptype survey Teff mass_cls rad_cls vmag')
    def nearest(tbl,lim):
        tab=[x for x in tbl if sky(x)is not None]
        tree=cKDTree(np.array([sky(x)for x in tab]));dist,j=tree.query(pos)
        return [tab[jj]if d*206265.<lim else {}for d,jj in zip(dist,j)]
    ka=nearest(known,110.);ke=nearest(old,110.)
    for i,(a,b)in enumerate(zip(ka,ke)):aliases[i].update(labels(a)|labels(b))
    prior=read(H/'results/rv_targets.csv');prev=read(C/'dace_index.csv.gz')
    affected={x['filename'].split('.')[0]for x in prev if x['bank']=='previous' and x['instrument'].upper().startswith('CORALIE')}
    assert len(affected)==38 and affected<={x['tic']for x in prior}
    screen('dace-coralie',[x for x in prior if x['tic']in affected]);screen('dace-all-names',prev);screen('historical-RV-pool',prior)
    screen('legacy-extra',[dict(tic=t)for t in ['72748794','110707531','164767175']]+[dict(ra=26.209253,dec=-18.401384),dict(ra=350.41,dec=17.30),dict(ra=286.8540627,dec=59.0866254)])
    south=Path('../rv_south/protocol/protocol_and_split_lock.json')
    if dig(south)!='8a455c4aebe1c4f1b7857b3e692237ceae45ea394cb6db4f06243788d87b830e':raise ValueError('southern allocation changed')
    s=json.loads(south.read_bytes());screen('southern',s['targets']+s['exclusions_pre_rv'])
    for p in sorted(Path('../rv_coord/locks').glob('*.json')):screen('coord-'+p.stem,json.loads(p.read_bytes())['stars'])
    screen('IR',json.loads(Path('../rv_infrared/locks/prong2b_spirou_temporal_lock.json').read_bytes())['targets'])
    for p in ['../rv_neon/reports/carmenes_hz_candidates_all.csv','../rv_neon/reports/prong2_harps_hz_peaks.csv','../astra-exoplanets/habitable-zone/kepler/roster.csv.gz','../survey/stars.csv','../survey/hybrid/stars.csv.gz','../ffi/cohort.csv','../ffi2/roster.csv','../ttv/ngts/roster.csv','kbridge/eligible.csv','mearth/active.csv.gz','mearth/stars.csv.gz','north/tables.csv','quiet/tables.csv','pfs/hosts.csv','kpf/hosts.csv','target_list.csv','late/stars.csv','cheops/hosts.csv','cheops/rv/exposures.csv']:
        screen(p,src_rows(Path(p)))
    screen('parent-tess-extra',[dict(tic=i)for f in Path('../diagnostics').glob('m*ids.txt')for i in f.read_text().split()if i.isdigit()])
    for f in sorted(Path('../k2/design').rglob('sample.csv')):screen('k2-'+f.parent.name,src_rows(f))
    for k,tag in [('census','possible'),('c19_index','usable_metadata')]:
        f=Path('../k2/design/host_inventory')/(k+'.csv.gz')
        screen('k2-'+k,[x for x in src_rows(f)if x[tag]=='True'])
    out=[]
    for i,x in enumerate(q):
        a,b=ka[i],ke[i]
        row=dict(**x,spread=round(float(width[i]),2),host=a.get('hostname',''),tic=a.get('tic_id',''),old=b.get('name',''),sptype=b.get('sptype',''),survey=b.get('survey',''),vmag=b.get('vmag',''))
        for k,t,u in [('teff','st_teff','Teff'),('mass','st_mass','mass_cls'),('radius','st_rad','rad_cls')]:row[k]=next((num(f)for f in (a.get(t),b.get(u))if num(f)>0.),'')
        row.update(excluded=' '.join(sorted(flags[i])))
        out.append(row)
    write(C/'pool.csv.gz',out);write(C/'guards.csv',summary);write(C/'excluded.csv.gz',hits)
    print(len(out),sum(bool(x['excluded'])for x in out),'blocked, remaining by nights')
    for j in [40,60,80,100,150,200]:
        z=[x for x in out if num(x['nights'])>=j and not x['excluded']]
        print(j,len(z),sum(bool(x['sptype'])for x in z),sum(bool(x['mass'])for x in z))
if __name__=='__main__':guard()
