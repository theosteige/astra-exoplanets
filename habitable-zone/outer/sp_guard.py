"""Multi-epoch position and alias exclusions, prior programmes and CADC exposure history."""
from sp_positions import *
from co_guard import records
def programs():
    files=['../astra-exoplanets/habitable-zone/kepler/roster.csv.gz','../survey/stars.csv','../survey/hybrid/stars.csv.gz','../ffi/cohort.csv','../ffi2/roster.csv','../ttv/ngts/roster.csv','kbridge/eligible.csv','mearth/active.csv.gz','mearth/stars.csv.gz','north/tables.csv','quiet/tables.csv','pfs/hosts.csv','kpf/hosts.csv','target_list.csv','late/stars.csv','cheops/hosts.csv','cheops/rv/exposures.csv']
    for p in files:yield 'campaign',p,src_rows(Path(p))
    yield 'campaign','co',read(C/'stellar.csv')
    yield 'campaign','parent-tess-extra',[dict(tic=i)for f in Path('../diagnostics').glob('m*ids.txt')for i in f.read_text().split()if i.isdigit()]
    for f in sorted(Path('../k2/design').rglob('sample.csv')):yield 'campaign','K2-'+f.parent.name,src_rows(f)
    for k,tag in [('census','possible'),('c19_index','usable_metadata')]:
        f=Path('../k2/design/host_inventory')/(k+'.csv.gz')
        yield 'campaign','K2-'+k,(x for x in src_rows(f)if x[tag]=='True')
    ir=raw(INF/'locks/prong2b_spirou_temporal_lock.json')['targets']
    yield 'block','IR-SPIRou-lock',ir
    yield 'block','IR-registered', [dict(target_name=s)for s in raw(SP/'history.json')['names']]
    for n in ('south','neid'):
        f=Path('../rv_'+n+'/protocol/protocol_and_split_lock.json');v=raw(f)
        yield 'block',n,v['targets']
    for f in sorted(Path('../rv_coord/locks').glob('*.json')):yield 'prior','coord-'+f.stem,raw(f)['stars']
    for f in ['../rv_neon/reports/carmenes_hz_candidates_all.csv','../rv_neon/reports/prong2_harps_hz_peaks.csv']:
        yield 'prior',f,src_rows(Path(f))
    yield 'prior','prev-RV-pool',src_rows(H/'results/rv_targets.csv')
    yield 'prior','prev-RV-dace',read(C/'dace_index.csv.gz')
    yield 'prior','prior-TESS',src_rows(H/'results/nearby.csv')
    yield 'prior','prior-stars',records(H/'data/rv/stars.parquet','name ra dec sptype survey Teff mass_cls rad_cls vmag')
    yield 'prior','IR-CARMENES-only',[dict(target_name=r['spirou_target'])for r in read(INF/'reports/prong2_carmenes_gp_hz_peaks_spirou_pool.csv')]
def join():
    protect()
    a=read(SP/'sources.csv')
    g=[set(idstring(k)for k in labels(x))|{'TIC'+i for i in x['tic'].split()}for x in a]
    loc=np.vstack([np.array([pos(x,yr)for x in a]) for yr in [2000,2016,2022,2027]])
    n=len(a);hits=[];src=[]
    for state,name,rows in programs():
        m=0;points=[];names=set();digest=hashlib.sha256()
        for r in rows:
            pt=sky(r);v={idstring(k)for k in labels(r)};names.update(v)
            if pt is not None:points.append(pt)
            digest.update(json.dumps([sorted(v),pt.tolist()if pt is not None else []]).encode());m+=1
        d=np.full(n,np.inf)
        if points:d=cKDTree(points).query(loc)[0].reshape(4,n).min(axis=0)*206265.
        k=0
        for j,x in enumerate(a):
            common=g[j]&names
            if d[j]>400 and not common:continue
            hits.append(dict(target_name=x['target_name'],mode=state,source=name,IDs=' '.join(sorted(common)),sep=round(d[j],3)if np.isfinite(d[j])else ''))
            k+=1
        src.append(dict(source=name,rows=m,positions=len(points),mode=state,hits=k,projection=digest.hexdigest()))
    write(SP/'projects.csv',src);write(SP/'overlap.csv',hits)
    output=[]
    for x in a:
        tag=x['target_name'];reasons={k:' '.join(z['source']for z in hits if z['target_name']==tag and z['mode']==k)for k in ('block','campaign','prior')}
        output.append(dict(**x,**reasons))
        if x['prior_IR']=='0'and num(x['mass'])<.40 or tag=='Gl699':print(tag,*['|'+reasons[z]for z in ('block','campaign','prior')])
    write(SP/'guard.csv',output)
if __name__=='__main__':join()
