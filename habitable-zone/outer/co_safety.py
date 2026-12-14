"""Detailed coordinate-aware history check. These routines do not read individual times or measurements."""
from co_claims import *
from co_guard import labels,src_rows
import pyarrow as pa
import pyarrow.csv as pacsv
def roots():
    return [H/'data/rv/followup/dace',H/'data/focused',H/'ref',Path('../rv_neon/data'),Path('../rv_coord/data'),Path('../rv_infrared/data')]
def files():
    for i,p in enumerate(roots()):
        if i<3:
            terms=['*.csv.gz','*/*_dace.csv.gz','dace_hip8152.csv']
            for f in sorted(p.glob(terms[i])):yield 'legacy-'+str(i),f
        else:
            for f in sorted(p.glob('*/*')):
                if not f.is_file()or f.suffix not in ('.parquet','.csv'):continue
                yield p.parent.name+'-'+f.parent.name,f
def columns(f):
    if f.suffix=='.parquet':return pq.ParquetFile(f).schema.names
    with (gzip.open(f,'rt')if f.suffix=='.gz'else f.open())as g:return next(csv.reader(g))
def project(f,keys):
    if f.suffix=='.parquet':return pq.read_table(f,columns=keys,use_threads=False).to_pylist()
    return pacsv.read_csv(f,read_options=pacsv.ReadOptions(use_threads=False),
        convert_options=pacsv.ConvertOptions(include_columns=keys,column_types={x:pa.string()for x in keys})).to_pylist()
def positions():
    names=[];a=shortlist()
    for z,tid in zip(a,TIC):
        k=z['target_name']
        ids={norm(x['name'])for x in read(C/'public/objects.csv')if x['tic']==tid}
        ids.update(norm(x['target_name'])for x in read(C/'joint.csv')if x['target']==k)
        ids.update([k,'TIC'+tid,norm(z['old'])])
        for x in list(ids):
            if x.startswith('GAIADR3'):ids.add('GAIADR3'+x[7:])
        names.append({x for x in ids if len(x)>=4})
    return np.array([sky(x)for x in a]),names
def study():
    if (C/'time_lock.json').exists():raise FileExistsError
    coords,masks=positions();allids=set().union(*masks);result=[];matched=[];filestat=[]
    def scan(tag,rows,mode='veto',fields=None):
        n=0;sep=np.full(len(coords),np.inf);c=0;d=hashlib.sha256();hits=[set()for _ in coords]
        for x in rows:
            n+=1
            a=sky(x);ids=labels(x)|{norm(x.get(s,''))for s in ['object','filetag','target_catname','Target','dace_query_target','target_name']}-{''}
            if a is not None:
                c+=1;sep=np.minimum(sep,np.linalg.norm(coords-a,axis=1)*206265.)
            if not ids.isdisjoint(allids):
                for i,mask in enumerate(masks):hits[i].update(ids&mask)
            d.update(json.dumps((sorted(ids),a.tolist()if a is not None else []),sort_keys=True).encode())
        for i,k in enumerate(NAMES):
            hit=bool(hits[i])or sep[i]<400.+num(shortlist_cached[i]['spread'])
            if hit:matched.append(dict(host=k,source=tag,mode=mode,sep=round(float(sep[i]),2)if np.isfinite(sep[i])else '',ids=' '.join(sorted(hits[i]))))
            result.append(dict(host=k,source=tag,mode=mode,rows=n,positions=c,sep=round(float(sep[i]),2)if np.isfinite(sep[i])else '',hit=int(hit),projection=d.hexdigest()))
    shortlist_cached=shortlist()
    for bank,f in files():
        cols=columns(f);keys=[s for s in ('target_catname','ra_deg','dec_deg','object','ra','dec','dace_query_target','target_name','tic','star_id')if s in cols]
        tag=bank+'/'+f.name
        if keys:
            d=project(f,keys)
            scan(tag,d,fields=keys)
        stem=norm(f.name.split('.')[0]);matched_id=[k for k in allids if len(k)>=5 and stem.startswith(k)and (len(k)==len(stem)or not stem[len(k)].isdigit())]
        if matched_id:raise ValueError('check file alias '+tag)
        filestat.append(dict(source=tag,projection=' '.join(keys)or 'filename and programme roster',n=len(d)if keys else ''))
    south=Path('../rv_south/protocol/protocol_and_split_lock.json')
    if dig(south)!='8a455c4aebe1c4f1b7857b3e692237ceae45ea394cb6db4f06243788d87b830e':raise ValueError('southern allocation changed')
    v=json.loads(south.read_bytes());scan('rv_south-protocol',v['targets']+v['exclusions_pre_rv'])
    for f in sorted(Path('../rv_coord/locks').glob('*.json')):scan('coord-'+f.stem,json.loads(f.read_bytes())['stars'])
    scan('IR',json.loads(Path('../rv_infrared/locks/prong2b_spirou_temporal_lock.json').read_bytes())['targets'])
    for p in ['../rv_neon/reports/carmenes_hz_candidates_all.csv','../rv_neon/reports/prong2_harps_hz_peaks.csv','../astra-exoplanets/habitable-zone/kepler/roster.csv.gz','../survey/stars.csv','../survey/hybrid/stars.csv.gz','../ffi/cohort.csv','../ffi2/roster.csv','../ttv/ngts/roster.csv','kbridge/eligible.csv','mearth/active.csv.gz','mearth/stars.csv.gz','north/tables.csv','quiet/tables.csv','pfs/hosts.csv','kpf/hosts.csv','target_list.csv','late/stars.csv','cheops/hosts.csv','cheops/rv/exposures.csv']:
        scan(p,src_rows(Path(p)))
    scan('parent-tess-extra',[dict(tic=i)for f in Path('../diagnostics').glob('m*ids.txt')for i in f.read_text().split()if i.isdigit()])
    for f in sorted(Path('../k2/design').rglob('sample.csv')):scan('k2-'+f.parent.name,src_rows(f))
    for k,tag in [('census','possible'),('c19_index','usable_metadata')]:
        f=Path('../k2/design/host_inventory')/(k+'.csv.gz')
        scan('k2-'+k,[x for x in src_rows(f)if x[tag]=='True'])
    scan('prior-RV-survey',src_rows(H/'results/rv_targets.csv'))
    prior=H/'data/rv'
    for f,keys in [('cls2','CPS _RA _DE SimbadName'),('tks16','Name'),('tks20_s','TOI TKS _RA _DE'),('tks24','TOI TKS'),('stars','name ra dec')]:
        scan('legacy-'+f,project(prior/(f+'.parquet'),keys.split()),'prior')
    d=Path('../rv_coord/data')
    for p in ['talor19_hires_stars_meta.parquet','hades_harpn_stars_meta.csv']:
        f=d/p;cols=columns(f);ids=[k for k in ['ra','dec','ra_deg','dec_deg','RAJ2000','DEJ2000','Target','SName','name','Name','_RA','_DE','ID','Star']if k in cols]
        if ids:scan(p,project(f,ids),'prior')
    write(C/'actual.csv.gz',result);write(C/'file_projections.csv.gz',filestat)
    if matched:write(C/'actual_matches.csv',matched)
    print(len(filestat),'previous files',len(result),'checks',len(matched),'hits')
    for x in matched:print(x['host'],x['source'],x['mode'],x['sep'],x['ids'][:65])
if __name__=='__main__':study()
