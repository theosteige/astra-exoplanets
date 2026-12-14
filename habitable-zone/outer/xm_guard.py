"""No per-epoch observations. Match stellar identifiers, sky positions and directions only."""
from sj_guard import *
from xm_reg import XM
def extras():
    yield 'XG',read('outerrv/roles.csv')
    yield 'IH',read('innerhosts/roles.csv')
    yield 'SJ',read('spjoint/stars.csv')
    yield 'K2-fill',read('../k2/tmp/fill/ten.csv')
    yield 'GJ687',[dict(tic=233193964,ra=264.1041731,dec=68.3336741,pmra=-320.67,pmdec=-1269.9)]
    for label in ['resonance/metadata','interior/design','interior/potential_controls']:
        p=Path('../ttv/'+label+'.csv')
        keep=[k for k in NAMES+POSNS if k in columns(p)]
        yield 'Kepler-'+label,fieldlist(p,keep)
    for label in ['quiet/hosts','north/tables','quiet/tables','joint725/targets','outerrv/hosts']:
        p=Path(label+'.csv')
        if not p.exists():continue
        keep=[k for k in NAMES+POSNS if k in columns(p)]
        yield 'inventory-'+label,fieldlist(p,keep)
    p=Path('../rv_neon/data/carmenes_objects.parquet')
    yield 'full-DR1-catalog',pq.read_table(p,columns=['carmenes_id','name','ra','dec'],use_threads=False).to_pylist()
def verify():
    if (XM/'time_lock.json').exists():raise RuntimeError('locked')
    pa.set_cpu_count(1);pa.set_io_thread_count(1)
    a=read(XM/'stars.csv')
    tags=[labels_only(t)|{idstring(k) for k in t['aliases'].split('|')+[t['hd_name'],t['hip_name']] if k}|{'TIC'+t['tic'],'GAIADR3'+t['source_id']}for t in a]
    xyz=np.vstack([[move(num(t['ra']),num(t['dec']),num(t['sy_pmra']),num(t['sy_pmdec']),yr+2016.-anchor)for t in a]for anchor in [2000.,2016.]for yr in EPOCHS])
    if not np.isfinite(xyz).all():raise ValueError('sky')
    guard=[];hits=[]
    def cross(source,rows):
        labels=set();pts=[];n=0;h=hashlib.sha256()
        for x in rows:
            v=labels_only(x);p=coords(x);ps=track(x,p)if p is not None else[]
            labels.update(v);pts.extend(ps);n+=1;h.update(json.dumps([sorted(v),[j.tolist()for j in ps]]).encode())
        d=cKDTree(pts).query(xyz)[0].reshape(-1,len(a)).min(axis=0)*206264.806 if pts else np.full(len(a),np.inf)
        count=0
        for i,t in enumerate(a):
            shared=labels&tags[i]
            if not shared and d[i]>400.:continue
            hits.append(dict(name=t['hostname'],source=source,sep=round(d[i],4)if np.isfinite(d[i])else'',aliases=' '.join(sorted(shared))));count+=1
        guard.append(dict(source=source,n=n,locations=len(pts),matches=count,projected=h.hexdigest()))
        if len(guard)%50==0:print('processed',len(guard),source,len(hits),flush=True)
    for q,rows in programmes():
        if q not in OMIT:cross(q,rows)
    for q,rows in additional():cross(q,rows)
    for q,rows in extras():cross(q,rows)
    required={'K2-imaged','K2-drift','K2-singlefold','south','neid','K2-blocked','K2-latek','FFI-ridge','prior-file-prep','new-../ttv/ffi_footprint.csv','K2-fill','XG','GJ687','SJ','Kepler-interior/design','Kepler-resonance/metadata','full-DR1-catalog'}
    if not required<={z['source']for z in guard}:raise ValueError(required-{z['source']for z in guard})
    write(XM/'guard.csv',guard);write(XM/'intersections.csv',hits)
    print(len(guard),'registries',len(hits),'star/registry overlaps')
    for t in a:print(t['hostname'],' '.join(z['source']for z in hits if z['name']==t['hostname']))
if __name__=='__main__':verify()
