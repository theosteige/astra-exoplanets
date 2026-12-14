"""Position, product-source and alias-only audit. No per-exposure dates or science fields."""
from nr_public import *
from co_safety import columns,files,project
from nr_guard import ids
def banks():
    base=H/'data/rv'
    return [('harps',base/'harps.parquet','tel_targ_alpha','tel_targ_delta'),('rvbank2/table4',base/'rvbank2/table4.parquet','RAJ2000','DEJ2000')]
def static():
    lock();pa.set_cpu_count(1)
    a=selected();coords=np.array([pos(x,2016.)for x in a]);tree=cKDTree(coords)
    names=[set(idstring(k)for k in x['aliases'].split('|'))|ids(x)|{idstring(x['target_name'])}for x in a];names=[{k for k in v if len(k)>=4}for v in names]
    for i,t in enumerate(a):
        for q in read(N/'cones.csv'):
            if q['central']==t['target_name']:names[i].add(idstring(q['target_name']))
    assert all(not (names[j]&v)for i,v in enumerate(names)for j in range(i))
    labels={};deltas=[]
    for bank,f,k1,k2 in banks():
        data=pq.read_table(f,columns=[k1,k2],use_threads=False)
        aa,dd=(data[k].to_numpy(zero_copy_only=False).astype(float)for k in [k1,k2])
        valid=np.flatnonzero(np.isfinite(aa+dd));d,j=tree.query(vec(aa[valid],dd[valid]))
        hits=np.bincount(j[d*206265.<180.],minlength=len(a))
        for i,z in enumerate(a):
            deltas.append(dict(bank=bank,target=z['target_name'],rows=len(data),nearby=int(hits[i]),keys=k1+' '+k2,projection=sha(np.column_stack([aa,dd]).astype('<f8').tobytes())))
    write(N/'legacy.csv',deltas)
    logs=[];conflicts=[]
    for name,f in files():
        fields=columns(f);keys=[k for k in ('target_catname','ra_deg','dec_deg','object','ra','dec','dace_query_target','target_name','tic','star_id','target','source_id','gaia_dr3_id','target_id','name','target_norm','spirou_target','carmenes_id','TIC','tic_id','s_ra','s_dec')if k in fields]
        tag=name+'/'+f.name;data=project(f,keys)if keys else [];allids=set();pts=[]
        for row in data:
            allids.update(ids(row));allids.update({idstring(str(row[x]))for x in keys if not x.startswith(('ra','dec','s_ra','s_dec'))})
            q=sky(row)
            if q is None and 's_ra'in row:q=sky(dict(ra=row.get('s_ra'),dec=row.get('s_dec')))
            if q is not None:pts.append(q)
        mask=idstring(f.stem)
        sep=cKDTree(pts).query(coords)[0]*206265. if pts else np.full(len(coords),np.inf)
        named=0
        for i,x in enumerate(a):
            matches=names[i]&allids
            filehit={k for k in names[i]if len(k)>=5 and mask.startswith(k)and (len(mask)==len(k)or not mask[len(k)].isdigit())}
            if f.stem.split('.')[0]in x['all_tics'].split():filehit.add(f.stem.split('.')[0])
            if not matches and not filehit and sep[i]>400.:continue
            conflicts.append(dict(target=x['target_name'],origin=tag,sep=round(sep[i],2),matched=' '.join(sorted(matches|filehit))));named+=1
        logs.append(dict(origin=tag,keys=' '.join(keys),n=len(data),npts=len(pts),closest=round(float(min(sep)),2),hits=named,digest=sha(json.dumps(data,default=str,sort_keys=True).encode())))
    write(N/'files.csv.gz',logs)
    if conflicts:write(N/'conflicts.csv',conflicts)
    south=Path('../rv_south/protocol/protocol_and_split_lock.json');v=raw(south)
    if dig(south)!='8a455c4aebe1c4f1b7857b3e692237ceae45ea394cb6db4f06243788d87b830e':raise ValueError('southern registration')
    dropped=[x for x in v['exclusions_pre_rv']if x['target_name']in LIST]
    if len(dropped)!=len(LIST)or set(LIST)&{x['target_name']for x in v['targets']}:raise ValueError('prior overlap')
    write(N/'southern.csv',dropped)
    print('prior catalogue',[(r['target'],r['bank'],r['nearby'])for r in deltas])
    print('metadata files',len(logs),'potential matches',conflicts[:6])
if __name__=='__main__':static()
