"""Search identifier and pointing projections for conflicts. No individual dates or velocities."""
from uv_names import *
from co_safety import files,columns,project as fieldlist
from nr_guard import ids
from collections import Counter
def registered():
    hosts=read(UV/'scope.csv')
    if [t['target_name']for t in hosts]!=SET:raise ValueError('prior host register changed')
    return hosts
def crossmatch():
    check();pa.set_cpu_count(1);pa.set_io_thread_count(1)
    a=registered()
    vs=[set(idstring(k)for k in x['aliases'].split('|'))|ids(x)|{idstring(x['target_name']),idstring(x['label']),idstring(x['alias'])}for x in a]
    vs=[{k for k in v if len(k)>=4} for v in vs]
    assert all(not (vs[j]&v)for i,v in enumerate(vs)for j in range(i))
    loc=np.vstack([np.array([pos(x,e)for x in a])for e in (2000.,2007.,2016.,2027.)]);n=len(a)
    logs=[];matches=[]
    def audit(f,tag,wanted):
        flds=columns(f);keys=[k for k in wanted if k in flds]
        rows=fieldlist(f,keys)if keys else [];allids=set();pts=[]
        for row in rows:
            allids.update(ids(row));allids.update({idstring(str(row[x]))for x in keys if not x.startswith(('ra','dec','s_ra','s_dec'))})
            q=sky(row)
            if q is None and 's_ra'in row:q=sky(dict(ra=row.get('s_ra'),dec=row.get('s_dec')))
            if q is not None:pts.append(q)
        mask=idstring(f.stem);sep=cKDTree(pts).query(loc)[0].reshape(4,n).min(axis=0)*206265. if pts else np.full(n,np.inf)
        named=0
        for i,x in enumerate(a):
            hits=vs[i]&allids
            alias={k for k in vs[i]if len(k)>=5 and mask.startswith(k)and (len(mask)==len(k)or not mask[len(k)].isdigit())}
            if f.stem.split('.')[0]in x['all_tics'].split():alias.add(f.stem.split('.')[0])
            if not hits and not alias and sep[i]>400.:continue
            matches.append(dict(id=x['id'],target_name=x['target_name'],origin=tag,sep=round(sep[i],2),matched=' '.join(sorted(hits|alias))));named+=1
        logs.append(dict(origin=tag,keys=' '.join(keys),n=len(rows),npts=len(pts),closest=round(float(min(sep)),2),hits=named,digest=sha(json.dumps(rows,default=str,sort_keys=True).encode())))
    ks='target_catname ra_deg dec_deg object ra dec dace_query_target target_name tic star_id target source_id gaia_dr3_id target_id name target_norm spirou_target carmenes_id TIC tic_id s_ra s_dec'.split()
    for name,f in files():audit(f,name+'/'+f.name,ks)
    bank=H/'results/rv_search'
    for tag,keys in [('forecast/targets.csv','tic harps_name cls_name ra16 dec16'),('forecast/metadata.csv','tic instrument_name target_name s_ra s_dec'),('later_count.csv','tic')]:
        audit(bank/tag,'previous-'+tag,keys.split())
    for f in sorted((bank/'tests').glob('*.parquet')):audit(f,'prior-test/'+f.name,['tic'])
    for tag in ['talor19_hires_stars_meta.parquet','hades_harpn_stars_meta.csv']:
        audit(Path('../rv_coord/data')/tag,'coord/'+tag,ks+'RAJ2000 DEJ2000 Target SName Name _RA _DE ID Star'.split())
    write(UV/'files.csv.gz',logs)
    if matches:write(UV/'conflicts.csv',matches)
    print(len(logs),'files',len(matches),'possible prior exposures')
    for r in matches[:40]:print(r['id'],r['origin'],r['sep'],r['matched'][:40])
def targets():
    check();hosts=registered();n=len(hosts);loc=np.vstack([np.array([pos(x,e)for x in hosts])for e in (2000.,2007.,2016.,2027.)]);tree=cKDTree(loc)
    ls=[];logs=[]
    for bank,fields in [('harps','main_id_simbad tel_targ_alpha tel_targ_delta'),('rvbank2/table4','Target RAJ2000 DEJ2000'),('cls2','CPS _RA _DE')]:
        names=fields.split();f=H/'data/rv'/(bank+'.parquet');t=pq.read_table(f,columns=names,use_threads=False)
        ra,dec=(t[k].to_numpy(zero_copy_only=False).astype(float)for k in names[1:])
        valid=np.flatnonzero(np.isfinite(ra+dec));d,j=tree.query(vec(ra[valid],dec[valid]));sel=valid[d*206265.<200.]
        assn=j[d*206265.<200.]%n;delta=d[d*206265.<200.]*206265.;seg=t.take(pa.array(list(map(int,sel)),type=pa.int64())).to_pylist()
        logs.append(dict(bank=bank,columns=fields,count=len(t),close=len(sel),projection=sha(json.dumps(seg,default=str,sort_keys=True).encode())))
        labels=t[names[0]].to_pylist();cnt=Counter(labels)
        for k in range(n):
            chosen=[(labels[i],dist0)for i,idx,dist0 in zip(sel,assn,delta)if k==idx]
            for key in sorted({v[0]for v in chosen},key=str):
                v=[v[1]for v in chosen if v[0]==key]
                ls.append(dict(id=hosts[k]['id'],target_name=hosts[k]['target_name'],bank=bank,match=key,close=len(v),total=cnt[key],min=round(min(v),3),max=round(max(v),3)))
    write(UV/'ids.csv',ls);write(UV/'prior_fields.csv',logs)
    for t in ls:print(t['id'],t['bank'],t['match'],t['close'],t['total'],t['max'])
if __name__=='__main__':targets();crossmatch()
