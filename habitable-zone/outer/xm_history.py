"""Additional no-time stellar identity projections across old RV products and reference sets."""
from xm_guard import *
from hx_audit import tables
CHOSEN=['GJ 3512','GJ 463','GJ 9773','TOI-1266','Gliese 12','LHS 3154','TOI-1685','TOI-1468','TOI-1759']
def refs():
    yield from tables()
    for f in ['tks20_s.parquet','stars.parquet']:
        yield 'prior',H/'data/rv'/f
    for parent in [Path('north'),Path('quiet'),Path('infr'),Path('pfs'),Path('cheops/rv')]:
        for f in sorted(parent.glob('*.csv')):
            if f.stem in ('parts','targets','tables','fits','hosts','exposures','observed','inventory','trial','controls','roles'):yield 'local-'+parent.name,f
    for rc in ['ep1','ep2']:
        for f in sorted((Path('../rv_neid/data')/rc).glob('cl*.csv')):yield 'rv_neid-'+rc,f
def subset():
    v=[q for q in read(XM/'stars.csv')if q['hostname']in CHOSEN]
    for t in v:
        if t['hostname']=='Gliese 12':t['aliases']+='|G 32-5|G 032-005|G 32-05'
    return v
def main():
    if (XM/'time_lock.json').exists():raise RuntimeError('sealed')
    pa.set_cpu_count(1);pa.set_io_thread_count(1)
    v=subset()
    by=defaultdict(set)
    for j,t in enumerate(v):
        z=labels_only(t)|{idstring(k) for k in t['aliases'].split('|')+[t['hd_name'],t['hip_name']] if k}|{'TIC'+t['tic'],'GAIADR3'+t['source_id']}
        for w in z:by[w].add(j)
    if any(len(z)>1 for z in by.values()):raise ValueError('ambiguous')
    xyz=np.vstack([[move(num(t['ra']),num(t['dec']),num(t['sy_pmra']),num(t['sy_pmdec']),yr+2016.-anchor)for t in v]for anchor in [2000.,2016.]for yr in EPOCHS])
    review=[];hits=[];identified=[]
    for ix,(tag,f) in enumerate(refs()):
        name=tag+'/'+f.name
        cols=[k for k in NAMES+POSNS+['drsobjn','host','objname','target_key','ticid','TargetName']if k in columns(f)]
        rows=fieldlist(f,cols)if cols else[]
        h=hashlib.sha256()
        seen=defaultdict(set);aliases_by=defaultdict(set);pts=[];index=[]
        for i,r in enumerate(rows):
            h.update(json.dumps(r,sort_keys=True,default=str).encode())
            raw=labels_only(r)|{idstring(str(r[k]))for k in ('drsobjn','host','objname','target_key','TargetName')if r.get(k)}
            for w in raw:
                for j in by.get(w,[]):seen[j].add(i);aliases_by[j].add(w)
            q=coords(r)
            if q is not None:
                ps=track(r,q)if r.get('pmra') or r.get('pmdec') else [q]
                pts.extend(ps);index.extend([i]*len(ps))
        d=np.full(len(v),np.inf)
        if pts:
            tree=cKDTree(pts);d=tree.query(xyz)[0].reshape(-1,len(v)).min(axis=0)*206264.806
            for j,ss in enumerate(tree.query_ball_point(xyz,400./206264.806)):
                if ss:seen[j%len(v)].update(index[i] for i in ss)
        mask=idstring(f.stem)
        for w,sv in by.items():
            if len(w)>=4 and mask.startswith(w)and (len(mask)==len(w)or not mask[len(w)].isdigit()):
                for j in sv:aliases_by[j].add(w);seen.setdefault(j,set())
        for j,ss in sorted(seen.items()):
            hits.append(dict(host=v[j]['hostname'],source=name,n=len(ss),sep=round(d[j],3)if np.isfinite(d[j])else'',labels=' '.join(sorted(aliases_by[j]))))
            for k in sorted(set(cols)&{'target_catname','target_name','object','star_id','carmenes_id','CPS','SName','Target','name','main_id_simbad','drsobjn','host','hostname','Name','TKS','Star','dace_query_target'}):
                c=Counter(str(rows[i].get(k,''))for i in ss)
                for u,n in sorted(c.items()):identified.append(dict(host=v[j]['hostname'],source=name,key=k,label=u,n=n))
        review.append(dict(source=name,fields=' '.join(cols),rows=len(rows),n=len(pts),matches=len(seen),hash=h.hexdigest()))
        if (ix+1)%250==0:print(ix+1,name,len(hits),flush=True)
    write(XM/'history.csv.gz',review);write(XM/'hits.csv',hits);write(XM/'aliases.csv',identified)
    print('identity products',len(review),'hits',len(hits))
    for t in v:print(t['hostname'],' '.join(k['source'].split('/')[-1]+':'+str(k['n'])for k in hits if k['host']==t['hostname']))
if __name__=='__main__':main()
