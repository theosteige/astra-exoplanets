"""Alias, position and reservation projections. Only static labels, positions, counts."""
from hx_match import *
from nr_guard import track
YEARS=(1997.,2000.,2004.,2008.,2016.,2023.,2027.)
NAMES='target_catname object dace_query_target target_name tic star_id target source_id gaia_dr3_id target_id name target_norm spirou_target carmenes_id TIC tic_id Target SName Name ID Star harps_name cls_name main_id main_id_simbad tel_object CPS SimbadName TKS TOI key star harps_main_id eso_target dace_target nea_hostname exofop_tic gaia_source_id best_name simbad_id tid Gaia GaiaDR3 tic2 hostname KIC'.split()
POSNS='ra_deg dec_deg ra dec ra16 dec16 s_ra s_dec _RA _DE tel_targ_alpha tel_targ_delta RAJ2000 DEJ2000 pmra pmdec'.split()
def aliases(t):
    v={idstring(k)for k in t.get('aliases','').split('|')}|ids(t)|{idstring(t.get(k,''))for k in ('target_name','simbad','cls_name','harps_name','t19_name','main_id')}
    v.update('TIC'+i for i in t.get('all_tics','').split());v.update('GAIADR3'+k for k in t['source_id'].split())
    return {s for s in v if len(s)>=4 and not s.isdigit()}
def labels_only(r):
    v=ids(r)
    if r.get('GaiaDR3'):v.add('GAIADR3'+str(r['GaiaDR3']))
    if r.get('TOI'):v.add('TOI'+str(r['TOI']).split('.')[0])
    v.update(idstring(str(r[k]))for k in NAMES if r.get(k))
    return {s for s in v if len(s)>3 and not s.isdigit()}
def coords(r):
    x=sky(r)
    if x is None:
        for ra,dec in [('s_ra','s_dec'),('tel_targ_alpha','tel_targ_delta'),('RAJ2000','DEJ2000')]:
            x=sky(dict(ra=r.get(ra),dec=r.get(dec)))
            if x is not None:break
    return x
def programs():
    for p in ['../astra-exoplanets/habitable-zone/revisit/allocation.csv.gz','../ttv/resolved/identities.csv','../ttv/short/metadata.csv','../ttv/resolved/metadata.csv','../ttv/horizons/stars.csv.gz','../astra-exoplanets/habitable-zone/kepler/roster.csv.gz','../ffi/cohort.csv','../ffi2/roster.csv']:
        yield 'res',Path(p)
    for p in sorted(Path('../ttv').glob('*/roster.csv')):yield 'res',p
    for name,expected in [('extended19','7c9f5e65d3ac8cfa4672c025af84502e1c614884861392adb308edb3bafe4e5d'),('unused19','80850e55717f299a398322ace79d752e9213f078d802b215194c25a825cb1215')]:
        f=Path('../k2/design')/name/'sample.csv'
        if dig(f)!=expected:raise ValueError(str(f))
        yield 'res',f
def tables():
    yield from files()
    bank=H/'results/rv_search'
    for tag in ['forecast/targets.csv','forecast/metadata.csv','later_count.csv']:yield 'previous-'+tag,bank/tag
    for f in sorted((bank/'tests').glob('*.parquet')):yield 'prior-test',f
    for bank in ['rv_neon','rv_coord','rv_infrared']:
        for f in sorted((Path('..')/bank/'data').glob('*')):
            if f.suffix in ('.parquet','.csv'):yield bank+'-top',f
    for tag in ['tks20','tks16','tks24','cls6','cls2','rvbank2/table4','harps']:yield 'legacy-'+tag,H/'data/rv'/(tag+'.parquet')
def audit():
    check();a=read(HXR/'priority.csv');n=len(a);v=[aliases(t)for t in a]
    if any(v[i]&v[j]for i in range(n)for j in range(i)):raise ValueError('ambiguous alias')
    loc=np.vstack([np.array([pos(t,e)for t in a])for e in YEARS]);logs=[];matched=[];which=[]
    def scan(tag,rows,keys,mask=''):
        allnames=set();pts=[];refs=[];hh=hashlib.sha256();hits=0
        names=[set()for t in a];by=defaultdict(set)
        for j,w in enumerate(v):
            for k in w:by[k].add(j)
        for i,r in enumerate(rows):
            rr={k:r[k]for k in keys if k in r}
            hh.update(json.dumps(rr,sort_keys=True,default=str).encode())
            labels=labels_only(rr);allnames.update(labels)
            for k in labels:
                for j in by.get(k,()):names[j].add(i)
            c=coords(rr)
            if c is not None:
                path=track(rr,c)if 'pmra'in rr else[c];pts.extend(path);refs.extend([i]*len(path))
        sep=np.full(n,np.inf);close=[set()for t in a]
        if pts:
            tree=cKDTree(pts);sep=tree.query(loc)[0].reshape(len(YEARS),n).min(axis=0)*206265.
            for j,near in enumerate(tree.query_ball_point(loc,400./206265.)):close[j%n].update(refs[int(i)]for i in near)
        for j,t in enumerate(a):
            common=allnames&v[j];fname={s for s in v[j]if len(s)>=5 and mask.startswith(s)and (len(mask)==len(s)or not mask[len(s)].isdigit())}
            if not common and not fname and not close[j]:continue
            ix=names[j]|close[j];hits+=1
            matched.append(dict(id=t['id'],name=t['target_name'],source=tag,alias_count=len(names[j]),pos_count=len(close[j]),n=len(ix),sep=round(float(sep[j]),4),ids=' '.join(sorted(common|fname))))
            for k in set(keys)&{'main_id_simbad','target_catname','Target','CPS','SName','Name','target_name','TKS','object','star_id'}:
                vals=Counter(str(rows[i].get(k,''))for i in ix)
                for value,count in sorted(vals.items()):which.append(dict(id=t['id'],name=t['target_name'],source=tag,key=k,label=value,count=count))
        logs.append(dict(source=tag,rows=len(rows),points=len(pts),closest=round(float(min(sep)),3),fields=' '.join(keys),hits=hits,projection=hh.hexdigest()))
    for scope,f in list(programs())+list(tables()):
        tag=(str(f).removeprefix('../')if scope=='res'else scope+'/'+f.name)
        keys=[k for k in (NAMES+POSNS)if k in columns(f)]
        rows=fieldlist(f,keys)if keys else[]
        scan(tag,rows,keys,idstring(f.stem))
    for group in ['rv_neon','rv_coord','rv_infrared']:
        for f in sorted((Path('..')/group/'predictions').glob('frozen*.json')):
            rows=raw(f)['predictions'];keys=[k for k in NAMES+POSNS if any(k in r for r in rows)]
            scan(group+'-pred/'+f.name,rows,keys)
    for group in ['rv_south','rv_neid']:
        f=Path('..')/group/'protocol/protocol_and_split_lock.json';d=raw(f)
        for key,rows in [('targets',d['targets']),('excluded',d.get('exclusions_pre_rv',d.get('pre_rv_exclusions')))]:
            keys=[k for k in NAMES+POSNS if any(k in r for r in rows)];scan(group+'-'+key,rows,keys)
    write(HXR/'audit.csv.gz',logs);write(HXR/'conflicts.csv',matched);write(HXR/'known_ids.csv',which)
    print('catalogues, matches, labels',len(logs),len(matched),len(which))
    for r in matched:
        if r['name']in ('GJ3470','HIP1532'):print(r['name'],r['source'],r['n'],r['ids'][:45])
if __name__=='__main__':audit()
