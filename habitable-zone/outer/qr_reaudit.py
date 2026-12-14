"""Independent ID and timestamp overlap checks in all current local RV programs."""
from qr_prior import records,project,pq,vec
from qr_window import *
def norm(s):return re.sub(r'[^0-9A-Z]','',str(s).upper())
def fields(p,allow):
    if p.suffix=='.csv':
        with p.open()as f:names=next(f).strip().split(',')
        if not any(x in allow for x in names):return []
        return project(p,allow)
    if p.suffix=='.parquet':
        c=[x for x in pq.read_schema(p).names if x in allow]
        if c:return records(p,' '.join(c))
    return []
def run():
    p=Q/'reaudit.json'
    if p.is_file()or (Q/'allocation.json').exists():raise FileExistsError
    hosts=CAND[:3];meta=inputs();claims=json.loads((Q/'public'/'claims.json').read_bytes())
    v=np.array([vec(num(meta[h]['ra']),num(meta[h]['dec']))for h in hosts])
    aliases={h:{norm(x)for x in claims[h]['host'].split(', ')}for h in hosts}
    for h,x in zip(hosts,[['G 203-42','J17033+514','Gl 3988'],['J11509+483','Gl 1151'],['Gl 725 B','GJ 725 B','HD 173740','J18427+596N','J18427+596S','HIP 91772','Struve 2398']]):
        aliases[h].update(norm(z)for z in x)
    # Enforce 300 arcsec on both independent star catalogues, the full HADES, DACE and Tal-Or inventories.
    checks=[];carm={};other=[]
    for f,cols,ra,de,name in [
      ('rv_neon/data/carmenes_objects.parquet','name carmenes_id ra dec','ra','dec','carmenes_id'),
      ('rv_coord/data/dace_harpn_meta.parquet','target_name ra_deg dec_deg obs_start_mjd','ra_deg','dec_deg','target_name'),
      ('rv_coord/data/hades_stellar_params.parquet','Target ra dec','ra','dec','Target'),
      ('rv_coord/data/talor19_hires_stars_meta.parquet','Name ra dec','ra','dec','Name')]:
        r=records(Path('..')/f,cols)
        pts=vec(np.array([num(x[ra])for x in r]),np.array([num(x[de])for x in r]))
        for k,host in enumerate(hosts):
            sep=np.linalg.norm(pts-v[k],axis=1)*206265.
            ids=[r[j][name].strip()for j in np.flatnonzero(sep<=300)]
            if name=='carmenes_id':carm.update({z:host for z in ids})
            elif name!='Name' and ids:raise ValueError('new inventory conflict')
            if any(norm(z)not in aliases[host]for z in ids):raise ValueError('unresolved alias')
            checks.append(dict(path=f,host=host,count=len(r),fields=cols,matches=ids,min_sep_arcsec=round(float(np.nanmin(sep)),2)))
    h0=read(Q/'historical.csv.gz');banks=defaultdict(list)
    car=records(Path('../rv_neon/data/carmenes_rvs.parquet'),'object bjd')
    for z in car:
        if z['object']in carm:banks[carm[z['object']]].append(num(z['bjd']))
    receipts=[];matches=[]
    for projectname in ['rv_neon','rv_coord','rv_infrared','rv_south']:
        root=Path('..')/projectname/'data'
        paths=sorted(f for f in root.rglob('*')if f.suffix in ('.csv','.parquet')and(f.parent!=root or projectname=='rv_infrared'))
        for f in paths:
            # Project identity only on unrelated targets. Only read dates on known shared directions.
            vals=fields(f,['target_catname','dace_query_target','drsobjn','object','ra','dec','instrument','dp_id','instrument_name'])
            names={norm(y)for x in vals for k,y in x.items()if k in ('target_catname','dace_query_target','drsobjn','object')and y}
            hits={h for h in hosts if names&aliases[h]or any(key in norm(f.stem)for key in aliases[h])}
            if vals and 'ra'in vals[0]and 'dec'in vals[0]:
                pts=vec(np.array([num(x.get('ra'))for x in vals]),np.array([num(x.get('dec'))for x in vals]))
                hits.update(h for h,c in zip(hosts,v)if np.any(pts@c>np.cos(300/206265.)))
            receipts.append(dict(path=str(f.relative_to(Path('..'))),labels=sorted(names),directions=sorted(hits),identity_rows=len(vals)))
            if hits:
                if projectname!='rv_infrared' or hits!={'Gl 725 A'}:raise ValueError(f.name)
                rows=fields(f,['bjd']);matches.append(dict(path=str(f.relative_to(Path('..'))),timestamps=len(rows)))
                banks['Gl 725 A'].extend(num(y['bjd'])for y in rows)
    props=read(Q/'parts.csv');tests=[]
    for h in hosts:
        used=np.array([num(x['bjd_proxy'])for x in h0 if x['host']==h])
        fresh=sorted(banks[h]);prev=sorted(num(x['bjd_proxy'])for x in h0 if x['host']==h and x['source']in ('infrared-725AB','neon'))
        assert len(prev)==len(fresh) and np.max(abs(np.array(prev)-fresh))<1.e-8
        tr,te=(np.array([num(x['time_jd'])for x in props if x['host']==h and x['role']==part])for part in ('discovery','reserve'))
        dr=np.min(abs(tr[:,None]-used));dt=np.min(abs(te[:,None]-used));gap=np.min(abs(tr[:,None]-te))
        assert min(dr,dt)>.6 and gap>.55
        tests.append(dict(host=h,prior=len(used),carm_spirou=len(fresh),discovery=len(tr),reserve=len(te),min_d_prior_days=dr,min_r_prior_days=dt,min_d_r_days=gap))
    out=dict(utc=now(),aliases={k:sorted(a)for k,a in aliases.items()},catalogues=checks,files=receipts,shared=matches,tests=tests)
    print('catalogues',len(checks),'files',len(receipts),'shared',len(matches),'tests',tests)
    jwrite(p,out)
if __name__=='__main__':run()
