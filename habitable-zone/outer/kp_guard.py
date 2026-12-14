"""Project KOA count-level positions against reserved stars. No individual KPF rows."""
from kp_schema import *
from nv_guard import norm,vec,keynames
from qr_prior import records
from scipy.spatial import cKDTree
def sky(r):
    for aa,dd in [('mean_ra','mean_de'),('ra16','dec16'),('ra','dec'),('ra_deg','dec_deg'),('_RA','_DE')]:
        a=num(r.get(aa));d=num(r.get(dd))
        if np.isfinite(a+d)and 0<=a<360 and -90<=d<=90:return vec(a,d)
def src_rows(p):
    f=gzip.open(p,'rt')if str(p).endswith('.gz')else p.open()
    with f:
        for o in csv.DictReader(f):yield o
def run():
    if (P/'time_lock.json').exists():raise FileExistsError
    q=read(P/'counts.csv');coords=np.array([sky(x)for x in q]);data=[];logs=[];reasons=defaultdict(set);history=defaultdict(set)
    def check(source,rows,deny=True):
        v=[];ix=[];ident=defaultdict(set);hit=set();s=hashlib.sha256();m=0
        for j,r in enumerate(rows):
            m+=1;c=sky(r)
            if c is not None:v.append(c);ix.append(j)
            names={norm(r[k])for k in ('target_name','host','star','hostname','name','alias')if r.get(k)}
            for name in names:ident[name].add(j)
            s.update(json.dumps([sorted(names),c.tolist()if c is not None else []]).encode())
        tree=cKDTree(v)if v else None
        for k,x in enumerate(q):
            z=x['targname'];u=norm(z)
            keys={u}
            if u.isdigit():keys.update(['HD'+u,'HIP'+u])
            if u.startswith('GL'):keys.add('GJ'+u[2:])
            ids=set().union(*(ident[n]for n in keys if len(n)>=4))
            angular=tree.query_ball_point(coords[k],300./206265.)if tree is not None else []
            if not angular and not ids:continue
            hit.add(k);dist=min([np.linalg.norm(v[i]-coords[k])*206265 for i in angular],default=np.nan)
            block=reasons if deny else history
            block[k].add(source)
            data.append(dict(name=z,source=source,blocked=int(deny),nname=len(ids),nsky=len(angular),nearest=round(float(dist),3)))
        logs.append(dict(source=source,n=m,positions=len(v),matches=len(hit),blocked=int(deny),projection=s.hexdigest()))
    p=Path('../rv_south/protocol/protocol_and_split_lock.json')
    assert dig(p)=='8a455c4aebe1c4f1b7857b3e692237ceae45ea394cb6db4f06243788d87b830e'
    d=json.loads(p.read_bytes());check('southern',d['targets']+d['exclusions_pre_rv'])
    for p in sorted(Path('../k2/design').rglob('sample.csv')):check('k2_'+p.parent.name,src_rows(p))
    for name in ['../astra-exoplanets/habitable-zone/kepler/roster.csv.gz','../survey/stars.csv','../survey/hybrid/stars.csv.gz','../ffi/cohort.csv','../ffi2/roster.csv','kbridge/eligible.csv','mearth/active.csv.gz','mearth/stars.csv.gz','north/tables.csv','pfs/hosts.csv','cheops/rv/exposures.csv']:
        check(name,src_rows(Path(name)))
    targets={r['host']for r in read(Path('quiet/tables.csv'))}
    check('quiet',[x for x in read(Path('quiet/hosts.csv'))if x['host']in targets])
    # Any pre-existing unsealed or held-out KPF direction stays blocked.
    for name in ['target_list.csv','late/stars.csv','cheops/hosts.csv']:check(name,src_rows(Path(name)),False)
    for p in sorted(Path('../rv_coord/locks').glob('*.json')):check('coord_'+p.stem,json.loads(p.read_bytes())['stars'],False)
    check('infra-lock',json.loads(Path('../rv_infrared/locks/prong2b_spirou_temporal_lock.json').read_bytes())['targets'],False)
    check('neon-carm',src_rows(Path('../rv_neon/reports/carmenes_hz_candidates_all.csv')),False)
    check('active',[
      dict(name='GJ 4333',ra=350.41,dec=17.30),dict(name='TOI-1450 A',ra=286.8540627,dec=59.0866254)])
    stars=records(H/'data/rv/stars.parquet','name ra dec vmag sptype survey Teff mass_cls rad_cls')
    known=read(Path('quiet/defaults.csv.gz'))+read(Path('north/hosts.csv.gz'))
    other=records(Path('../rv_neon/data/carmenes_objects.parquet'),'name ra dec mass radius teff')
    def matches(tab):
        t=cKDTree(np.array([sky(x)for x in tab]));d,i=t.query(coords)
        return [tab[j]if dist*206265<160 else {}for dist,j in zip(d,i)]
    joins=[matches(t)for t in [known,stars,other]]
    out=[]
    for i,x in enumerate(q):
        skyname,star,carm=(j[i]for j in joins)
        fields=dict(host=skyname.get('hostname',''),tic=skyname.get('tic_id',''),star=star.get('name',''),old=star.get('survey',''),sptype=star.get('sptype',''),carm=carm.get('name',''))
        if 'TOI1450A' in {norm(y)for y in fields.values()}:reasons[i].add('denied')
        for label,(a,b,c)in {'teff':('st_teff','Teff','teff'),'mass':('st_mass','mass_cls','mass'),'radius':('st_rad','rad_cls','radius')}.items():
            fields[label]=next((num(v)for v in [skyname.get(a),star.get(b),carm.get(c)]if num(v)>0.),np.nan)
        out.append(dict(**x,**fields,excluded=' '.join(sorted(reasons[i])),prior=' '.join(sorted(history[i]))))
    write(P/'guard.csv',data);write(P/'sources.csv',logs);write(P/'pool.csv',out)
    print(len(q),'raw',sum(bool(x['excluded'])for x in out),'blocked')
    live=[x for x in out if not x['excluded']and int(x['n'])>=35 and(num(x['teff'])<5300 or num(x['mass'])<.9)]
    print('cool hosts',[(x['targname'],x['n'],x['teff'],x['star'])for x in live])
if __name__=='__main__':run()
