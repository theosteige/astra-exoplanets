"""Guard reserved directions and project previously inspected instrument times only."""
from kp_hosts import *
from nv_guard import locate,keynames,vec
F=P
from qr_prior import records,project
from scipy.spatial import cKDTree
def run():
    if (F/'time_lock.json').exists():raise FileExistsError
    s=read(F/'hosts.csv')
    keys=[x['host']for x in s];pt=np.array([locate(x)for x in s])
    names=[{norm('HD'+x['label']) if x['label'].isdigit()else norm(x['label']),norm(x['host']),norm(x['tic'])}-{''}for x in s]
    names[3].update(('GL411','GJ411','HD95735','LALANDE21185','J11033+359','HIP54035'))
    names[5].update(('GL3929','G18018'))

    cats=[];earlier=[];match=[];exposures=[];blocked=set()
    def check(tag,q,track=False,fields='',block=False):
        rec=[];coords=[];index=[];lut=defaultdict(set)
        for j,x in enumerate(q):
            ns=keynames(x)
            for n in ns:lut[n].add(j)
            p=locate(x)
            if p is not None and np.isfinite(p).all():coords.append(p);index.append(j)
            rec.append((sorted(ns),p.tolist()if p is not None else None))
        tree=cKDTree(coords)if coords else None
        hits=[]
        for h in range(len(s)):
            z=set().union(*(lut[n]for n in names[h]))
            if tree is not None:z.update(index[j]for j in tree.query_ball_point(pt[h],(400. if block else 300.)/206265.))
            for j in sorted(z):
                rr=rec[j];d=round(float(np.linalg.norm(np.array(rr[1])-pt[h])*206265),3)if rr[1]else ''
                match.append(dict(host=keys[h],source=tag,sep=d,match=' '.join(rr[0]),block=int(block)))
                if block:blocked.add(keys[h])
                hits.append((keys[h],q[j]))
        cats.append(dict(source=tag,rows=len(q),matches=len(hits),fields=fields,digest=sha(json.dumps(rec,sort_keys=True).encode())))
        return hits
    def positions(path,fields,tag,ra='ra',dec='dec'):
        data=records(path,fields)
        for x in data:x['ra']=x[ra];x['dec']=x[dec]
        return check(tag,data,fields=fields)
    def emit(h,label,t):
        if 2440000.<t<2462000.:earlier.append(dict(host=h,bank=label,jd=round(t,9)))
    # Only the protocol, never any data or catalog from the active southern program.
    path=Path('../rv_south/protocol/protocol_and_split_lock.json')
    assert dig(path)=='8a455c4aebe1c4f1b7857b3e692237ceae45ea394cb6db4f06243788d87b830e'
    data=json.loads(path.read_bytes());check('south-protocol',data['targets']+data['exclusions_pre_rv'],block=True)
    for p in sorted(Path('../k2/design').rglob('sample.csv')):
        check('k2-'+p.parent.name,read(p),block=True)
    for p in ('north/tables.csv','quiet/tables.csv','pfs/hosts.csv','cheops/rv/exposures.csv'):check(p,read(p),block=True)
    for p in ('../astra-exoplanets/habitable-zone/kepler/roster.csv.gz','../survey/stars.csv','../survey/hybrid/stars.csv.gz','../ffi/cohort.csv','../ffi2/roster.csv','kbridge/eligible.csv','mearth/active.csv.gz','mearth/stars.csv.gz'):
        a=read(Path(p))
        for z in a:
            if 'ra16'in z:z['ra']=z['ra16'];z['dec']=z['dec16']
        check(p,a,block=True)
        del a
    for p in sorted(Path('../rv_coord/locks').glob('*.json')):
        check('coord-'+p.stem,json.loads(p.read_bytes())['stars'])
    check('infrared-lock',json.loads(Path('../rv_infrared/locks/prong2b_spirou_temporal_lock.json').read_bytes())['targets'])
    for p in sorted(Path('../rv_neon/reports').glob('*hz*csv')):
        if p.name in ['carmenes_hz_candidates_all.csv','prong2_harps_hz_peaks.csv']:check('neon-'+p.stem,read(p))
    root=H/'data/rv'
    for f,fields in [('stars','name ra dec survey'),('tks16','Name'),('tks20_s','TOI TKS _RA _DE'),('tks24','TOI TKS')]:
        check('historic-'+f,records(root/(f+'.parquet'),fields),fields=fields)
    for f,fields in [('tks16','Name BJD Tel'),('tks20','TKS BJD Inst'),('tks24','TOI TKS BJD Inst')]:
        for x in records(root/(f+'.parquet'),fields):
            ns=keynames(x)
            for i,h in enumerate(keys):
                if not names[i]&ns:continue
                t=num(x['BJD'])
                if 44000<t<63000:t+=2400000.
                if t<2400000:raise ValueError('TKS epoch')
                emit(h,f+'-'+str(x.get('Inst',x.get('Tel'))),t)
    cps={x['CPS']:k for k,x in positions(root/'cls2.parquet','_RA _DE CPS','CLS','_RA','_DE')}
    for x in records(root/'cls6.parquet','CPS Inst BJD'):
        if x['CPS']in cps:emit(cps[x['CPS']],'CLS-'+x['Inst'],num(x['BJD']))
    for f,fields,ra,dec,label in [('harps','tel_targ_alpha tel_targ_delta drs_bjd mjd_obs','tel_targ_alpha','tel_targ_delta','HARPS'),('rvbank2/table4','RAJ2000 DEJ2000 BJD','RAJ2000','DEJ2000','RVbank')]:
        data=records(root/(f+'.parquet'),fields)
        xyz=vec(np.array([num(r[ra])for r in data]),np.array([num(r[dec])for r in data]))
        for h in range(len(s)):
            for j in np.flatnonzero(xyz@pt[h]>np.cos(300./206265.)):
                z=data[j];t=num(z.get('BJD',z.get('drs_bjd')))
                emit(keys[h],label,t if t>2440000 else num(z.get('mjd_obs'))+2400000.5)
        cats.append(dict(source=f,rows=len(data),matches=sum(x['bank']==label for x in earlier),fields=fields,digest=sha(json.dumps([x for x in earlier if x['bank']==label],sort_keys=True).encode())))
    base=Path('../rv_neon/data')
    car={x['carmenes_id']:k for k,x in positions(base/'carmenes_objects.parquet','name carmenes_id ra dec','carmenes')}
    for x in records(base/'carmenes_rvs.parquet','object bjd'):
        if x['object']in car:emit(car[x['object']],'CARMENES',num(x['bjd']))
    base=Path('../rv_coord/data')
    had={x['Target']:k for k,x in positions(base/'hades_stellar_params.parquet','Target ra dec','HADES')}
    for z in records(base/'hades_bjd_meta_only.parquet','Target BJD'):
        if z['Target']in had:emit(had[z['Target']],'HADES',2400000.+num(z['BJD']))
    for p in ('dace_espresso_all_meta','dace_harpn_meta','eso_p3_harps_post2017_meta','eso_p3_espresso_meta'):
        dace=p.startswith('dace');a,b,t=('ra_deg','dec_deg','obs_start_mjd')if dace else ('s_ra','s_dec','t_min')
        data=records(base/(p+'.parquet'),' '.join([a,b,t]))
        xyz=vec(np.array([num(x[a])for x in data]),np.array([num(x[b])for x in data]))
        for h in range(len(s)):
            for j in np.flatnonzero(xyz@pt[h]>np.cos(300./206265.)):emit(keys[h],p,2400000.5+num(data[j][t]))
        cats.append(dict(source=p,rows=len(data),matches=sum(x['bank']==p for x in earlier),fields=' '.join([a,b,t]),digest=sha(json.dumps([x for x in earlier if x['bank']==p],sort_keys=True).encode())))
    for f in sorted(base.glob('*/*.parquet')):
        for i,h in enumerate(keys):
            if any(n in norm(f.stem)for n in names[i]):
                vals=records(f,'rjd instrument_name')
                for x in vals:
                    t=num(x['rjd'])
                    if 44000<t<63000:t+=2400000.
                    if not 2440000<t<2462000.:raise ValueError('DACE epoch')
                    emit(h,'coord-'+x['instrument_name'],t)
    for f in sorted(Path('../rv_infrared/data').rglob('*.csv')):
        for h,k in enumerate(keys):
            if any(n in norm(f.stem)for n in names[h]):
                vals=project(f,['drsobjn','bjd'])
                for x in vals:emit(k,'SPIRou',num(x['bjd']))
    write(F/'fullguard.csv',match);write(F/'banks.csv',cats);write(F/'historical.csv.gz',earlier)
    for k in keys:print(k,Counter(y['bank']for y in earlier if y['host']==k),k in blocked)
if __name__=='__main__':run()
