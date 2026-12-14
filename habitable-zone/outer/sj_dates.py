"""Strict date and identifier projections for a seven-host feasibility study. No RV or diagnostic columns."""
from nv_base import *
import sys,pyarrow as pa, pyarrow.csv as pcsv, pyarrow.parquet as pq
SJ=Path('spjoint');ST=SJ/'time_lock.json';DST=SJ/'epochs'
SP=Path('spirou');ROOT=Path('..')
CADC='https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/argus/sync'
OLD=SP/'epochs/previous.csv.gz'
FIELDS='o.target_name,o.obsID AS obs_id,p.productID AS product_id,a.uri,p.time_bounds_lower AS mjd_start,p.time_bounds_upper AS mjd_end,p.time_exposure AS exposure,COORD1(CENTROID(p.position_bounds)) AS ra,COORD2(CENTROID(p.position_bounds)) AS dec,p.dataRelease AS public_date'
EXPECT='target_name obs_id product_id uri mjd_start mjd_end exposure ra dec public_date'.split()
BASE=" FROM caom2.Observation AS o JOIN caom2.Plane AS p ON o.obsID = p.obsID JOIN caom2.Artifact AS a ON p.planeID = a.planeID WHERE o.collection = 'CFHT' AND o.instrument_name = 'SPIRou' AND p.productID LIKE '%v' AND p.dataRelease <= '2026-12-13' AND a.uri LIKE '%v.fits' AND "
def product(s):
    m=re.fullmatch(r'cadc:CFHT/(\d{5,10})v\.fits',s)
    if not m:raise ValueError('product')
    return m[1]
def requests_for_dates():
    a=read(SJ/'stars.csv')
    if len(a)!=7:raise ValueError('scope')
    tasks=[]
    for i,r in enumerate(a):
        who=r['target_name']
        if r['block']or r['prior_IR']!='0'or not re.fullmatch(r'[A-Za-z0-9* ]+',who):raise ValueError('claim')
        tasks.append(dict(id='a%02d'%i,star=who,count=int(r['n_obs']),query='SELECT '+FIELDS+BASE+"o.target_name = '"+who+"' ORDER BY p.time_bounds_lower ASC",fields=EXPECT))
    v=read(OLD);absent=sorted({r['key']for r in v}-{r['key']for r in v if r['bjd']})
    if len(absent)!=270 or any(not k.isdigit()for k in absent):raise ValueError('old IR register')
    for i in range(0,len(absent),45):
        ids=absent[i:i+45];vals=','.join("'"+k+"v'"for k in ids)
        tasks.append(dict(id='m%02d'%(i//45),keys=ids,count=len(ids),query='SELECT p.productID AS product_id,a.uri,p.time_bounds_lower AS mjd_start'+BASE+'p.productID IN ('+vals+') ORDER BY p.time_bounds_lower ASC',fields=['product_id','uri','mjd_start']))
    return tasks
def prior():
    obs=read(SJ/'sources_rv.csv');opt=[]
    for key,base,src,kind,col in [
        ('CARMENES','root','rv_neon/data/carmenes_rvs.parquet','object','object bjd'),
        ('CLS','history','data/rv/cls6.parquet','CPS','CPS Inst ObID BJD'),
        ('RVBank','history','data/rv/harps.parquet','main_id_simbad','main_id_simbad adp_dpid mjd_obs drs_bjd')]:
        labels={r['alias']:r['star']for r in obs if r['bank']==key and(key!='RVBank'or r['description']=='harps')}
        opt.append(dict(file=src,base=base,columns=col.split(),mode='label',labels=labels,field=kind))
    for f,cols in [('dace_espresso_all_meta','spectrum_id target_name obs_start_mjd ra_deg dec_deg'),('dace_harpn_meta','spectrum_id target_name obs_start_mjd ra_deg dec_deg'),('eso_p3_espresso_meta','obs_publisher_did target_name t_min s_ra s_dec'),('eso_p3_harps_post2017_meta','obs_publisher_did target_name t_min s_ra s_dec')]:
        opt.append(dict(file='rv_coord/data/'+f+'.parquet',base='root',mode='coord',columns=cols.split()))
    for f,t in [('rv_neon/data/holdout_espresso/Ross_128.parquet','Gl447'),('rv_coord/data/holdout_prongA_espresso/V__YZ_Cet_dace.parquet','V* YZ Cet'),('rv_coord/data/holdout_prongA_espresso/V__YZ_Cet_esop3_postdace.csv','V* YZ Cet'),('rv_coord/data/holdout_prongA_harps21/V__YZ_Cet_harps21_dace.parquet','V* YZ Cet'),('rv_coord/data/prongB_epoch1_only/V_YZ_Cet_dace_ep1.parquet','V* YZ Cet')]:
        opt.append(dict(file=f,base='root',mode='one',star=t,columns=['dp_id','bjd']if f.endswith('.csv')else['instrument_name','rjd']))
    return opt
def validate(s):
    d=json.loads(ST.read_bytes())
    if dig(ST)!=s or d['cadc']!=requests_for_dates() or d['prior']!=prior():raise ValueError('registration')
    for k,h in d['files'].items():
        p=Path(k)
        if not p.resolve().is_relative_to(Path.cwd())or p.is_symlink()or dig(p)!=h:raise ValueError('changed '+k)
    return d
def angle(v,ra,de,yr=2016.):
    ar=np.radians(ra);dr=np.radians(de)
    aa=np.radians(num(v['ra16'])+(yr-2016)*num(v['pmra'])/3600000./np.cos(np.radians(num(v['dec16']))))
    dd=np.radians(num(v['dec16'])+(yr-2016)*num(v['pmdec'])/3600000.)
    return 2*206264.80625*np.arcsin(np.sqrt(np.clip(np.sin((dr-dd)/2.)**2+np.cos(dr)*np.cos(dd)*np.sin((ar-aa)/2.)**2,0,1)))
def rows_for(x):
    j=x['columns'];root=ROOT if x['base']=='root'else H
    if not root:raise ValueError('need read-only historical catalogue')
    p=root/x['file']
    if not p.resolve().is_relative_to(root.resolve()):raise ValueError('scope')
    q=[(x['field'],'in',sorted(x['labels']))]if x['mode']=='label'else None
    if p.suffix=='.csv':
        v=pcsv.read_csv(p,read_options=pcsv.ReadOptions(use_threads=False),convert_options=pcsv.ConvertOptions(include_columns=j))
    else:v=pq.read_table(p,columns=j,filters=q,use_threads=False)
    if v.column_names!=j:raise ValueError('field')
    if x['mode']=='coord':
        ar,de=[v[k].to_numpy().astype(float)for k in j[-2:]]
        for r in read(SJ/'stars.csv'):
            sep=np.minimum.reduce([angle(r,ar,de,yr)for yr in [1997.,2000.,2016.,2020.,2025.,2027.]])
            for i in np.flatnonzero(sep<=400.):
                yield dict(star=r['target_name'],sep=float(sep[i]),**v.slice(int(i),1).to_pylist()[0])
    else:
        for z in v.to_pylist():
            label=x['labels'][z[x['field']]]if q else x['star']
            yield dict(star=label,**z)
def local(s):
    d=validate(s);pa.set_cpu_count(1);pa.set_io_thread_count(1)
    DST.mkdir(exist_ok=True);f=DST/'optical.json'
    if f.exists():return
    record=[]
    for i,x in enumerate(d['prior']):
        a=list(rows_for(x));z=DST/('p%02d.csv.gz'%i)
        if a:write(z,a)
        record.append(dict(selector=i,n=len(a),output=dig(z)if a else None,names=dict(Counter(e['star']for e in a))))
        print('optical projection',i,len(a),flush=True)
    jwrite(f,dict(utc=now(),registration=s,files=record))
def verify(a,q):
    if len(a)!=q['count']or len({r['uri']for r in a})!=len(a):raise ValueError('count')
    if any(list(r)!=q['fields']for r in a):raise ValueError('schema')
    if 'keys'in q:
        if sorted(product(x['uri'])for x in a)!=q['keys']:raise ValueError('old keys')
    else:r=next(t for t in read(SJ/'stars.csv')if t['target_name']==q['star'])
    for t in a:
        m=num(t['mjd_start'])
        if not 57000<m<61400 or product(t['uri'])+'v'!=t['product_id']:raise ValueError('product')
        if 'keys'in q:continue
        if t['target_name']!=q['star']or not t['public_date']or t['public_date'][:10]>'2026-12-13'or not m<=num(t['mjd_end'])<=m+.25:raise ValueError('identity')
        sep=min(angle(r,num(t['ra']),num(t['dec']),yr)for yr in [2000.,2016.,2000+(m-51544.5)/365.25])
        if not sep<35.:raise ValueError('source mismatch')
def remote(s):
    d=validate(s);DST.mkdir(exist_ok=True)
    for q in d['cadc']:
        out=DST/(q['id']+'.csv.gz');log=DST/(q['id']+'.json')
        if log.exists():
            meta=json.loads(log.read_bytes())
            if meta.get('problem')or not out.exists()or dig(out)!=meta['output']:raise ValueError('earlier failure')
            verify(read(out),q);continue
        req=dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=q['query'],MAXREC='2500')
        for attempt in range(2):
            meta,b=get(CADC,req,70);status=meta.get('status')
            if status==429:raise RuntimeError('cooldown')
            if status==200:break
            if attempt==0:time.sleep(6)
        rec=dict(meta=meta,registration=s)
        try:
            if status!=200 or b.lstrip().startswith(b'<'):raise ValueError('service')
            a=[{k.lower():v for k,v in row.items()}for row in csv.DictReader(io.StringIO(b.decode('utf-8-sig')))]
            if not a or any(list(r)!=q['fields']for r in a):raise ValueError('schema')
            write(out,a);rec.update(output=dig(out),n=len(a))
            verify(a,q)
        except ValueError as err:
            jwrite(log,dict(rec,problem=str(err)));raise
        jwrite(log,rec);print(q['id'],len(a),flush=True);time.sleep(1.5)
if __name__=='__main__':
    cmd,s=sys.argv[1:];v=validate(s)
    if cmd=='--verify':print('PASS',len(v['files']),len(v['cadc']),len(v['prior']))
    elif cmd=='--local':local(s)
    elif cmd=='--cadc':remote(s)
    else:raise SystemExit('Use --verify, --local or --cadc with the registration digest.')
