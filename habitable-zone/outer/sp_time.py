"""Read only SPIRou public observation identities, positions, start/stop bounds and durations."""
from sp_claims import *
import pyarrow.csv as pcsv
PLAN=['GJ1103','PM_J09553-2715','Gl299','PM_J18482+0741','GJ3877','GJ4274','Gl699']
APERTURE={'GJ1103':45.,'PM_J09553-2715':45.,'Gl299':65.,'PM_J18482+0741':45.,'GJ3877':45.,'GJ4274':45.,'Gl699':115.}
T=SP/'time_lock.json';OBS=SP/'epochs'
FIELDS='o.target_name,o.obsID AS obs_id,p.productID AS product_id,a.uri,p.time_bounds_lower AS mjd_start,p.time_bounds_upper AS mjd_end,p.time_exposure AS exposure,COORD1(CENTROID(p.position_bounds)) AS ra,COORD2(CENTROID(p.position_bounds)) AS dec,p.dataRelease AS public_date'
EXPECTED=['target_name','obs_id','product_id','uri','mjd_start','mjd_end','exposure','ra','dec','public_date']
def proposals():
    a={x['target_name']:x for x in roster()};out=[]
    for i,who in enumerate(PLAN):
        row=a[who]
        if row['prior_IR']!='0' or (row['block']and not (who=='Gl699'and row['block']=='south')):raise ValueError('other IR velocity claim')
        if 'K2-'in row['campaign']or any(k in row['campaign']for k in ('ff','kepler','north','quiet')):raise ValueError('overlap')
        if i<5 and 'coord-'in row['prior']:raise ValueError('earlier SRV coverage')
        if i<5 and row['passes']!='1'and who!='Gl299':raise ValueError('bad match')
        query='SELECT '+FIELDS+FROM+'JOIN caom2.Artifact AS a ON p.planeID = a.planeID WHERE '+PUB+" AND a.uri LIKE '%v.fits' AND o.target_name = '"+who+"' ORDER BY p.time_bounds_lower ASC"
        out.append(dict(id='s%02d'%i,star=who,tic=row['tic'],gaia=row['source_id'],n=int(row['n_obs']),role='science'if i<5 else 'control',query=query))
    return out
def allowed_t(code):
    plan=raw(T)
    if dig(T)!=code or plan['selector']!=proposals()or plan['project']!=EXPECTED:raise ValueError('time seal')
    for k,h in plan['files'].items():
        p=Path(k)
        if not p.resolve().is_relative_to(Path.cwd())or dig(p)!=h:raise ValueError('scope '+str(p))
    return plan['selector']
def product(stem):
    name=stem.split('/')[-1]
    z=re.fullmatch(r'(\d{5,10})[vt]\.fits',name)
    if not z:raise ValueError('unknown URI format')
    return z[1]
def old(code):
    allowed_t(code);obs=[];log=[]
    for task in read(SP/'prior_files.csv'):
        f=INF/task['path'];fields=task['columns'].split()
        if not f.resolve().is_relative_to(INF.resolve())or f.stat().st_size!=int(task['size']):raise ValueError('previous file changed')
        with f.open()as fp:header=next(csv.reader(fp))
        if sha(','.join(header).encode())!=task['header']or not set(fields).issubset({'uri','v_uri','t_uri','bjd'}):raise ValueError('prior columns')
        tab=pcsv.read_csv(f,read_options=pcsv.ReadOptions(use_threads=False),convert_options=pcsv.ConvertOptions(include_columns=fields,column_types={k:pa.string()for k in fields})).to_pylist()
        for t in tab:
            tokens={product(v)for k,v in t.items()if k!='bjd'and v}
            if len(tokens)!=1:raise ValueError('prior URI')
            obs.append(dict(source=task['path'],key=next(iter(tokens)),bjd=t.get('bjd')or ''))
        log.append(dict(path=task['path'],columns=fields,rows=len(tab),projected=sha(json.dumps(tab,sort_keys=True).encode())))
    lock=raw(INF/'locks/prong2b_spirou_temporal_lock.json')
    for x in lock['targets']:
        for tag in ('ep1_uris','ep2_uris'):
            for path in x[tag]:obs.append(dict(source='prior-lock/'+x['target_name']+'/'+tag,key=product(path),bjd=''))
    f=OBS/'previous.csv.gz'
    if f.exists():raise FileExistsError(f)
    write(f,obs);jwrite(OBS/'previous.json',dict(registered=code,utc=now(),sources=log,output=dig(f)))
    print('prior products',len(obs),len({x['key']for x in obs}),flush=True)
def verify(rows,q):
    if len(rows)!=q['n']or any(len({v[k]for v in rows})!=len(rows)for k in ('obs_id','uri','product_id')):raise ValueError('count or repeated ID')
    sel=next(r for r in roster()if r['target_name']==q['star'])
    for r in rows:
        if list(r)!=EXPECTED or r['target_name']!=q['star']or not r['public_date'] or r['public_date'][:10]>'2026-12-13':raise ValueError('incorrect access role')
        if product(r['uri'])+'v'!=r['product_id']:raise ValueError('product identity')
        a=num(r['mjd_start']);b=num(r['mjd_end'])
        if not (57000<a<=b<61400 and b-a<.25):raise ValueError('invalid time')
        if sky(r)is None:raise ValueError('position')
        sep=min(dist(sky(r),pos(sel,yr))for yr in (2000.,2000.+(a-51544.5)/365.25))
        if sep>APERTURE[q['star']]:raise ValueError('coordinate')
    return True
def times(code):
    selectors=allowed_t(code);OBS.mkdir(exist_ok=True)
    if not (OBS/'previous.csv.gz').exists():old(code)
    for q in selectors:
        f=OBS/(q['id']+'.csv.gz');m=OBS/(q['id']+'.json')
        if m.exists():
            if (not f.exists())or raw(m)['output']!=dig(f):raise ValueError('previous failure')
            continue
        start=now();meta,b=get(CADC,dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=q['query'],MAXREC='2500'),65)
        if meta.get('status')!=200 or b.lstrip().startswith(b'<'):
            jwrite(m,dict(meta,registered=code,requested=start,problem='metadata service'));print(meta.get('status'),b[:150]);break
        rows=[{k.lower():v for k,v in r.items()}for r in csv.DictReader(io.StringIO(b.decode('utf-8-sig')))]
        if not rows or list(rows[0])!=EXPECTED:raise ValueError('schema')
        write(f,rows)
        try:verify(rows,q)
        except ValueError as exc:
            jwrite(m,dict(meta,registered=code,requested=start,output=dig(f),rows=len(rows),problem=str(exc)));raise
        jwrite(m,dict(meta,registered=code,requested=start,output=dig(f),rows=len(rows)))
        print(q['star'],len(rows),flush=True);time.sleep(1.35)
if __name__=='__main__':
    import sys
    times(sys.argv[1])
