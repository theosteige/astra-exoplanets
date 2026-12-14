"""HIRES overlap audit. Read only the projected labels, dates and instrument fields."""
from hx_audit import *
from hx_forms import T19
from uv_roster import BASE,parse
from urllib.parse import parse_qsl,urlsplit
T25='J/A+A/702/A68'
HXLOCK=HXR/'time_lock.json'
DATES=HXR/'dates'
SELECTION={'h0517':'GJ3470','h0572':'HIP1532'}
LABELS=[
 ('new25',T25+'/tablea1','recno Name Simbad RAJ2000 DEJ2000 BJD MJD ExpTime koaid','n25','wolf/form_tablea1.json'),
 ('old19',T19+'/table1','recno Name BJD ExpTime','t19_n','hires25/form_t19_table1.json')]
SOURCES=[
 ('tks20','history/tks20.parquet','TKS','TKS recno Inst BJD',9204,{'HIP1532':['h0572',60]}),
 ('harps','history/harps.parquet','main_id_simbad','main_id_simbad adp_dpid tel_targ_alpha tel_targ_delta mjd_obs drs_bjd exptime',289843,{'LP  424-4':['h0517',125],'BD-10    47':['h0572',6]}),
 ('rvbank','history/rvbank2/table4.parquet','Target','Target recno RAJ2000 DEJ2000 BJD ExpTime',252615,{'GJ3470':['h0517',125],'GJ1008':['h0572',6]}),
 ('daceB','coord/prongB_epoch1_only/TOI_260_dace_ep1.parquet','target_catname','target_catname instrument_name spectrum_id rjd texp ra_deg dec_deg',99,{'BD-10 47':['h0572',99]}),
 ('daceESP','coord/dace_espresso_all_meta.parquet','target_name','target_name target_catname instrument_name spectrum_id obs_start_mjd ra_deg dec_deg',33247,{'LP 424-4':['h0517',2],'BD-10 47':['h0572',45]}),
 ('esoESP','coord/eso_p3_espresso_meta.parquet','target_name','target_name obs_publisher_did s_ra s_dec t_min t_exptime',25667,{'TOI-260':['h0572',45]}),
 ('esoHAR','coord/eso_p3_harps_post2017_meta.parquet','target_name','target_name obs_publisher_did s_ra s_dec t_min t_exptime',100943,{'GJ3470':['h0517',31],'BD-100047':['h0572',1]})]
CHAINS=[('prongB_temporal_lock','star_id','TOI-260','h0572','c2c8cc40fef44424635610692343a878c2c00d3815e4bb0691b098cf7da5c083'),
 ('prongG_harps_temporal_lock','main_id','LP  424-4','h0517','0ad18ea33d61310640a18cbbcb8cbe13d377feb23a4b102bce6a147d2d6ad924')]
def hosts():
    a=read(HXR/'priority.csv')[:2]
    if {x['id']:x['target_name']for x in a}!=SELECTION:raise ValueError('wrong pair')
    old={t['id']:t for t in read(HXR/'t19_union.csv.gz')}
    for t in a:
        if t['block']or old[t['id']]['same_pointing']!='1'or old[t['id']]['n19']!=t['t19_n']:raise ValueError('host history')
    if raw(HXR/'forecast_hits.json')['hits']:raise ValueError('earlier forecast')
    protected=[r for r in read(HXR/'conflicts.csv')if r['id']in SELECTION and r['source'].startswith(('rv_south','rv_neid','ttv/','k2/','astra-','prior-test','rv_infrared','rv_neon-pred','rv_coord-pred','rv_coord-holdout'))]
    if protected:raise ValueError('protected history')
    return a
def arrangement():
    a=hosts();req=[]
    for label,src,fields,col,frm in LABELS:
        schema=raw(Path(frm));cols=fields.split()
        if src!=schema['path']or set(cols)-{t['field']for t in schema['fields']}:raise ValueError('schema')
        for t in a:
            count=int(t[col]);params={'-source':src,'Name':t['target_name'],'-out':','.join(cols),'-out.max':str(count+1)}
            req.append(dict(id=t['id'],tag=label,n=count,url=requests.Request('GET',BASE,params=params).prepare().url,params=params))
    return dict(requests=req,local=[list(x)for x in SOURCES],splits=[list(x)for x in CHAINS],prior_pfs={'id':'p07','columns':'id recno inst host jd','host':'TOI-260','total':93,'instruments':{'PFS1':28,'PFS2':27,'HIRES':38}},split_fields='split_mjd n_ep1_meta n_ep2_meta')
def permit(code):
    if len(code)!=64 or dig(HXLOCK)!=code:raise ValueError('time seal')
    d=raw(HXLOCK)
    for k,v in d['files'].items():
        f=Path(k)
        if not f.resolve().is_relative_to(Path.cwd())or dig(f)!=v:raise ValueError('component '+k)
    if d['scope']!=arrangement():raise ValueError('scope changed')
    return d['scope']
def table_path(name):
    origin,key=name.split('/',1)
    return (H/'data/rv' if origin=='history'else Path('../rv_coord/data'))/key
def save(p,rows,meta):
    if p.exists()or p.with_suffix('.json').exists():raise FileExistsError(str(p))
    write(p,rows);jwrite(p.with_suffix('.json'),dict(utc_logged=now(),output=dig(p),rows=len(rows),**meta))
def prior(scope):
    p=DATES/'splits.csv'
    if not p.exists():
        rows=[]
        for name,k,val,i,h in scope['splits']:
            f=Path('../rv_coord/locks')/(name+'.json')
            if dig(f)!=h:raise ValueError('earlier lock changed')
            t,=[r for r in raw(f)['stars']if r[k]==val]
            rows.append(dict(id=i,lock=name,**{s:t[s]for s in scope['split_fields'].split()}))
        save(p,rows,dict(role='cutoffs'))
    p=DATES/'pfs.csv';req=scope['prior_pfs']
    if not p.exists():
        rows=[r for r in fieldlist(Path('pfs/overlap.csv'),req['columns'].split())if r['id']==req['id']]
        if len(rows)!=req['total']or any(r['host']!=req['host']for r in rows)or Counter(r['inst']for r in rows)!=req['instruments']:raise ValueError('prior PFS')
        save(p,[dict(**r,hxid='h0572')for r in rows],dict(role='prior date projections'))
    for tag,src,k,fields,total,mapping in scope['local']:
        p=DATES/(tag+'.csv')
        if p.exists():continue
        f=table_path(src)
        if pq.ParquetFile(f).metadata.num_rows!=total or k not in fields.split():raise ValueError('index drift '+tag)
        rows=pq.read_table(f,columns=fields.split(),filters=[(k,'in',list(mapping))],use_threads=False).to_pylist()
        if Counter(r[k]for r in rows)!={x:v[1]for x,v in mapping.items()}:raise ValueError('selector '+tag)
        save(p,[dict(id=mapping[r[k]][0],**r)for r in rows],dict(role='times and identities',tag=tag,projection=fields))
        print('prior',tag,len(rows),flush=True)
def retrieve(req):
    p=DATES/(req['id']+'_'+req['tag']+'.csv')
    if p.exists():return
    u=req['url'];params=req['params'];cols=params['-out'].split(',')
    if u.split('?',1)[0]!=BASE or dict(parse_qsl(urlsplit(u).query))!=params:raise ValueError('transport')
    for i in range(1,4):
        log=p.with_name(p.stem+'_try'+str(i)+'.json')
        if log.exists():
            if raw(log).get('status')in [401,403,429]or raw(log).get('fatal'):raise RuntimeError('blocked')
            continue
        time.sleep([1.5,6.,15.][i-1]);d,b=get(u,timeout=90)
        if d['url']!=u:raise ValueError('URL')
        if d.get('status')in (401,403,429):
            jwrite(log,d);raise RuntimeError('cooldown')
        if d.get('status')!=200 or not any(t.strip()and not t.startswith(b'#')for t in b.splitlines()):
            jwrite(log,d);continue
        try:
            rows=parse(b,cols,req['n'])
            if len({r['recno']for r in rows})!=len(rows)or any(r['Name']!=params['Name']for r in rows):raise ValueError('identity')
        except Exception as exc:
            jwrite(log,dict(d,fatal=type(exc).__name__));raise
        jwrite(log,d)
        save(p,[dict(id=req['id'],**r)for r in rows],dict(receipt=log.name,projected=params['-out']))
        print(req['id'],req['tag'],len(rows),flush=True)
        return
    raise RuntimeError('unavailable index')
def run(code):
    scope=permit(code);DATES.mkdir(exist_ok=True);pa.set_cpu_count(1);pa.set_io_thread_count(1)
    prior(scope)
    for req in scope['requests']:retrieve(req)
if __name__=='__main__':
    import sys
    run(sys.argv[1])
