"""Date-and-identity preflight. Strict selectors for the GJ 4274 SPIRou paper."""
from jr_lit import *
from hw_dates import GUARDS, local, ENDPOINT
from sj_dates import CADC, FIELDS, EXPECT, BASE, product
import pyarrow as pa
LOCK=J/'time_lock.json';OUT=J/'dates';HOST='GJ 4274';REF='J/A+A/705/A243/'
def proposals():
    req=[];cols=['recno','BJD']
    for table,n in [('rv',128),('dtemp',134),('bl',124)]:
        req.append(dict(id=table,url=ENDPOINT,parameters={'-source':REF+table,'-out':','.join(cols),'-out.max':n+1,'-out.form':'TSV'},columns=cols,n=n))
    cadc='SELECT '+FIELDS+BASE+"o.target_name = 'GJ 4274' ORDER BY p.time_bounds_lower ASC"
    req.append(dict(id='cadc',url=CADC,columns=EXPECT,n=12,parameters=dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=cadc,MAXREC='13')))
    for key,path,fields,col,label,n in [('carm','rv_neon/data/carmenes_rvs.parquet','object bjd','object','J22231-176',10),
      ('bank','legacy/data/rv/rvbank2/table4.parquet','Target recno BJD','Target','GJ4274',4),
      ('har','legacy/data/rv/harps.parquet','main_id_simbad adp_dpid mjd_obs drs_bjd tel_targ_alpha tel_targ_delta','main_id_simbad','L  788-34',4)]:
        req.append(dict(id=key,path=path,columns=fields.split(),filters={col:[label]},n=n))
    return dict(host=HOST,tic=['12652442','471012250'],gaia='2595284016771502080',projections=req,external=GUARDS)
def verify(code):
    if LOCK.is_symlink()or dig(LOCK)!=code:raise ValueError('time lock')
    doc=json.loads(LOCK.read_bytes())
    if proposals()!=doc['selectors']:raise ValueError('selectors')
    for k,v in doc['files'].items():
        p=Path(k)
        if p.is_symlink()or not p.resolve().is_relative_to(Path.cwd())or dig(p)!=v:raise ValueError('dependency '+k)
    req=doc['selectors']['projections']
    print('PASS',len(doc['files']),len(req),sum(x['n']for x in req),[x['id']for x in req],flush=True)
    return req
def parse_tsv(body,fields):
    ls=[x for x in body.decode('utf-8-sig').splitlines()if x and not x.startswith('#')]
    if len(ls)<3 or ls[0].split('\t')!=fields:raise ValueError('field identity')
    start=next(i for i in [1,2]if set(''.join(ls[i].split('\t')))<={'-'})
    cells=[s.split('\t')for s in ls[start+1:]]
    if any(len(x)!=len(fields)for x in cells):raise ValueError('column count')
    return [{k:x.strip()for k,x in zip(fields,row)}for row in cells]
def offset(table,vals):
    # The archived RV and differential-temperature labels may omit a zero.
    if table=='bl':candidates=[2459000.,2400000.,2450000.,0.,240000.]
    elif table in ('rv','dtemp'):candidates=[240000.,2400000.,2450000.,0.,2459000.]
    else:raise ValueError('offset scope')
    options=[x for x in candidates if all(2458400.<v+x<2461500. for v in vals)]
    # Two close reduced offsets may both be plausible from a short span. Require a unique match to existing nights then.
    if len(options)>1:
        t=np.array([num(x['approx_bjd'])for x in read('spirou/allocation.csv.gz')if x['star']=='GJ4274'])
        options=[x for x in options if np.mean(np.min(abs(t[None,:]-np.array(vals)[:,None]-x),axis=1)<.2)>.8]
    if len(options)!=1:raise ValueError('nonunique time origin')
    return options[0]
def remote(x):
    key=x['id'];cols=x['columns'];m,b=get(x['url'],x['parameters'],90)
    if m.get('status')!=200:raise RuntimeError('status '+str(m.get('status',m.get('error'))))
    if key=='cadc':
        ls=csv.DictReader(io.StringIO(b.decode('utf-8-sig')))
        if ls.fieldnames is None or [z.lower()for z in ls.fieldnames]!=cols:raise ValueError('CADC fields')
        q=[{k.lower():v for k,v in y.items()}for y in ls]
        if any(r['target_name']!=HOST or product(r['uri'])+'v'!=r['product_id']or not r['public_date']or r['public_date'][:10]>'2026-12-13'for r in q):raise ValueError('CADC allocation')
        if len({r['uri']for r in q})!=len(q):raise ValueError('CADC duplicate')
    else:
        q=parse_tsv(b,cols)
        if sorted(int(r['recno'])for r in q)!=list(range(1,x['n']+1)):raise ValueError('record indices '+str(len(q)))
        m.update(offset=offset(key,[float(r['BJD'])for r in q]))
    return q,m
def run(code):
    req=verify(code)
    if not H or any(dig(Path('..')/k)!=v for k,v in GUARDS.items()):raise ValueError('old locks')
    pa.set_cpu_count(1);pa.set_io_thread_count(1);OUT.mkdir(exist_ok=True)
    for x in req:
        k=x['id'];f=OUT/(k+'.csv.gz');g=OUT/(k+'.json');h=OUT/(k+'_error.json')
        if h.exists():raise ValueError('failed earlier')
        if g.exists():
            meta=json.loads(g.read_bytes())
            if meta['registered']!=code or meta['output']!=dig(f):raise ValueError('existing projection')
            continue
        if f.exists():raise ValueError('conflict')
        try:
            rows,m=local(x)if 'path'in x else remote(x)
            if len(rows)!=x['n']or any(list(r)!=x['columns']for r in rows):raise ValueError('shape '+str(len(rows)))
        except Exception as e:
            problem=str(e)[:145]if isinstance(e,(ValueError,RuntimeError))else type(e).__name__
            jwrite(h,dict(registered=code,utc=now(),id=k,problem=problem));raise
        write(f,rows);jwrite(g,dict(m,registered=code,utc=now(),id=k,n=len(rows),output=dig(f)))
        print('dates',k,len(rows),m.get('offset',''),flush=True)
        if 'url'in x:time.sleep(1.8)
if __name__=='__main__':
    if sys.argv[1]=='verify':verify(sys.argv[2])
    elif sys.argv[1]=='dates':run(sys.argv[2])
    else:raise ValueError('command')
