"""Project seven exact target keys to times and instrument identities only. No velocity columns."""
from uv_safety import *
from uv_roster import BASE
UT=UV/'time_lock.json';UET=UV/'dates'
IDS=['u00','u01','u02','u03','u05','u06','u07']
KEYS=['GL433','HIP22762','HIP47103','HIP104432','HIP110534','HIP3143','HIP55042']
PATH='J/AJ/158/251/table2'
KEYCOL='recno,Star,BJD'
META={
 'harps':('main_id_simbad','adp_dpid main_id_simbad tel_targ_alpha tel_targ_delta mjd_obs drs_bjd exptime',289843),
 'rvbank2/table4':('Target','recno Target RAJ2000 DEJ2000 BJD ExpTime',252615),
 'cls6':('CPS','recno CPS Inst ObID BJD',104720)}
PREVIOUS=['370281600','80417903']
DACE='instrument_name rv_id spectrum_id rjd texp'
SPLITS={'prongF_cls_northern_lock':('47669a526b5ff0ab60f42ffdbc4b06a1a0f57e295ba6ed49c4bfa35b9d981749','CPS','split_bjd'),
 'prongG_harps_temporal_lock':('0ad18ea33d61310640a18cbbcb8cbe13d377feb23a4b102bce6a147d2d6ad924','main_id','split_mjd')}
def chosen():
    a=[x for x in registered()if x['id']in IDS]
    if [r['label']for r in a]!=KEYS or any(q['active']!='0'or q['block']for q in a):raise ValueError('inventory')
    if raw(UV/'b19_table2_schema.json')['path']!=PATH:raise ValueError('schema')
    return a
def scope():
    a=chosen();banks={};catalog=read(UV/'ids.csv')
    for bank,(key,fields,n)in META.items():
        ids=[q for q in catalog if q['id']in IDS and q['bank']==('cls2'if bank=='cls6'else bank)and q['close']==q['total']and q['match']!='SIMBAD_NO_NAME']
        if len(ids)!=(4 if bank=='cls6'else len(IDS))or len(set(q['id']for q in ids))!=len(ids):raise ValueError('selectors')
        for q in ids:
            if num(q['max'])>30.:raise ValueError('sky')
        banks[bank]=dict(selector=key,fields=fields,total=n,labels={q['match']:q['id']for q in ids})
    if sorted(x['tic']for x in a if x['id']in ['u05','u06'])!=sorted(PREVIOUS):raise ValueError('previous cohort')
    return dict(url=BASE,requests=[dict(id=z['id'],star=z['target_name'],params={'-source':PATH,'-out':KEYCOL,'-out.max':'501','Star':z['label']})for z in a],
        legacy=banks,coord=SPLITS,old_forecast=dict(tic=PREVIOUS,dace=DACE,cutoff='tic exclude_through_mjd',later='tic t_min instrument_name obs_id'))
def allow(code):
    if dig(UT)!=code:raise ValueError('lock hash')
    lock=raw(UT)
    for name,h in lock['files'].items():
        p=Path(name)
        if not p.resolve().is_relative_to(Path.cwd())or dig(p)!=h:raise ValueError('component '+name)
    w=scope()
    if lock['targets']!=json.loads(json.dumps(w)):raise ValueError('selectors changed')
    return w
def uvdates(req,b):
    fields=KEYCOL.split(',');lines=[k for k in b.decode('utf8',errors='replace').splitlines()if k.strip()and not k.startswith('#')]
    if not lines:return []
    if len(lines)<3 or lines[0].split('\t')!=fields:raise ValueError('schema')
    i=next(i for i,x in enumerate(lines)if re.fullmatch(r'[\s-]+',x));rows=[]
    for line in lines[i+1:]:
        v=[q.strip()for q in line.split('\t')]
        if len(v)!=3 or v[1]!=req['params']['Star']:raise ValueError('unapproved label')
        if not 1<=int(v[0])<=1695:raise ValueError('record')
        t=num(v[2]);off=2450000 if 0.<t<20000. else (2400000 if 30000<t<90000 else 0)
        if not 2451400.<=t+off<=2454800.:raise ValueError('time scale')
        rows.append(dict(id=req['id'],recno=v[0],Star=v[1],BJD=v[2],offset=off,nominal_jd=t+off))
    if len(rows)>500 or len(set(x['recno']for x in rows))!=len(rows):raise ValueError('count')
    return rows
def viz(code):
    z=allow(code);UET.mkdir(exist_ok=True)
    for req in z['requests']:
        f=UET/(req['id']+'.csv');rec=f.with_suffix('.json')
        if rec.is_file():
            if raw(rec).get('sha_output') and raw(rec)['sha_output']!=dig(f):raise ValueError('date integrity')
            continue
        d,b=get(BASE,req['params'],40);d.update(lock=code,id=req['id'])
        try:
            if d.get('status')!=200:raise ValueError('request')
            q=uvdates(req,b)
            if q:
                write(f,q);d.update(sha_output=dig(f),rows=len(q))
                print(req['id'],len(q),'offset',Counter(v['offset']for v in q),flush=True)
            else:d.update(rows=0,reason='no rows for exact label');print(req['id'],'empty',flush=True)
        except Exception as e:
            d.update(failure=str(e)if type(e)is ValueError and len(str(e))<=25 else type(e).__name__)
            print(req['id'],d['failure'],flush=True)
        jwrite(rec,d)
        if d.get('status')==429 or d.get('failure')in ('schema','unapproved label'):break
        time.sleep(1.45)
def legacy(code):
    z=allow(code);UET.mkdir(exist_ok=True)
    pa.set_cpu_count(1);pa.set_io_thread_count(1)
    if (UET/'history.json').exists():raise FileExistsError
    receipt=dict(utc=now(),time_lock=code,outputs={})
    def save(name,records):
        out=UET/(name+'.csv.gz')
        if not records:return
        write(out,records);receipt['outputs'][str(out)]=dict(sha=dig(out),n=len(records))
    for bank,job in z['legacy'].items():
        f=H/'data/rv'/(bank+'.parquet');key=job['selector'];a=job['labels'];cols=job['fields'].split()
        if pq.ParquetFile(f).metadata.num_rows!=job['total']:raise ValueError('bank')
        rows=pq.read_table(f,columns=cols,filters=[(key,'in',sorted(a))],use_threads=False).to_pylist()
        if set(r[key]for r in rows)!=set(a):raise ValueError('bank labels')
        save(bank.split('/')[0],[dict(id=a[x[key]],**x)for x in rows])
        print(bank,Counter(a[r[key]]for r in rows))
    limits=[]
    for key,(digest,k,col)in SPLITS.items():
        f=Path('../rv_coord/locks')/(key+'.json');matches=read(UV/(key+'.csv'))
        if dig(f)!=digest:raise ValueError('split changed')
        for match in matches:
            name=match['target_name']
            if name not in [x['target_name']for x in chosen()]:continue
            p=[r for r in raw(f)['stars']if r[k]==match[k]]
            if len(p)!=1 or sep(p[0],next(x for x in chosen()if x['target_name']==name),'ra_deg','dec_deg')>1.:raise ValueError('prior match')
            limits.append(dict(id=next(x['id']for x in chosen()if x['target_name']==name),source=key,key=match[k],column=col,limit=p[0][col]))
    if len(limits)!=5:raise ValueError('splits')
    save('coord',limits);prior=z['old_forecast'];basedir=H/'results/rv_search/forecast'
    for name,filename in [('cutoff','targets'),('later','metadata')]:
        f=basedir/(filename+'.csv');cols=prior[name].split()
        with f.open()as s:save(name,[{k:r[k]for k in cols}for r in csv.DictReader(s)if r['tic']in PREVIOUS])
    for tic in PREVIOUS:
        f=H/'data/rv/followup/dace'/(tic+'.csv.gz');save('dace'+tic,fieldlist(f,DACE.split()))
    jwrite(UET/'history.json',receipt)
if __name__=='__main__':
    import sys
    if sys.argv[2]=='legacy':legacy(sys.argv[1])
    elif sys.argv[2]=='viz':viz(sys.argv[1])
    else:raise ValueError('mode')
