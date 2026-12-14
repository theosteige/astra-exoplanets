"""Preflight identity-only requests, then release only exact matched discovery rows."""
from hx_late import *
from collections import Counter
LOCK=HXR/'allocation.json'
OUT=HXR/'D'
TIMES='recno Name BJD MJD ExpTime koaid'
VEL=TIMES+' RV e_RV RVcor e_RVcor CorV e_CorV S-value H-alpha RHKp RVflag'
CAL={
 'rvbank': ('recno Target BJD ExpTime RAJ2000 DEJ2000','DRVmlcnzp e_DRVmlcnzp DRVmlc e_DRVmlc RVdrsnzp e_RVdrsnzp CRX dLW Halpha NaD1 NaD2 Flag FWHMDRS Contrast BIS SNRDRS BERV NZPmlc NZPdrs'),
 'daceB': ('target_catname instrument_name spectrum_id rjd texp ra_deg dec_deg','rv rv_err cal_berv ccf_bispan ccf_fwhm ccf_contrast spectro_halpha spectro_smw spectro_rhk ins_mode drs_qc ccf_mask source_product_file_rootname version_major version_minor version_patch')}
def roles():
    a,_=roster();v=read(HXR/'roster.csv')
    if a!=v or len(v)!=311:raise ValueError('role integrity')
    if len([t for t in v if t['arm']=='D'])!=234:raise ValueError('discovery exposure count')
    return [t for t in v if t['arm']=='D']
def tags(bank):
    return [x for x in roles()if x['source']==bank]
def expected(key):
    allowed={x['uid']for x in tags('new25')if x['id']==key}
    data={x['recno']:x for x in read(DATES/(key+'_new25.csv'))if x['recno']in allowed}
    if set(data)!=allowed:raise ValueError('index drift')
    return data
def requests_plan():
    schema=raw(W/'form_tablea1.json')
    if set(VEL.split())-{r['field']for r in schema['fields']}:raise ValueError('schema')
    queries=[]
    for key,count in [(ID1,23),(ID2,99)]:
        items=expected(key)
        ix=sorted(int(x)for x in items)
        if len(ix)!=count:raise ValueError('HIRES range')
        for j in range(0,count,36):
            block=ix[j:j+36];z=dict(id=key,name=SELECTION[key],indices=block,tag=key+'_'+str(j))
            for stage,fields in [('preflight',TIMES),('discovery',VEL)]:
                params={'-source':T25+'/tablea1','Name':SELECTION[key],'-out':','.join(fields.split()),'-out.max':str(len(block)+1),'recno':','.join(map(str,block))}
                z[stage]=requests.Request('GET',BASE,params=params).prepare().url
            queries.append(z)
    return queries
def requirements():
    return dict(requests=requests_plan(),local={k:list(v)for k,v in CAL.items()},masks={k:[r['uid']for r in tags(k)]for k in CAL})
def authorize(code):
    if len(code)!=64 or dig(LOCK)!=code:raise ValueError('registration mismatch')
    r=raw(LOCK)
    if r['time_sha']!=TIME_SHA or r['scope']!=requirements():raise ValueError('request mismatch')
    for name,h in r['files'].items():
        f=Path(name)
        if not f.resolve().is_relative_to(Path.cwd())or dig(f)!=h:raise ValueError('locked component '+name)
    return r
def verify_rows(a,z,stage):
    items=expected(z['id']);out=[]
    if sorted(int(x['recno'])for x in a)!=z['indices']:raise ValueError('unapproved record list')
    for r in sorted(a,key=lambda x:int(x['recno'])):
        q=items[r['recno']]
        if any(r[v]!=q[v]for v in TIMES.split()):raise ValueError('unapproved HIRES identity')
        if list(r)!=(TIMES if stage=='preflight'else VEL).split():raise ValueError('HIRES schema')
        out.append(r)
    return out
def getone(z,stage,code):
    dest=OUT/stage/(z['tag']+'.csv');meta=dest.with_suffix('.json')
    if dest.exists()or meta.exists():return
    url=z[stage];fields=(TIMES if stage=='preflight'else VEL).split()
    for j in range(3):
        failure=dest.with_name(dest.stem+'_failed'+str(j)+'.json')
        if failure.exists():
            if raw(failure)['stop']:raise RuntimeError('stopped')
            continue
        time.sleep([2.,8.,18.][j])
        d,b=get(url,timeout=90)
        if d['url']!=url:raise ValueError('transport')
        lines=b.decode('utf8',errors='replace').splitlines()
        d.update(lock=code,stage=stage,finished=now())
        if d.get('status')!=200 or not any(t.strip()and not t.startswith('#')for t in lines):
            stop=d.get('status')in (401,403,429)
            jwrite(failure,dict(d,stop=stop))
            if stop:raise RuntimeError('service response')
            continue
        try:
            if [q.split('\t')[1]for q in lines if q.startswith('#Column\t')]!=fields:raise ValueError('schema')
            rows=verify_rows(parse(b,fields,len(z['indices'])),z,stage)
        except Exception as exc:
            jwrite(failure,dict(d,stop=True,failed=type(exc).__name__));raise
        write(dest,rows);jwrite(meta,dict(d,n=len(rows),output=dig(dest)))
        print(stage,z['tag'],len(rows),flush=True)
        return
    raise RuntimeError('bounded attempts exhausted')
def verify_local(a,bank,fields):
    v=tags(bank);uid='spectrum_id'if bank=='daceB'else'recno'
    allowed=Counter(x['uid']for x in v)
    if Counter(str(q[uid])for q in a)!=allowed:raise ValueError('filter mismatch '+bank)
    labels={t['uid']:(t['id'],num(t['jd']))for t in v};out=[]
    for r in a:
        if list(r)!=fields:raise ValueError('projected fields')
        i,jd=labels[str(r[uid])];t=num(r.get('BJD'))if bank=='rvbank'else num(r.get('rjd'))+2400000.
        if bank=='rvbank'and r['Target']!={ID1:'GJ3470',ID2:'GJ1008'}[i]:raise ValueError('RVBank star')
        if bank=='daceB'and (i!=ID2 or r['target_catname']!='BD-10 47'or r['instrument_name']not in ('ESPRESSO18','ESPRESSO19')):raise ValueError('prior ESPRESSO')
        if not np.isfinite(t)or abs(t-jd)>2e-7:raise ValueError('epoch')
        out.append(dict(id=i,**r))
    return out
def local(bank,stage,code):
    f=OUT/stage/(bank+'.csv.gz');meta=f.with_suffix('.json')
    if f.exists()or meta.exists():return
    entry,=[x for x in SOURCES if x[0]==bank];src=table_path(entry[1])
    if pq.ParquetFile(src).metadata.num_rows!=entry[4]:raise ValueError('source count')
    fields=(' '.join(CAL[bank])if stage=='discovery'else CAL[bank][0]).split()
    labels={t['uid']for t in tags(bank)}
    if bank=='daceB':
        cond=[('spectrum_id','in',sorted(labels)),('target_catname','=','BD-10 47'),('instrument_name','in',['ESPRESSO18','ESPRESSO19'])]
    else:cond=[('recno','in',sorted(map(int,labels))),('Target','in',['GJ3470','GJ1008'])]
    data=pq.read_table(src,columns=fields,filters=cond,use_threads=False).to_pylist()
    rows=verify_local(data,bank,fields);write(f,rows)
    jwrite(meta,dict(utc=now(),stage=stage,lock=code,n=len(rows),output=dig(f),fields=fields))
    print(stage,bank,len(rows),flush=True)
def check_outputs(code,stage):
    z=authorize(code);out=defaultdict(list)
    for req in z['scope']['requests']:
        f=OUT/stage/(req['tag']+'.csv');r=raw(f.with_suffix('.json'))
        if r['output']!=dig(f)or r['url']!=req[stage]or r['lock']!=code or r['stage']!=stage:raise ValueError('HIRES receipt')
        out['new25'].extend(dict(id=req['id'],**q)for q in verify_rows(read(f),req,stage))
    for bank in CAL:
        f=OUT/stage/(bank+'.csv.gz');r=raw(f.with_suffix('.json'))
        fields=(' '.join(CAL[bank])if stage=='discovery'else CAL[bank][0]).split()
        if r['output']!=dig(f)or r['lock']!=code or r['stage']!=stage or r['fields']!=fields:raise ValueError('local receipt')
        a=read(f);v=[{k:r[k]for k in fields}for r in a];q=verify_local(v,bank,fields)
        if q!=a:raise ValueError('local source changed')
        out[bank]=q
    if {k:len(v)for k,v in out.items()}!={'new25':122,'rvbank':68,'daceB':44}:raise ValueError('total')
    return dict(out)
def release(code,stage,gate=None):
    z=authorize(code);pa.set_cpu_count(1);pa.set_io_thread_count(1)
    if stage not in ('preflight','discovery'):raise ValueError('role')
    p=OUT/'clearance.json'
    if stage=='discovery':
        if not gate or dig(p)!=gate:raise ValueError('separate clearance required')
        notice=raw(p)
        for name,h in notice['files'].items():
            if dig(Path(name))!=h:raise ValueError('preflight files')
        q=check_outputs(code,'preflight')
        if notice['allocation']!=code or notice['projection']!=sha(json.dumps(q,sort_keys=True).encode()):raise ValueError('preflight did not match')
    (OUT/stage).mkdir(exist_ok=True,parents=True)
    for bank in CAL:local(bank,stage,code)
    for req in z['scope']['requests']:getone(req,stage,code)
    data=check_outputs(code,stage)
    if stage=='preflight':
        if p.exists():raise FileExistsError
        jwrite(p,dict(utc=now(),allocation=code,counts={k:len(v)for k,v in data.items()},projection=sha(json.dumps(data,sort_keys=True).encode()),files={str(f):dig(f)for f in sorted((OUT/stage).glob('*'))if f.is_file()}))
        print('preflight permit',dig(p))
if __name__=='__main__':
    import sys
    release(*sys.argv[1:])
