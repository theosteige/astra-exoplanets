"""Guarded ESO identity, observation date and prior-table projection. No spectroscopy."""
from co_safety import *
import co_candidate_counts as aux
from co_counts import SEL
FIELDS='obs_publisher_did,target_name,instrument_name,obs_collection,s_ra,s_dec,t_min,t_max,t_exptime,calib_level,obs_release_date'
PATTERN=re.compile(r'(ADP\.\d{4}-[01]\d-[0-3]\dT\d{2}:\d{2}:\d{2}\.\d{3})')
OLD=[('harps','adp_dpid tel_object main_id_simbad tel_targ_alpha tel_targ_delta mjd_obs drs_bjd exptime'),
     ('rvbank2/table4','recno Target RAJ2000 DEJ2000 BJD'),
     ('cls6','recno CPS Inst ObID BJD')]
def current_ids():
    table=shortlist();flags=read(C/'actual.csv.gz')
    assert set(x['host']for x in flags)==set(NAMES)and not any(x['mode']=='veto'and x['hit']=='1'for x in flags)
    out=[]
    for i,(z,k)in enumerate(zip(table,TIC)):
        matches=[x for x in read(C/'joint.csv')if x['target']==z['target_name']]
        assert matches and all(num(x['sep'])<120.1 for x in matches)
        for archive in ['CORALIE','ESO-P3']:
            if archive=='CORALIE':
                e=int(z['n']);where=SEL+" and target_name='"+z['target_name']+"'"
            else:e=sum(int(x['n'])for x in matches);where=aux.selection([z])
            q='SELECT '+FIELDS+' FROM ivoa.ObsCore WHERE '+where
            out.append(dict(id='c%02d'%i,host=z['target_name'],tic=k,source=archive,expected=e,sql=q))
    return out
def allowed(code):
    f=C/'time_lock.json';d=json.loads(f.read_bytes())
    if dig(f)!=code or d['prior']!=[list(r)for r in OLD]:raise ValueError('registration')
    for name,h in d['files'].items():
        p=Path(name)
        if not p.resolve().is_relative_to(Path.cwd())or dig(p)!=h:raise ValueError('dependency '+name)
    z=current_ids()
    if d['requests']!=z:raise ValueError('scope')
    return z
def key(txt):
    z=PATTERN.search(txt)
    if not z:raise ValueError('publisher identity')
    return z[1]
def tdb(val):
    t=num(val)
    if 0.<t<30000.:t+=2450000.
    if 30000.<t<90000.:t+=2400000.
    if not 2430000.<t<2462000.:raise ValueError('time reference')
    return t
def prior_extract():
    # Project only positional columns first; use sky selectors on the approved metadata fields.
    a=shortlist();pts=np.array([sky(x)for x in a]);tree=cKDTree(pts)
    source=H/'data/rv';hist=[];receipts=[]
    cls=project(source/'cls2.parquet',['CPS','_RA','_DE','SimbadName'])
    code={x['CPS']:i for x in cls if sky(x)is not None for i,p in enumerate(pts)if np.linalg.norm(sky(x)-p)*206265.<120}
    if len(code)!=1 or set(code.values())!={2}:raise ValueError('CLS bank identity')
    for label,fields in OLD:
        p=source/(label+'.parquet');tab=pq.read_table(p,columns=fields.split(),use_threads=False)
        if label=='cls6':
            hits=[(j,code[r])for j,r in enumerate(tab['CPS'].to_pylist())if r in code]
        else:
            aa,dd=('tel_targ_alpha','tel_targ_delta')if label=='harps'else ('RAJ2000','DEJ2000')
            ra,dec=(tab[w].to_numpy(zero_copy_only=False).astype('float64')for w in [aa,dd])
            valid=np.flatnonzero(np.isfinite(ra+dec));d,ix=tree.query(vec(ra[valid],dec[valid]))
            hits=[(int(j),int(i))for j,i,v in zip(valid,ix,d)if v*206265.<120.]
        projected=tab.take(pa.array([j for j,i in hits])).to_pylist()
        receipts.append(dict(bank=label,columns=fields,count=len(tab),matches=len(hits),projection=sha(json.dumps(projected,sort_keys=True,default=str).encode())))
        if label!='cls6':
            bank='HARPS-legacy'if label=='harps'else 'HARPS-RVBank'
            expected={x['target']:int(x[bank])for x in read(C/'other.csv')}
            assert [sum(i==v for j,i in hits)for v in range(len(a))]==[expected[k]for k in NAMES]
        for (j,i),x in zip(hits,projected):
            if label=='harps':
                obskey=key(x['adp_dpid']);jd=2400000.5+num(x['mjd_obs'])+num(x['exptime'],0.)/172800.
                bj=num(x['drs_bjd']);inst='HARPS';who=str(x.get('tel_object'))
                if not np.isfinite(jd):jd=tdb(bj)
                if np.isfinite(bj) and 2430000.<bj<2462000. and abs(bj-jd)>.10:raise ValueError('legacy time mismatch')
            else:
                obskey='';jd=tdb(x['BJD']);bj=jd;inst=x.get('Inst','HARPS');who=str(x.get('Target',x.get('CPS')))
            hist.append(dict(id='c%02d'%i,target=NAMES[i],source=label,instrument=inst,alias=who,record_id=x.get('recno',j),row=j,adp=obskey,jd_proxy=round(jd,9),bjd=round(bj,9)if np.isfinite(bj)else ''))
    return hist,receipts
def dp_history():
    out=set();base=H/'data/rv/followup'
    for t in ('espresso','harps'):
        for f in (base/t).rglob('*'):
            q=PATTERN.search(f.name)
            if q:out.add(q[1])
    for tag,f in files():
        if not tag.startswith(('rv_coord','rv_neon')):continue
        if 'dp_id'in columns(f):
            for x in project(f,['dp_id']):
                k=PATTERN.search(str(x['dp_id']))
                if k:out.add(k[1])
    return out
def historical(code):
    allowed(code)
    z=C/'dates';z.mkdir(exist_ok=True);f=z/'past.csv.gz';h=z/'past.json'
    if f.is_file():
        if raw(h).get('output')!=dig(f):raise ValueError('prior projection digest')
        return
    history,receipt=prior_extract();dp=dp_history()
    write(f,history);p=z/'previous_ids.csv.gz';write(p,[dict(adp=q)for q in sorted(dp)])
    jwrite(h,dict(utc=now(),allocation=code,output=dig(f),previous_ids=dig(p),sources=receipt))
    print('previous',len(history),len(dp),'identities',flush=True)
def raw(f):return json.loads(f.read_bytes())
def fetch(req):
    d,b=get(aux.base.TAP,dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=req['sql'],MAXREC=str(req['expected']+1)),90)
    if d.get('status')==429:raise RuntimeError('service cooldown')
    if d.get('status')!=200 or not b.strip()or b.strip().startswith(b'<'):raise ValueError('TAP status '+str(d.get('status')))
    r=csv.DictReader(io.StringIO(b.decode('utf-8-sig')))
    if [y.lower()for y in r.fieldnames]!=FIELDS.split(','):raise ValueError('return schema')
    rows=[{k.lower():v for k,v in x.items()}for x in r]
    return d,rows
def confirm(req,rows):
    if len(rows)!=req['expected']:raise ValueError('count disagreement '+str((len(rows),req['expected'])))
    host=shortlist()[NAMES.index(req['host'])];pt=sky(host)
    aliases={(x['target_name'],x['instrument_name'])for x in read(C/'joint.csv')if x['target']==req['host']}
    if req['source']=='CORALIE':aliases={(req['host'],'CORALIE')}
    seen=set()
    for x in rows:
        adp=key(x['obs_publisher_did']);date=num(x['t_min'])
        if adp in seen or not 50500.<date<61390.:raise ValueError('invalid identity/time')
        if (x['target_name'],x['instrument_name'])not in aliases:raise ValueError('label mismatch')
        if (x['obs_release_date']or '')[:10]>'2026-12-13':raise ValueError('changed release date')
        sep=np.linalg.norm(pt-sky(dict(ra=x['s_ra'],dec=x['s_dec'])))*206265.
        if not sep<120.1 or num(x['calib_level'])<2:raise ValueError('pointing or level')
        seen.add(adp)
    return sorted(rows,key=lambda v:(num(v['t_min']),v['obs_publisher_did']))
def run(code):
    rows=allowed(code);historical(code)
    for s in rows:
        name=s['id']+'_'+s['source'];p=C/'dates'/(name+'.csv.gz');m=p.with_suffix('.json')
        if p.exists():
            if raw(m)['extracted']!=dig(p):raise ValueError('changed projection')
            confirm(s,read(p));continue
        meta,z=fetch(s);z=confirm(s,z)
        write(p,z);jwrite(m,dict(meta,allocation=code,extracted=dig(p)))
        print(name,len(z),flush=True);time.sleep(2.)
if __name__=='__main__':
    import sys
    run(sys.argv[1])
