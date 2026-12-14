"""Strictly scoped identity, position, wavelength coverage and time queries, no spectral headers."""
from nr_prior import *
from co_query import TAP
from co_time import key
import sp_time
NT=N/'time_lock.json';DATES=N/'time'
COLS='obs_publisher_did,dp_id,obs_creator_did,obs_id,target_name,instrument_name,obs_collection,s_ra,s_dec,t_min,t_max,t_exptime,calib_level,obs_release_date,dataproduct_subtype,em_min,em_max,em_xel,em_res_power'
BANKS=[['harps','adp_dpid tel_object tel_targ_alpha tel_targ_delta mjd_obs drs_bjd exptime'],['rvbank2/table4','recno Target RAJ2000 DEJ2000 BJD'],
       ['dace-J02002+130','rjd instrument_name texp'],['CARMENES J02002+130 and J06000+027','object bjd'],['southern','ep1_dp_ids ep2_dp_ids']]
def selectors():
    s=selected();counts=read(N/'clean_all.csv');z=[]
    assert len(s)==5 and all(x['target_name']in LIST for x in s)
    assert not any(n in ('SNR','RV')for n in COLS.upper().split(','))
    for x in s:
        target=x['target_name'];q=[row for row in counts if row['target_name']==target];n=sum(int(t['n'])for t in q)
        if n<1 or target not in ('GJ3379','GJ9066','LP938-71','TOI-210','TOI-756'):raise ValueError('target')
        if x['block']or 'K2-'in x['campaign']or len([p for p in read(N/'southern.csv')if p['target_name']==target])!=1:raise ValueError('prior use')
        where="dataproduct_type='spectrum' AND calib_level>=2 AND instrument_name in ('HARPS','NIRPS') AND "+STRICT+" AND target_name='"+target+"' AND t_min>=59945. AND t_min<60676. AND obs_creator_did IS NOT NULL AND obs_creator_did NOT LIKE '%TRUNCAT%'"
        sql='SELECT '+COLS+' FROM ivoa.ObsCore WHERE '+where
        z.append(dict(id=x['id'],target=target,gaia=x['source_id'],type='ESO',role=x['role'],n=n,sql=sql))
    s0=next(x for x in read(SP/'guard.csv')if x['target_name']=='Gl83.1')
    if s0['source_id']!=s[1]['source_id']or s0['prior_IR']!='0'or s0['block']or s0['n_obs']!='275':raise ValueError('Gl83.1 alias')
    sql='SELECT '+sp_time.FIELDS+sp_time.FROM+'JOIN caom2.Artifact AS a ON p.planeID = a.planeID WHERE '+sp_time.PUB+" AND a.uri LIKE '%v.fits' AND o.target_name = 'Gl83.1' ORDER BY p.time_bounds_lower ASC"
    z.append(dict(id='n01s',target='Gl83.1',gaia=s0['source_id'],type='CADC',role='protected',n=275,sql=sql))
    if [v['n']for v in z]!=[189,150,54,222,253,275]:raise ValueError('unexpected metadata size')
    return z
def allowed(h):
    if dig(NT)!=h:raise ValueError('time registration')
    z=raw(NT)
    for k,v in z['files'].items():
        p=Path(k)
        if not p.resolve().is_relative_to(Path.cwd())or dig(p)!=v:raise ValueError('input '+k)
    a=selectors()
    if z['requests']!=a or z['prior']!=BANKS:raise ValueError('scope')
    return a
def check(a,s):
    if len(a)!=s['n']:raise ValueError('unexpected count '+str(len(a)))
    bank=s['type']=='ESO';x=next(q for q in selected()if q['source_id']==s['gaia'])
    seen=set()
    for r in a:
        if r['target_name']!=s['target']:raise ValueError('target')
        if bank:
            if list(r)!=COLS.split(',')or 'TRUNCAT'in r['obs_creator_did'].upper():raise ValueError('truncated product')
            code=key(r['obs_publisher_did'])
            if r['dp_id']!=code or r['obs_collection']!=r['instrument_name']or r['instrument_name']not in ('NIRPS','HARPS'):raise ValueError('identity')
            ra=r['s_ra'];dec=r['s_dec'];start=num(r['t_min']);stop=num(r['t_max']);date=r['obs_release_date']
            if num(r['calib_level'])<2 or not 59945.<=start<60676.:raise ValueError('scope')
        else:
            if list(r)!=sp_time.EXPECTED:raise ValueError('bad CADC columns')
            code=sp_time.product(r['uri'])
            if r['product_id']!=code+'v'or r['uri']!='cadc:CFHT/'+code+'v.fits':raise ValueError('identity')
            ra=r['ra'];dec=r['dec'];start=num(r['mjd_start']);stop=num(r['mjd_end']);date=r['public_date']
        if not date or date[:10]>'2026-12-13'or not 57000.<start<=stop<61400. or stop-start>.25:raise ValueError('date')
        sep=min(dist(sky(dict(ra=ra,dec=dec)),pos(x,y))for y in [2000.,2016.,2000.+(start-51544.5)/365.25])
        if sep>55.:raise ValueError('position '+str(sep))
        if code in seen:raise ValueError('duplicate')
        seen.add(code)
    if bank:
        for q in read(N/'clean_all.csv'):
            if q['target_name']!=s['target']:continue
            b=[row for row in a if row['instrument_name']==q['instrument_name']]
            if len(b)!=int(q['n'])or len(set(int(num(x['t_min'])-.5)for x in b))!=int(q['nights']):raise ValueError('nights')
    return True
def ingest(h):
    a=allowed(h);DATES.mkdir(exist_ok=True)
    for s in a:
        p=DATES/(s['id']+'.csv.gz');m=DATES/(s['id']+'.json')
        if m.exists():
            if raw(m).get('output')!=dig(p):raise ValueError('receipt')
            check(read(p),s);continue
        url=TAP if s['type']=='ESO'else sp_time.CADC
        d,b=get(url,dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=s['sql'],MAXREC=str(s['n']+1)),80)
        if d.get('status')!=200 or not b.strip()or b.lstrip().startswith(b'<'):
            jwrite(m,dict(d,problem='TAP response'));raise RuntimeError('service status '+str(d.get('status')))
        q=[{k.lower():v for k,v in row.items()}for row in csv.DictReader(io.StringIO(b.decode('utf-8-sig')))]
        if not q or list(q[0])!=(COLS.split(',')if s['type']=='ESO'else sp_time.EXPECTED):raise ValueError('projection')
        write(p,q);jwrite(m,dict(d,lock=h,output=dig(p),rows=len(q),requested=s['id']))
        check(q,s);print(s['id'],len(q),flush=True);time.sleep(1.5)
if __name__=='__main__':
    import sys
    ingest(sys.argv[1])
