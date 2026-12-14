"""Date-only reconciliation, separately from any science release."""
from ro_power import *
from gp_dates import CAT,parse_tsv,GUARDS,ENDPOINT,local
from jr_release import once
import sys
import pyarrow as pa,pyarrow.csv as pc,pyarrow.compute as pac
LOCK=RO/'time_lock.json';DATES=RO/'dates';BANK='legacy/results/rv_search/'
def plan():
    rows=[]
    def add(label,path,cols,filt,n,time,offset):
        rows.append(dict(id=label,path=path,columns=cols.split(),filters=filt,n=n,time=time,offset=offset))
    add('dace','legacy/data/rv/followup/dace/39554091.csv.gz','target_catname instrument_name instrument_group rjd date_night file_rootname',{'target_catname':['HD 176986']},733,'rjd',2400000.)
    add('prior_targets',BANK+'forecast/targets.csv','tic harps_name last_btjd exclude_through_mjd',{'tic':['39554091']},1,'exclude_through_mjd',2400000.5)
    add('forecast',BANK+'forecast/metadata.csv','tic target_name instrument_name t_min obs_id obs_publisher_did',{'tic':['39554091']},53,'t_min',2400000.5)
    add('native',BANK+'tests/native.parquet','tic t source instrument obs night',{'tic':[39554091]},74,'t',2457000.)
    for key,n in [('DACE',38),('DACEonly',19),('ESO',38),('ESOonly',37)]:
        add('nights_'+key,BANK+'tests/nights_'+key+'.csv','tic source instrument night t',{'tic':['39554091']},n,'t',2457000.)
    add('harps','legacy/data/rv/harps.parquet','main_id_simbad adp_dpid mjd_obs drs_bjd',{'main_id_simbad':['HD 176986']},324,'drs_bjd',0.)
    add('bank','legacy/data/rv/rvbank2/table4.parquet','Target recno BJD',{'Target':['HD176986']},243,'BJD',0.)
    path='rv_coord/data/eso_p3_harps_post2017_meta.parquet'
    add('eso',path,'target_name t_min obs_publisher_did',{'target_name':['HD 176986','HD176986']},236,'t_min',2400000.5)
    add('eso328',path,'target_name t_min obs_publisher_did',{'target_name':['GJ328']},17,'t_min',2400000.5)
    labels=read('gaps/dates/labels.csv.gz');rids=sorted(int(x['recno'])for x in labels if x['Target']=='GJ328')
    if rids!=list(range(1,131))or len(labels)!=371:raise ValueError('published labels')
    fields=['recno','Target','BJD']
    params={'-source':CAT,'recno':'1..130','-out':','.join(fields),'-out.max':'131','-out.form':'TSV'}
    sites=[ENDPOINT,'https://vizier.cds.unistra.fr/viz-bin/asu-tsv','https://vizier.u-strasbg.fr/viz-bin/asu-tsv']
    rows.append(dict(id='gaps328',sites=sites,params=params,columns=fields,filters={'Target':['GJ328']},time='BJD',offset=2400000.,n=130))
    hist=json.loads((RO/'history.json').read_bytes())
    if any(x['matches'] for x in hist['roles'])or any(x['matched']or x['minimum']<400. for x in hist['hn']):raise ValueError('priority')
    return dict(projections=rows,guards=GUARDS,retained_dates=['q08','q09','QR HARPS and ESO masks','GG HN history only','GP HN dates only'],reserve='No science, no light curves, no RV pipeline metadata beyond existing setup identities.')
def verify(code):
    m=once(LOCK,code);q=plan()
    if m['scope']!=q:raise ValueError('request drift')
    print('PASS',len(m['files']),len(q['projections']),[x['n']for x in q['projections']],flush=True)
    return q['projections']
def project_csv(a):
    f=H/a['path'].removeprefix('legacy/');cols=a['columns']
    if f.is_symlink()or not f.resolve().is_relative_to(H.resolve()):raise ValueError('outside')
    tab=pc.read_csv(f,read_options=pc.ReadOptions(use_threads=False),convert_options=pc.ConvertOptions(include_columns=cols,column_types={k:pa.string()for k in cols}))
    for key,values in a['filters'].items():tab=tab.filter(pac.is_in(tab[key],value_set=pa.array(values)))
    return tab.to_pylist()
def canonical(rows):
    return [{k:str(x)for k,x in r.items()}for r in rows]
def validate(a,rows):
    if len(rows)!=a['n']or any(list(r)!=a['columns']for r in rows):raise ValueError('shape '+a['id'])
    for field,allowed in a['filters'].items():
        if any(str(r[field])not in map(str,allowed)for r in rows):raise ValueError('ID '+a['id'])
    if a['id']=='dace'and Counter(x['instrument_name']for x in rows)!={'HARPS03':300,'HARPS15':430,'CORAVEL':3}:raise ValueError('DACE mask')
    if a['id']=='gaps328'and sorted(int(x['recno'])for x in rows)!=list(range(1,131)):raise ValueError('GAPS ID')
    t=np.asarray([num(r[a['time']])+a['offset']for r in rows])
    if a['id']=='harps':
        t=np.where(np.isfinite(t)&(t>2440000),t,np.array([num(r['mjd_obs'])+2400000.5 for r in rows]))
    lo=2430000. if a['id']=='dace'else 2440000.
    if a['id']=='gaps328':lo=2457300.
    if not (np.isfinite(t)&(t>lo)&(t<2461800.)).all():raise ValueError('clock '+a['id'])
    return t
def inspect(a,code):
    p=DATES/(a['id']+'.csv.gz');doc=json.loads((DATES/(a['id']+'.json')).read_bytes())
    if doc['scope']!=a or doc['code']!=code or doc['sha']!=dig(p):raise ValueError('receipt')
    rows=read(p);return rows,validate(a,rows)
def remote(a,log):
    for i,site in enumerate(a['sites']):
        if i:time.sleep(20)
        m,b=get(site,a['params'],150)
        log['http'].append(m)
        if m.get('status')in (403,429):raise ValueError('cooldown')
        if m.get('status')!=200:continue
        lines=b.splitlines();ls=[x for x in lines if x and not x.startswith(b'#')]
        m['noncomments']=len(ls)
        if not b.startswith(b'#')or not ls:continue
        return parse_tsv(b,a['columns'])
    raise ValueError('transport')
def retrieve(code):
    if any(dig(Path('..')/k)!=h for k,h in GUARDS.items()):raise ValueError('other guards')
    if (RO/'allocation.json').exists():raise ValueError('late')
    specs=verify(code);pa.set_cpu_count(1);pa.set_io_thread_count(1)
    DATES.mkdir(exist_ok=True)
    for a in specs:
        p=DATES/(a['id']+'.csv.gz');j=DATES/(a['id']+'.json')
        if j.exists():inspect(a,code);continue
        if p.exists():raise ValueError('partial')
        log=dict(utc=now(),code=code,scope=a,http=[])
        try:
            if a['id']=='gaps328':rows=remote(a,log)
            elif a['path'].endswith('.parquet'):rows,_=local(a)
            else:rows=project_csv(a)
            rows=canonical(rows);validate(a,rows)
            write(p,rows);log['sha']=dig(p)
        except Exception as e:
            jwrite(j,dict(log,error=type(e).__name__,detail=str(e)if type(e)==ValueError and str(e).startswith(('clock ','shape ','ID '))else None));raise
        jwrite(j,log);inspect(a,code);print(a['id'],len(rows),flush=True)
if __name__=='__main__':
    if sys.argv[1]=='verify':verify(sys.argv[2])
    elif sys.argv[1]=='fetch':retrieve(sys.argv[2])
    else:raise ValueError('command')
