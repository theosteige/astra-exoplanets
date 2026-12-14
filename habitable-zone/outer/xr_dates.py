"""XR ordered audit. The only new astronomical time data are exposure identifiers and clocks."""
from xr_static import *
from xr_metadata import TAB
from ro_dates import local,canonical,GUARDS,project_csv,once,ENDPOINT
from ro_release import parse_rows
import sys,pyarrow as pa
LOCK=XR/'time_lock.json';DATE=XR/'dates'
PRIMARY=['HD 164922','HD 99492'];HIPS=['88348','55848']
def routes(path,n,cols,selector=None,filter_sql=''):
    if selector is None:selector={}
    par={'-source':path,**selector,'-out':','.join(cols),'-out.max':str(n+1),'-out.form':'TSV'}
    names=','.join('"'+x.replace('"','""')+'"'for x in cols)
    sql='SELECT '+names+' FROM "'+path+'" '+filter_sql+' ORDER BY recno'
    q=dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=sql,MAXREC=n+1)
    a=dict(service='asu',url=ENDPOINT,params=par)
    tap=dict(service='tap',url='https://tapvizier.cds.unistra.fr/TAPVizieR/tap/sync',params=q)
    return [a,a,tap,a]
def plan():
    scope=[]
    def add(name,path,cols,ids,n,bjd,off):
        scope.append(dict(id=name,path=path,columns=cols.split(),filters=ids,n=n,time=bjd,offset=off))
    rv='legacy/data/rv/';obs='legacy/results/rv_search/'
    add('cls164',rv+'cls6.parquet','CPS Inst ObID BJD recno',{'CPS':['164922']},742,'BJD',0.)
    add('cls994',rv+'cls6.parquet','CPS Inst ObID BJD recno',{'CPS':['99492']},197,'BJD',0.)
    add('companion',rv+'cls6.parquet','CPS Inst ObID BJD recno',{'CPS':['99491']},242,'BJD',0.)
    add('dace',rv+'followup/dace/363549734.csv.gz','target_catname instrument_name instrument_group rjd date_night file_rootname',{'target_catname':['* 83 Leo B']},603,'rjd',2400000.)
    add('harps',rv+'harps.parquet','main_id_simbad tel_object adp_dpid mjd_obs drs_bjd',{'main_id_simbad':['*  83 Leo B']},94,'drs_bjd',0.)
    add('bank',rv+'rvbank2/table4.parquet','Target recno BJD',{'Target':['HD99492','GJ429']},100,'BJD',0.)
    add('eso','rv_coord/data/eso_p3_harps_post2017_meta.parquet','target_name t_min obs_publisher_did',{'target_name':['HD99492','HD099492']},88,'t_min',2400000.5)
    add('esp','rv_coord/data/eso_p3_espresso_meta.parquet','target_name t_min obs_publisher_did',{'target_name':['G3812355294262255104','G3812355328621651328']},5,'t_min',2400000.5)
    add('prev',obs+'forecast/targets.csv','tic harps_name last_btjd exclude_through_mjd',{'tic':['363549734']},1,'exclude_through_mjd',2400000.5)
    add('forecast',obs+'forecast/metadata.csv','tic target_name instrument_name t_min obs_id obs_publisher_did',{'tic':['363549734']},2,'t_min',2400000.5)
    add('native',obs+'tests/native.parquet','tic t source instrument obs night',{'tic':[363549734]},2,'t',2457000.)
    for k in ('DACE','ESO','ESOonly'):
        add('nights_'+k,obs+'tests/nights_'+k+'.csv','tic source instrument night t',{'tic':['363549734']},2,'t',2457000.)
    add('prior_names',obs+'forecast/peaks.csv','tic name p reduction mode prior_period prior_name',{'tic':['363549734']},13,None,None)
    bjd=['recno','BJD']
    for tag,n,lo,hi,f,offset in [('hn164',314,2456270.,2458490.,TAB[0],[0.,2400000.,2450000.,24500000.]),('hn994',176,2456000.,2460600.,TAB[1],[2400000.])]:
        scope.append(dict(id=tag,path=f,columns=bjd,n=n,filters={},time='BJD',choices=offset,since=lo,until=hi,requests=routes(f,n,bjd)))
    return dict(guards=GUARDS,scope=scope,exclusions='Companion mask and old forecast periods are vetoes only. No RV amplitudes, uncertainties or activity proxies. All prior tests and all photometry stay closed.',floor=9.3)
def verify(code):
    lock=once(LOCK,code);scan=plan()
    if lock['plan']!=scan:raise ValueError('plan')
    print('PASS XR dates',len(lock['files']),len(scan['scope']),[x['n']for x in scan['scope']],flush=True)
    return scan['scope']
def validate(q,rows):
    tag=q['id']
    if len(rows)!=q['n']or any(list(x)!=q['columns']for x in rows):raise ValueError('shape '+tag)
    for k,v in q['filters'].items():
        if any(str(x[k])not in map(str,v)for x in rows):raise ValueError('identity '+tag)
    if tag=='prior_names':
        if not all(num(x['p'])>0 for x in rows):raise ValueError('historical label')
        return None,np.array([])
    if tag in ('cls164','cls994','companion'):
        expected={'cls164':{'j':361,'apf':329,'k':52},'cls994':{'j':154,'k':43},'companion':{'j':191,'k':30,'apf':21}}[tag]
        if Counter(x['Inst']for x in rows)!=expected or len(set(x['recno']for x in rows))!=q['n']:raise ValueError('CPS setup')
    if tag=='dace'and Counter(x['instrument_name']for x in rows)!={'HARPS15':188,'HIRES':213,'HIRES-POST04':154,'HIRES-PRE04':43,'SOPHIE':5}:raise ValueError('aliases')
    if tag=='bank'and Counter(x['Target']for x in rows)!={'HD99492':94,'GJ429':6}:raise ValueError('bank identities')
    raw=np.array([num(x[q['time']])for x in rows])
    if 'requests'in q:
        if sorted(int(x['recno'])for x in rows)!=list(range(1,q['n']+1)):raise ValueError('VizieR labels')
        matches=[o for o in q['choices']if np.all((raw+o>q['since'])&(raw+o<q['until']))]
        if len(matches)!=1:raise ValueError('clock '+tag)
        off=matches[0]
    else:off=q['offset']
    t=raw+off
    if tag=='harps':t=np.where(np.isfinite(t)&(t>2440000.),t,np.array([num(x['mjd_obs'])+2400000.5 for x in rows]))
    if not np.all(np.isfinite(t)&(t>2430000.)&(t<2461800.)):raise ValueError('clock '+tag)
    return off,t
def inspect(q,code):
    f=DATE/(q['id']+'.csv.gz')
    meta=json.loads((DATE/(q['id']+'.json')).read_bytes())
    if meta['lock']!=code or meta['query']!=q or meta['sha']!=dig(f):raise ValueError('date receipt')
    a=read(f);off,t=validate(q,a)
    if off!=meta['offset']:raise ValueError('clock receipt')
    return a,t
def room():
    if shutil.disk_usage('.').free<9.3*1024**3+8*1024**2:raise ValueError('space')
def remote(q,receipt):
    for i,req in enumerate(q['requests']):
        if i:time.sleep(25.)
        room();meta,b=get(req['url'],req['params'],110);receipt['attempts'].append(meta)
        if meta.get('status')in (403,429):raise ValueError('cooldown')
        if meta.get('status')!=200:continue
        rows=parse_rows(req,q,'columns',b)
        if rows is not None:return rows
    raise ValueError('transport')
def capture(code):
    scope=verify(code);room()
    if any(dig(Path('..')/k)!=v for k,v in GUARDS.items()):raise ValueError('earlier register')
    if (XR/'allocation.json').exists():raise ValueError('advanced')
    pa.set_cpu_count(1);pa.set_io_thread_count(1);DATE.mkdir(exist_ok=True)
    for q in scope:
        name=q['id'];f=DATE/(name+'.csv.gz');j=DATE/(name+'.json')
        if j.exists():inspect(q,code);continue
        if f.exists():raise ValueError('uncommitted')
        if name=='hn994':time.sleep(8.)
        room();meta=dict(utc=now(),query=q,lock=code,attempts=[])
        try:
            if 'requests'in q:rows=remote(q,meta)
            elif q['path'].endswith('.parquet'):rows,_=local(q)
            else:rows=project_csv(q)
            rows=canonical(rows);off,t=validate(q,rows)
            if 'requests'in q:rows.sort(key=lambda y:int(y['recno']))
            write(f,rows);meta.update(sha=dig(f),offset=off)
        except Exception as e:
            jwrite(j,dict(meta,error=type(e).__name__,detail=str(e)if isinstance(e,ValueError)and str(e).startswith(('shape ','clock ','identity '))else None));raise
        jwrite(j,meta);inspect(q,code);print(name,len(rows),off,flush=True)
if __name__=='__main__':
    if sys.argv[1]=='verify':verify(sys.argv[2])
    elif sys.argv[1]=='dates':capture(sys.argv[2])
    else:raise ValueError('scope')
