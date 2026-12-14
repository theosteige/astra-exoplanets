"""Date-only and label-only GP companion audit, completely closed to velocity fields."""
from gp_dates import CAT,ENDPOINT,GUARDS,parse_tsv,local
from nv_base import *
from jr_release import once
import sys,pyarrow as pa
U=Path('harpn649');LOCK=U/'time_lock.json';D=U/'dates';GP=Path('gaps')
def plan():
    x=[];q=read(GP/'dates/labels.csv.gz')
    idx=sorted(int(r['recno'])for r in q if r['Target']=='GJ649')
    if idx!=list(range(131,278))or len(q)!=371:raise ValueError('label ledger')
    def add(id,path,cols,n,filters,clock):x.append(dict(id=id,path=path,columns=cols.split(),n=n,filters=filters,clock=clock))
    add('cls','legacy/data/rv/cls6.parquet','CPS Inst ObID BJD recno',81,{'CPS':['hip83043']},'BJD')
    add('vis','rv_neon/data/carmenes_rvs.parquet','object bjd',55,{'object':['J16581+257']},'bjd')
    add('har','legacy/data/rv/harps.parquet','main_id_simbad adp_dpid mjd_obs drs_bjd',5,{'main_id_simbad':['BD+25  3173']},'drs_bjd')
    add('bank','legacy/data/rv/rvbank2/table4.parquet','Target recno BJD',5,{'Target':['GJ649']},'BJD')
    add('p3','rv_coord/data/eso_p3_harps_post2017_meta.parquet','target_name t_min obs_publisher_did',5,{'target_name':['Gl649']},'t_min')
    for h in json.loads((U/'late.json').read_bytes())['other_HN']:
        key=h['key'];name='C2'if key=='target_catname'else'D';clock='obs_start_mjd'if name=='C2'else'BJD'
        add('guard_'+name,h['table'],key+' '+clock,h['n'],{key:sorted(h['limits'])},clock)
    eq={'-source':CAT,'recno':'131..277','-out':'recno,Target,BJD','-out.max':'148','-out.form':'TSV'}
    x.append(dict(id='gaps',endpoint=ENDPOINT,params=eq,columns=['recno','Target','BJD'],n=147,clock='BJD'))
    return dict(guards=GUARDS,host='GJ 649',tic=236743275,prior_splits='locked',projections=x)
def verify(code):
    v=once(LOCK,code)
    x=plan()
    if x!=v['scope']:raise ValueError('request change')
    q=x['projections']
    print('PASS',len(v['files']),len(q),[a['n']for a in q],flush=True)
    return q
def columns(a,r):
    if len(r)!=a['n']or any(list(x)!=a['columns']for x in r):raise ValueError('shape '+a['id'])
    if any(x[k]not in allowed for x in r for k,allowed in a.get('filters',{}).items()):raise ValueError('identity '+a['id'])
    if a['id']=='gaps'and (sorted(int(x['recno'])for x in r)!=list(range(131,278))or any(x['Target']!='GJ649'for x in r)):raise ValueError('publication indices')
    if a['id'].startswith('guard'):
        key=a['columns'][0];guard,=[g for g in json.loads((U/'late.json').read_bytes())['other_HN']if g['key']==key]
        if dict(Counter(x[key]for x in r))!=guard['counts']:raise ValueError('previous index')
    t=np.asarray([num(x[a['clock']])for x in r])
    if a['id']in ('p3','guard_C2'):possible=[2400000.5]
    elif a['id']=='gaps':possible=[2400000.]
    elif a['id']=='guard_D':possible=[0.,2400000.,2450000.]
    else:possible=[0.]
    c=[z for z in possible if np.all(np.isfinite(t)&(t+z>2448500.)&(t+z<2462000.))]
    if len(c)!=1:raise ValueError('clock '+a['id'])
    if a['id']=='gaps'and not np.all((t+c[0]>=2455800.)&(t+c[0]<2459800.)):raise ValueError('era')
    return c[0]
def inspect(code,a):
    m=json.loads((D/(a['id']+'.json')).read_bytes());p=D/(a['id']+'.csv.gz')
    if m['scope']!=a or m['seal']!=code or m['sha']!=dig(p):raise ValueError('receipt')
    v=read(p)
    if m['offset']!=columns(a,v):raise ValueError('offset')
    return v,m['offset']
def getdates(code):
    if any(dig(Path('..')/k)!=h for k,h in GUARDS.items()):raise ValueError('guard changed')
    pa.set_cpu_count(1);pa.set_io_thread_count(1)
    q=verify(code)
    D.mkdir(exist_ok=True)
    for a in q:
        m=D/(a['id']+'.json');p=D/(a['id']+'.csv.gz')
        if m.exists():inspect(code,a);continue
        if p.exists():raise ValueError('partial')
        log=dict(utc=now(),scope=a,seal=code,attempts=[])
        try:
            if a['id']!='gaps':v,_=local(a)
            else:
                for i in range(3):
                    r,b=get(a['endpoint'],a['params'],95)
                    log['attempts'].append(r)
                    if r.get('status')in (403,429):raise ValueError('cooldown')
                    if r.get('status')==200 and b.strip().startswith(b'#'):break
                    if i<2:time.sleep(8.+8.*i)
                if r.get('status')!=200:raise ValueError('transport')
                v=parse_tsv(b,a['columns'])
            off=columns(a,v)
        except Exception as e:
            jwrite(m,dict(log,issue=type(e).__name__));raise
        write(p,v);jwrite(m,dict(log,offset=off,sha=dig(p),n=len(v)))
        inspect(code,a);print(a['id'],len(v),off,flush=True)
if __name__=='__main__':
    if sys.argv[1]=='verify':verify(sys.argv[2])
    elif sys.argv[1]=='dates':getdates(sys.argv[2])
    else:raise ValueError('scope')
