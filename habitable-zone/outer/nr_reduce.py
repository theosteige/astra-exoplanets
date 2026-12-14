"""Reduce only authenticated ESO D records to per-instrument, per-night velocities."""
from nr_fetch import *
from types import SimpleNamespace
from sp_reduce import scatter
SEAL_NR='fb3c59ad80e87468d7fa474b8de12418b8dd29bcad1e08f864b283e722b454cc'
PREVERIFIED='2026-12-14T05:26:44+00:00'
PROX=('berv','width','contrast','bis','airmass','drift','seeing','humidity','h2o','snr')
PIPES=('main','equal','median','first','last','nonly','honly','strict')
def lookup():
    rows=authorize(SEAL_NR);index={v['uid']:v for v in rows}
    for i in range(5):
        for t in read(DATES/('n%02d.csv.gz'%i)):
            if t['dp_id']in index:index[t['dp_id']]=dict(index[t['dp_id']],record=t)
    if not all('record'in v for v in index.values()):raise ValueError('unmatched')
    return index
def receipt(v,k):
    if v['seal']!=SEAL_NR or v['uid']!=k['uid']or v['id']!=k['id']or v['star']!=k['star']or v['era']!=k['instrument']or v['night']!=k['night']:raise ValueError('identity')
    if datetime.datetime.fromisoformat(v['utc'])<datetime.datetime.fromisoformat(PREVERIFIED):raise ValueError('before verification')
    if 'data'not in v:return
    z=v['attempts'][-1]
    if z['status']not in (200,206)or z['limit']not in LIMITS or not v['header_size']<=z['n']<=z['limit']:raise ValueError('range')
    if set(v['data'])!=set(NUM+TEXT)or not re.fullmatch('[0-9a-f]{64}',v['header_sha']):raise ValueError('projection')
def load():
    idx=lookup();f=DEST/'headers.jsonl';rec=raw(DEST/'receipt.json')
    b=f.read_bytes()if f.exists()else gzip.decompress((N/'headers.jsonl.gz').read_bytes())
    if sha(b)!=rec['sha256']or rec['seal']!=SEAL_NR or rec['total']!=614:raise ValueError('unverified receipt')
    rows=list(map(json.loads,b.splitlines()))
    if [r['uid']for r in rows]!=list(idx):raise ValueError('roster')
    for r in rows:receipt(r,idx[r['uid']])
    return rows,idx
def field(d,*keys):
    for k in keys:
        v=num(d.get(k))
        if np.isfinite(v):return v
    return np.nan
def extract(r,v):
    receipt(r,v)
    if 'data'not in r:return None,'response'
    d=r['data'];c=v['record'];inst=v['instrument']
    if d['ARCFILE']!=v['uid']+'.fits' or d['PRODCATG']!='SCIENCE.SPECTRUM':return None,'archive'
    if inst!=d['INSTRUME'].upper():return None,'instrument'
    if inst=='NIRPS':
        if d['ESO PRO CATG']!='S1D_FINAL_A'or not d['PROCSOFT'].startswith('nirps/')or d['ESO PRO REC1 PIPE ID']!=d['PROCSOFT']:return None,'reduction'
        if d['ESO QC SCIRED CHECK']not in ('1','T','True','TRUE'):return None,'pipeline_qc'
        if d['ESO INS MODE']not in ('HE','HA'):return None,'mode'
    else:
        if not d['PROCSOFT'].startswith(('HARPS_','EGGS_')):return None,'reduction'
        if not d['ESO INS MODE']:return None,'mode'
    if d['OBJECT'].strip().casefold()!=v['star'].lower():return None,'name'
    midpoint=field(d,'MJD-OBS');t=field(d,'ESO QC BJD','ESO DRS BJD')
    if not abs(midpoint-num(c['t_min']))<.0005:return None,'utc'
    if not abs(t-num(v['bjd']))<.004:return None,'bjd'
    marker=' '.join(d.get(k,'')for k in TEXT)
    if 'TRUNCAT'in marker.upper()or 'TRUNCAT'in c['obs_creator_did'].upper():return None,'truncated'
    if num(c['t_min'])>=60676. or int(v['chile'])!=int(num(v['mjd'])-.5):return None,'date'
    a,b=field(d,'RA'),field(d,'DEC')
    if np.isfinite(a+b):
        delta=dist(vec(a,b),vec(num(c['s_ra']),num(c['s_dec'])))
        if delta>90.:return None,'position'
    y=field(d,'ESO QC CCF RV','ESO DRS CCF RVC')*1.e3;e=field(d,'ESO QC CCF RV ERROR','ESO DRS CCF NOISE')*1.e3
    if not np.isfinite(y):return None,'no_velocity'
    if not np.isfinite(e)or e<=0.:return None,'no_error'
    if e>100.:return None,'large_error'
    if abs(y)>5.e5 or y==0.:return None,'velocity'
    vals=[field(d,'ESO QC BERV','ESO DRS BERV'),field(d,'ESO QC CCF FWHM','ESO DRS CCF FWHM'),field(d,'ESO QC CCF CONTRAST','ESO DRS CCF CONTRAST'),
          field(d,'ESO QC CCF BIS SPAN','ESO QC CCF BIS','ESO QC CCF BISSPAN','ESO DRS BIS SPAN'),field(d,'ESO TEL AIRM START','AIRMASS'),
          field(d,'ESO QC DRIFT RV','ESO QC DRIFT MEAN','ESO DRS DRIFT RV USED','ESO DRS DRIFT RV'),field(d,'ESO TEL AMBI FWHM START'),field(d,'ESO TEL AMBI RHUM'),
          field(d,'ESO QC TELLURIC H2O','ESO QC TELLURIC WATER'),field(d,'SNR','ESO QC ORDER30 SNR','ESO QC ORDER50 SNR')]
    assert len(vals)==len(PROX)
    return dict(star=v['star'],uid=v['uid'],t=t,y=y,e=e,inst=inst,night=int(v['night']),act=np.asarray(vals),mask=d['ESO QC CCF MASK']or d['ESO DRS CCF MASK'],version=d['PROCSOFT'],mode=d['ESO INS MODE']or d['ESO INS1 MODE']or d['ESO INS2 MODE']),'accepted'
def extract_all(rows,idx):
    acc=[];dbg=[];stats=Counter()
    for v in rows:
        r=idx[v['uid']];x,flag=extract(v,r);d=v.get('data',{})
        if x is not None:acc.append(x)
        name=r['star'];inst=r['instrument'];label=d.get('OBJECT','')
        stats[(name,inst,label,d.get('PROCSOFT',''),d.get('ESO PRO CATG',''),d.get('ESO INS MODE',''),d.get('ESO QC CCF MASK','')or d.get('ESO DRS CCF MASK',''),flag)]+=1
        dbg.append(dict(star=name,inst=inst,uid=v['uid'],outcome=flag,utc_s=(num(d.get('MJD-OBS'))-num(r['record']['t_min']))*86400.,
                        bjd_s=(field(d,'ESO QC BJD','ESO DRS BJD')-num(r['bjd']))*86400.,response=v.get('error','OK')))
    table=[dict(star=a,inst=b,label=c,software=d,category=e,mode=f,mask=g,decision=h,n=n)for (a,b,c,d,e,f,g,h),n in stats.items()]
    return acc,dbg,table
def trim(vals,star,pipe):
    usable=[];counts=Counter()
    for k in ('NIRPS','HARPS'):
        if (pipe=='nonly'and k!='NIRPS')or (pipe=='honly'and k!='HARPS'):continue
        x=[z for z in vals if z['star']==star and z['inst']==k]
        if not x:continue
        y=np.asarray([z['y']for z in x]);mid=np.median(y)
        floor=1100. if star=='TOI-756'else 200.;width=max(8.*scatter(y),floor)
        for v in x:
            if abs(v['y']-mid)>width:counts['broad']+=1;continue
            if pipe=='strict'and v['e']>30.:counts['uncertainty']+=1;continue
            usable.append(v)
    return usable,dict(counts)
def make(vals,star,pipe='main'):
    usable,counts=trim(vals,star,pipe);a=defaultdict(list)
    for v in usable:a[(v['night'],v['inst'])].append(v)
    stats=[];kept=[]
    for (night,inst),data in a.items():
        data=sorted(data,key=lambda v:v['t'])
        if pipe in ('first','last'):
            if len(data)<2:continue
            j=len(data)//2;data=data[:j]if pipe=='first'else data[j:]
        t,y,e=np.array([[d[k]for d in data]for k in ('t','y','e')]);e=np.maximum(e,1.)
        w=1./e**2
        if pipe in ('equal','median'):w=np.ones_like(w)
        u=w/w.sum();b=float(np.median(y))if pipe=='median'else u@y
        err=np.sqrt(max((u@u)*(u@(y-b)**2),(u**2)@e**2)+2.**2)
        act=np.column_stack([v['act']for v in data]);proxy=np.array([np.nanmedian(x)if np.isfinite(x).any()else np.nan for x in act])
        stats.append(dict(y=b,t=u@t,e=err,act=proxy,night=night,inst=inst,n=len(data)))
        kept.extend(r['uid']for r in data)
    if not stats:return None,counts
    stats.sort(key=lambda v:v['t'])
    def vec_of(k):return np.array([z[k]for z in stats])
    y=vec_of('y');inst=vec_of('inst');centers={}
    for v in np.unique(inst):
        ok=inst==v;centers[v]=float(np.median(y[ok]));y[ok]-=centers[v]
    x=next(r for r in selected()if r['target_name']==star)
    par=dict(mass=num(x['mass']),inner=num(x['pin']),outer=num(x['pout']),conservative=num(x['prun']),maximum=num(x['pmax']))
    return SimpleNamespace(star=star,id=x['id'],t=vec_of('t'),y=y,err=vec_of('e'),inst=inst,night=vec_of('night'),nexp=vec_of('n'),act=vec_of('act'),params=par,
                         pipe=pipe,centers=centers,used=kept),counts
def subset(s,m):
    d=vars(s).copy()
    for k in ('t','y','err','inst','night','act','nexp'):d[k]=d[k][m]
    return SimpleNamespace(**d)
def run():
    rows,idx=load();values,debug,log=extract_all(rows,idx)
    write(N/'qc.csv.gz',debug);write(N/'pipelines.csv',log);summary=[]
    for name in LIST:
        for pipe in PIPES:
            s,bad=make(values,name,pipe)
            if s is None:continue
            for inst in set(s.inst.tolist()):
                m=s.inst==inst
                summary.append(dict(star=name,pipe=pipe,inst=inst,kept=int(s.nexp[m].sum()),nights=int(sum(m)),span=np.ptp(s.t[m]),center=s.centers[inst],
                          mad=scatter(s.y[m]),err=np.median(s.err[m]),drop=json.dumps(bad,sort_keys=True),uid_hash=sha(' '.join(sorted(s.used)).encode())))
                if pipe=='main':print(name,inst,sum(m),np.round([scatter(s.y[m]),np.median(s.err[m])],2),bad)
    if summary:write(N/'reduction.csv',sorted(summary,key=lambda x:(x['star'],x['pipe'],x['inst'])))
if __name__=='__main__':run()
