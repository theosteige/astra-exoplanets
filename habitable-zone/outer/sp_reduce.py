"""Reduce only the explicitly authorized earlier SPIRou arm. No archive or reservation path."""
from sp_storage import *
from types import SimpleNamespace
STORAGE_SEAL='dcac87d2ad92f808293073ac2f3c6f7550386267b76eceaa6defa79feb07501c'
PROXIES='BERV TLPEH2O AIRMASS RV_DRIFT WFPDRIFT CCFMFWHM CCFMCONT CCFMBISV SPEMSNR CCFSNRST'.split()
PIPELINES='primary raw minus ccf equal median first second'.split()
def registered():
    return {x['key']:x for x in authorized_storage(STORAGE_SEAL)}
def load():
    idx=registered()
    src=OUT3/'headers.jsonl'
    if not src.is_file()and (SP/'headers.jsonl.gz').exists():data=gzip.decompress((SP/'headers.jsonl.gz').read_bytes())
    else:data=src.read_bytes()
    digest=raw(OUT3/'receipt.json')
    if digest['sha256']!=sha(data)or digest['registration']!=LOCK:raise ValueError('discovery integrity')
    rows=[json.loads(x)for x in data.splitlines()]
    if len(rows)!=len(idx)or {z['key']for z in rows}!=set(idx):raise ValueError('wrong products')
    for x in rows:
        if x['seal']!=LOCK:raise ValueError('wrong seal')
        y=idx[x['key']]
        if any(x[q]!=y[q]for q in ('uri','night','star','id')):raise ValueError('identity or chronology')
        if 'data'in x and set(x['data'])!=set(VALUES+STRINGS):raise ValueError('bad projection')
    return rows,idx
def scatter(a):
    y=np.asanyarray(a)
    return 1.4826*np.median(abs(y-np.median(y)))
def match(y,v):
    # The two PM targets retain the signed declination in OBJECT, while
    # APERO spells out the plus and minus signs in DRSOBJN as P and M.
    label=y['star'];expected=label.replace('-','M').replace('+','P')
    return v.get('OBJECT','').casefold()==label.casefold() and v.get('DRSOBJN','').casefold()==expected.casefold()
def validate(x,y):
    if 'data'not in x:return 'network_or_header'
    d=x['data']
    if d['VERSION']!='0.7.295':return 'version'
    if not match(y,d):return 'object'
    dt=abs(num(d['BJD'])-num(y['approx_bjd']))
    if not dt<.0035:return 'time'
    if not abs(num(d['MJDMID'])-num(y['mjd']))<.0035:return 'UTC'
    if not np.isfinite(num(d['MKT_AERV']))or num(d['MKT_AERV'])<=0:return 'error'
    return ''
def projection(rows,idx,pipe):
    bad=Counter();q=[]
    for x in rows:
        y=idx[x['key']];skip=validate(x,y)
        if skip:bad[skip]+=1;continue
        a=x['data'];t=num(a['BJD']);d=num(a['MKT_AERV'])
        base=num(a['MKT_ARV']);drift=num(a['RV_DRIFT'])*1000.
        if pipe=='ccf':v=num(a['RV_CORR'])*1000.
        elif pipe=='raw':v=base
        elif pipe=='minus':v=base-drift
        else:v=base+drift
        if not np.isfinite(v)or abs(v)>5.e5:bad['velocity']+=1;continue
        q.append(dict(t=t,y=v,e=max(d,1.),group=int(y['night']),key=x['key'],activity=np.array([num(a[k])for k in PROXIES])))
    if not q:return [],bad
    y0=np.median([x['y']for x in q]);width=max(40.,5.*scatter([x['y']for x in q]))
    accepted=[z for z in q if abs(z['y']-y0)<=width];bad['outlier']+=len(q)-len(accepted)
    return accepted,bad
def series(rows,idx,star,pipe='primary'):
    if pipe not in PIPELINES:raise ValueError('unregistered estimator')
    rp=[x for x in rows if x['star']==star];data,counts=projection(rp,idx,pipe);n=len(data)
    if n<5:return None,counts
    obs=[];retained=[]
    for night in sorted(set(v['group']for v in data)):
        sub=sorted((z for z in data if z['group']==night),key=lambda z:z['t'])
        if pipe in ('first','second'):
            if len(sub)<2:continue
            mid=len(sub)//2;sub=sub[:mid]if pipe=='first'else sub[mid:]
        t,y,e=np.array([[q[k]for q in sub]for k in ['t','y','e']])
        w=1./e**2
        if pipe in ('equal','median'):w=np.ones_like(w)
        wn=w/sum(w);v=np.median(y)if pipe=='median'else y@wn
        scatter2=((y-v)**2@wn)*(wn@wn)
        ee=np.sqrt(max(1./sum(w),scatter2)+2.**2)
        values=np.column_stack([q['activity']for q in sub])
        proxy=np.array([np.nanmedian(v)if np.isfinite(v).any()else np.nan for v in values])
        obs.append((t@wn,v,ee,len(sub),night,proxy))
        retained+=list(q['key']for q in sub)
    if not obs:return None,counts
    t,y,e,nexp,group=np.asarray([r[:5]for r in obs],dtype=float).T;act=np.vstack([r[5]for r in obs])
    entry=next(x for x in read(SP/'stars.csv')if x['star']==star)
    params={k:num(x)for k,x in entry.items()if k not in ['id','role','star']}
    return SimpleNamespace(star=star,label=star,id=entry['id'],params=params,t=t,y=y-np.median(y),center=np.median(y),err=e,nexp=nexp,night=group.astype(int),act=act,pipe=pipe,
                           retained=retained,total=len(rp),accepted=n),counts
def subset(s,mask):
    a=vars(s).copy()
    for k in ('t','y','err','nexp','night','act'):a[k]=a[k][mask]
    return SimpleNamespace(**a)
def run():
    records,idx=load();log=[];qc=[]
    for name in PLAN:
        for p in PIPELINES:
            s,bad=series(records,idx,name,p)
            qc.append(dict(star=name,variant=p,reason_counts=json.dumps(dict(bad),sort_keys=True)))
            if s is None:continue
            log.append(dict(star=name,variant=p,input=s.total,quality=s.accepted,used=len(s.retained),nights=len(s.t),span=np.ptp(s.t),median=s.center,mad=scatter(s.y),sigma=np.median(s.err),id_digest=sha(' '.join(s.retained).encode())))
            if p=='primary':print(name,s.total,s.accepted,len(s.t),np.round([s.center,scatter(s.y),np.median(s.err)],3),dict(bad))
    write(SP/'qc.csv',qc);write(SP/'reduction.csv',log)
if __name__=='__main__':run()
