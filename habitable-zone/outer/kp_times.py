"""KOA TAP identity and date rows only. Public product list requests query metadata only."""
from kp_hosts import *
COLUMNS='koaid,filehand,targname,ra,dec,date_obs,mjd_obs,exptime,elaptime,koaimtyp,datlevel,propint,semid'
LIST='https://koa.ipac.caltech.edu/cgi-bin/KoaAPI/nph-getL1list'
def authorized(code):
    f=P/'time_lock.json'
    if dig(f)!=code:raise ValueError('metadata allocation')
    for k,h in json.loads(f.read_bytes())['files'].items():
        p=Path(k)
        if not p.resolve().is_relative_to(Path.cwd())or dig(p)!=h:raise ValueError('locked dependency '+k)
    rows=read(P/'hosts.csv')
    if [x['label']for x in rows]!=TARGETS or sum(int(x['n'])for x in rows)!=3463:raise ValueError('sample')
    if any(x['block']=='1'for x in read(P/'fullguard.csv')):raise ValueError('blocked direction')
    return rows
def extract(r):
    tag=r['label'];expected=int(r['n'])
    q='SELECT '+COLUMNS+' FROM koa_kpf WHERE '+COND+" and targname='"+tag+"'"
    opts=dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=q,MAXREC=str(expected+1))
    d,b=get(TAP,opts,65)
    if d.get('status')==429:raise RuntimeError('rate limit')
    if d.get('status')!=200 or not b.strip() or b.strip()[0:1]==b'<':raise ValueError('TAP status')
    tab=csv.DictReader(io.StringIO(b.decode('utf-8-sig')))
    if [k.lower()for k in tab.fieldnames]!=COLUMNS.split(','):raise ValueError('metadata schema')
    data=[{k.lower():v for k,v in x.items()} for x in tab]
    if len(data)!=expected:raise ValueError('source count')
    seen=set();v=sky(r)
    for x in data:
        if x['targname']!=tag or x['koaimtyp']!='object' or int(x['datlevel'])!=0:raise ValueError('source identity')
        if not x['koaid'].upper().startswith('KP.') or x['koaid']in seen:raise ValueError('KOAID')
        if any(s in x['filehand']for s in ('?','#','..','://')) or not x['filehand']:raise ValueError('file identifier')
        seen.add(x['koaid'])
        sep=np.linalg.norm(sky(x)-v)*206265.
        if not sep<90:raise ValueError('pointing')
        t=num(x['mjd_obs']);prop=int(x['propint'])
        if num(x['exptime'])<30 or not 59000<t<{18:60808,12:60992,6:61172,0:61355}[prop]:raise ValueError('age or exposure')
        x['offset_arcsec']=round(float(sep),4)
    return d,sorted(data,key=lambda z:(num(z['mjd_obs']),z['koaid']))
def prior_clear(r,data):
    past=np.array([num(x['jd'])for x in read(P/'historical.csv.gz')if x['host']==r['host']])
    t=np.array([2400000.5+num(x['mjd_obs'])+max(0.,num(x['elaptime'],0.))/172800. for x in data])
    ok=np.ones(len(t),bool)
    if len(past):
        for j in range(0,len(t),100):
            y=t[j:j+100]
            ok[j:j+len(y)]=np.min(abs(y[:,None]-past),axis=1)>.6
    groups=np.r_[0,np.cumsum(np.diff(t)>.55)]
    for j in set(groups):
        if not all(ok[groups==j]):ok[groups==j]=False
    return t,ok,groups
def listings(r,data):
    t,ok,n=prior_clear(r,data)
    eligible=np.unique(n[ok])
    if not len(eligible):return []
    # First, middle and last eligible nights by time, then their longest accepted exposure.
    chosen=eligible[[0,len(eligible)//2,-1]]
    return [max([x for x,j in zip(data,n)if j==g],key=lambda x:(num(x['elaptime'],0.),x['koaid']))for g in sorted(set(chosen))]
def listing(x):
    info,b=get(LIST,dict(instrument='KPF',koaid=x['koaid'],filehand=x['filehand']),25)
    if info.get('status')==429:raise RuntimeError('rate limit')
    info.pop('url',None)
    info.update(koaid=x['koaid'],endpoint=LIST)
    if info.get('status')!=200:return dict(info,classification='unavailable')
    try:o=json.loads(b)
    except ValueError:return dict(info,classification='non-json')
    if not isinstance(o,dict):return dict(info,classification='no-dictionary')
    def names(v):
        if isinstance(v,dict):
            for y in v.values():yield from names(y)
        elif isinstance(v,list):
            for y in v:yield from names(y)
        elif isinstance(v,str):
            s=v.split('?')[0].rsplit('/',1)[-1]
            if re.fullmatch(r'[A-Za-z0-9_.-]+_L[12]\.fits(\.gz)?',s,re.I):yield s
    labels=sorted(set(names(o)))
    return dict(info,classification='listed'if labels else 'no-products',keys=sorted(o.keys())[:15],products=labels)
def run(code):
    hosts=authorized(code);out=P/'dates';out.mkdir(exist_ok=True)
    for r in hosts:
        f=out/(r['id']+'.csv.gz');m=out/(r['id']+'.json')
        if f.exists() and m.exists():
            if json.loads(m.read_bytes())['extracted']!=dig(f):raise ValueError('dates changed')
            t=read(f)
        else:
            meta,t=extract(r);write(f,t);jwrite(m,dict(meta,allocation=code,extracted=dig(f)))
            time.sleep(1.35)
        _,ok,n=prior_clear(r,t)
        print(r['host'],len(t),len(set(n)),int(sum(ok)),len(set(n[ok])),flush=True)
    # Fail closed after an inaccessible API or unsupported instrument, not after isolated empty products.
    for r in hosts:
        f=out/(r['id']+'.csv.gz')
        for j,x in enumerate(listings(r,read(f))):
            p=out/(r['id']+'_products_'+str(j)+'.json')
            if p.exists():z=json.loads(p.read_bytes())
            else:
                z=listing(x);jwrite(p,z);time.sleep(1.5)
            print(r['id'],j,z.get('status'),z['classification'],z.get('keys'),len(z.get('products',[])),flush=True)
            if z.get('status')in (401,403,404)or z['classification']=='non-json':return
        if r['role']=='calibration'and not any(json.loads(p.read_bytes()).get('products')for p in out.glob(r['id']+'_products_*')):return
if __name__=='__main__':
    import sys
    run(sys.argv[1])
