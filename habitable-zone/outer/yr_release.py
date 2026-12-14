"""Fixed discovery roles. Exact journal identity preflight precedes every new measurement."""
from yr_screen import *
import sp_storage as sp
from concurrent.futures import ThreadPoolExecutor
from urllib.parse import urlsplit
ALLOC=YR/'allocation.json';PRE=YR/'preflight';RELEASE=YR/'confirm.json';OBS=YR/'discovery'
CTRL=Path('joint1151/sanitized')
DR_COLS='object bjd a_rv err_a_rv rv err_rv dlw ccf_fwhm ccf_bis halpha berv nad1 nad2 drift spec_flag'.split()
KEYS=sp.STRINGS+sp.VALUES
def desired():
    rows=read(MASK/'schedule.csv.gz')
    join=govern(load())
    if rows!=[{k:str(v)for k,v in r.items()}for r in join]:raise ValueError('role provenance')
    sel={label:[z for z in rows if z['star']in ACTIVE and z['role']==label and z['inst']not in ('NR','NEID')]for label in ['D','R']}
    a,b=sel['D'],sel['R']
    if Counter(z['tag']for z in a)!={'dr1':286,'lofar':159,'gl406':379}:raise ValueError('discovery counts')
    if Counter(z['tag']for z in b)!={'wolf8':66,'lofar':36,'hd':117}:raise ValueError('reserve counts')
    if set((x['tag'],x['id'])for x in a)&set((x['tag'],x['id'])for x in b):raise ValueError('duplicate')
    for d in a:
        for r in b:
            if (d['star']==r['star']or d['inst']==r['inst'])and abs(num(d['jd'])-num(r['jd']))<=1.04:raise ValueError('calendar adjacency')
    return a,b
def ranges(rows):
    v=sorted(int(x['id'])for x in rows)
    if not v or len(set(v))!=len(v):raise ValueError('duplicate record')
    chunks=np.split(v,np.flatnonzero(np.diff(v)>1)+1)
    return ','.join(str(u[0])if len(u)==1 else str(u[0])+'..'+str(u[-1])for u in chunks)
def plans():
    a,b=desired()
    hn=[r for r in a if r['tag']=='lofar']
    if {r['sub']for r in hn}!={'HARPSN'}:raise ValueError('facility')
    q=next(x for x in selectors()['public']if x['id']=='lofar')
    pars={'-source':q['params']['-source'],'recno':ranges(hn),'-out.max':str(len(hn)+1)}
    h=dict(base=q['base'],params=pars,verify=q['fields'],science='recno BJD RV e_RV Inst'.split(),ids={x['id']:x['stated']for x in hn})
    vis={CAR[name]:sorted(num(z['id'])for z in a if z['tag']=='dr1'and z['star']==name)for name in ACTIVE}
    if any(len(v)!=len(set(v))for v in vis.values()):raise ValueError('DR1 dates')
    old=dict(path='rv_neon/data/carmenes_rvs.parquet',fields=DR_COLS,dates=vis)
    ir={x['id']:x for x in a if x['tag']=='gl406'}
    meta=read(DAT/'gl406.csv.gz')
    req=[]
    for x in meta:
        key=sj.product(x['uri'])
        if key not in ir:continue
        d=ir.pop(key)
        if int(num(x['mjd_start']))!=int(d['night'])or x['target_name']!='Gl406':raise ValueError('CFHT row')
        req.append(dict(key=key,uri=x['uri'],star=x['target_name'],id='gl406',night=d['night'],mjd=x['mjd_start'],end=x['mjd_end']))
    if ir or len(req)!=379:raise ValueError('CFHT count')
    oldctrl=read('joint1151/potential.csv')
    ctrl=[r['key']for r in oldctrl if r['mode']=='control'and r['star']=='Gl436']
    if len(ctrl)!=112 or set(ctrl)&{x['key']for x in req}:raise ValueError('control keys')
    if dig(CTRL/'headers.jsonl.gz')!=json.loads((CTRL/'receipt.json').read_bytes())['packed']:raise ValueError('control receipt')
    return dict(HN=h,DR1=old,IR=dict(fields=KEYS,ids=[x['key']for x in req],base=sp.RAVEN),control=ctrl,protected=[(x['tag']+'/'+x['id'])for x in b]),req
def check_files(path,code):
    if path.is_symlink()or dig(path)!=code:raise ValueError('registration')
    m=json.loads(path.read_bytes())
    for f,v in m['files'].items():
        p=Path(f)
        if p.is_symlink()or not p.resolve().is_relative_to(Path.cwd())or dig(p)!=v:raise ValueError('input '+f)
    return m
def approved(code):
    m=check_files(ALLOC,code);q,rows=plans()
    if q!=m['requests']:raise ValueError('requests')
    return q,rows
def match(p,rows,fields):
    q={r['recno']:r['BJD']for r in rows}
    if len(rows)!=159 or q!=p['ids']or any(list(r)!=fields or r['Inst']!='HARPSN'for r in rows):raise ValueError('identity')
def decode(p,b,fields):
    lines=[x for x in b.decode('utf8',errors='replace').splitlines()if x.strip()and not x.startswith('#')]
    if not lines or lines[0].split('\t')!=fields:raise ValueError('fields')
    i=next((j for j,z in enumerate(lines)if re.fullmatch(r'[\s-]+',z)),None)
    if i is None:raise ValueError('separator')
    out=[]
    for line in lines[i+1:]:
        vals=[v.strip()for v in line.split('\t')]
        if len(vals)!=len(fields):raise ValueError('width')
        out.append(dict(zip(fields,vals)))
    match(p,out,fields);return out
def journal(p,code,second=None):
    typ='science'if second else'verify'
    dest=(OBS if second else PRE);dest.mkdir(exist_ok=True);f=dest/'hn.csv';log=dest/'hn.json'
    fields=p[typ];params=dict(p['params'],**{'-out':','.join(fields)})
    if log.exists():
        m=json.loads(log.read_bytes())
        if m['allocation']!=code or m['release']!=second or m['output']!=dig(f):raise ValueError('receipt')
        match(p,read(f),fields);return
    if f.exists():raise ValueError('file exists')
    m=dict(allocation=code,release=second,params=params,attempts=[])
    for i in range(3):
        v,b=get(p['base'],params,75);m['attempts'].append(v)
        if v.get('status')==429:
            jwrite(log,dict(m,failure='429'));raise RuntimeError('cooldown')
        if v.get('status')==200 and b.startswith(b'#'):break
        if i<2:time.sleep(6*(i+1))
    try:
        if v.get('status')!=200:raise ValueError('transport')
        rows=decode(p,b,fields);write(f,rows)
        jwrite(log,dict(m,output=dig(f),n=len(rows)));print(typ,len(rows),dig(f))
    except ValueError as exc:
        jwrite(log,dict(m,failure=str(exc)[:40]));raise
def preflight(code):
    p,_=approved(code);journal(p['HN'],code)
def proof(code,p):
    q=json.loads((PRE/'hn.json').read_bytes());f=PRE/'hn.csv'
    if q['allocation']!=code or q['release']or q['output']!=dig(f)or q['params']!=dict(p['params'],**{'-out':','.join(p['verify'])}):raise ValueError('selector')
    match(p,read(f),p['verify'])
    return dict(n=159,digest=dig(f),params=q['params'])
def allowed(code,second):
    m=check_files(RELEASE,second);q,rows=approved(code)
    if m['allocation']!=code or m['probe']!=proof(code,q['HN']):raise ValueError('gate')
    return q,rows
def optical(cfg,code,second):
    p=Path('..')/cfg['path'];dest=OBS/'dr1.csv.gz';note=OBS/'dr1.json'
    if note.exists():
        m=json.loads(note.read_bytes())
        if dig(dest)!=m['output']or m['release']!=second or m['allocation']!=code:raise ValueError('old optical')
        return
    if dest.exists()or p.is_symlink()or not p.resolve().is_relative_to(Path('..').resolve()):raise ValueError('path')
    pa.set_cpu_count(1);pa.set_io_thread_count(1);rows=[]
    for label,keys in cfg['dates'].items():
        filters=[('object','=',label),('bjd','in',keys)]
        a=pq.read_table(p,columns=cfg['fields'],filters=filters,use_threads=False).to_pylist()
        if sorted(x['bjd']for x in a)!=keys or any(r['object']!=label or list(r)!=cfg['fields']for r in a):raise ValueError('DR1 selection')
        rows+=sorted(a,key=lambda r:r['bjd'])
    if len(rows)!=286:raise ValueError('DR1 count')
    write(dest,rows);jwrite(note,dict(utc=now(),output=dig(dest),n=len(rows),allocation=code,release=second,selector=cfg))
class Session(sp.SameObject):
    def get(self,url,**kw):
        r=super().get(url,**kw)
        key=url[len(sp.RAVEN):]
        if not sp.identical(key,r.url):raise ValueError('product route')
        self.access.append(dict(status=r.status_code,origin=urlsplit(r.url).hostname,key=key,range=r.headers.get('Content-Range','')))
        return r
def one(r):
    if not hasattr(sp.THREAD,'net'):
        sp.THREAD.net=Session();sp.THREAD.net.headers.update({'User-Agent':'CoolHostArchiveStudy/1.0','Accept-Encoding':'identity'})
    if not isinstance(sp.THREAD.net,Session):raise ValueError('route')
    net=sp.THREAD.net;net.access=[];time.sleep(.75)
    rec=sp.read_one(r)
    return dict(rec,routes=net.access)
def collect(code,second):
    q,rows=allowed(code,second);OBS.mkdir(exist_ok=True)
    f=OBS/'headers.jsonl';note=OBS/'receipt.json';dest=OBS/'headers.jsonl.gz'
    if note.exists()or dest.exists():raise ValueError('final')
    journal(q['HN'],code,second);optical(q['DR1'],code,second)
    done={}
    if f.exists():
        for line in f.read_text().splitlines():
            x=json.loads(line)
            if x['key']not in q['IR']['ids']or x['key']in done or x['release']!=second or x.get('error')in ['paused','service pause']:raise ValueError('cache')
            done[x['key']]=x
    todo=[r for r in rows if r['key']not in done]
    with f.open('a')as fh,ThreadPoolExecutor(max_workers=2)as pool:
        for i in range(0,len(todo),2):
            for x in pool.map(one,todo[i:i+2]):
                x['release']=second;done[x['key']]=x
                fh.write(json.dumps(x,sort_keys=True,allow_nan=False)+'\n');fh.flush()
            if i%40==0 or len(done)==len(rows):print(len(done),dict(Counter(z.get('error','OK')for z in done.values())),flush=True)
            if sp.HALT.is_set()or (len(done)>=8 and sum('data'in z for z in done.values())<.25*len(done)):raise RuntimeError('service pause')
    if set(done)!=set(q['IR']['ids']):raise ValueError('missing products')
    dest.write_bytes(gzip.compress(f.read_bytes(),mtime=0))
    if sha(gzip.decompress(dest.read_bytes()))!=dig(f):raise ValueError('digest')
    jwrite(note,dict(allocation=code,release=second,n=len(done),raw=dig(f),packed=dig(dest),utc=now(),errors=Counter(z.get('error','OK')for z in done.values())))
if __name__=='__main__':
    mode,code,*args=sys.argv[1:]
    if mode=='verify':
        q,_=approved(code);print('PASS',len(q['IR']['ids']),sum(map(len,q['DR1']['dates'].values())),len(q['HN']['ids']),len(q['control']),len(q['protected']))
    elif mode=='preflight':preflight(code)
    elif mode=='release':collect(code,*args)
    else:raise ValueError('mode')
