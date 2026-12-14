"""Bounded public SPIRou primary/extension header access and repeated optical discoveries."""
from jv_power import *
import sp_storage as transport
from concurrent.futures import ThreadPoolExecutor

AUTH=JV/'allocation.json'
OBS=JV/'discovery'
CONTRAST='https://exofop.ipac.caltech.edu/tess/get_file.php?id=44595'
IR_KEYS=transport.STRINGS+transport.VALUES
DR_KEYS='object bjd a_rv err_a_rv rv err_rv dlw ccf_fwhm ccf_bis halpha berv nad1 nad2 drift'.split()
DR_SOURCE='rv_neon/data/carmenes_rvs.parquet'
DR_LABEL='J11509+483'
def registry():
    _,calendar,_=stable_times()
    if read(SJ/'calendar.csv')!=[{k:str(v)for k,v in z.items()}for z in calendar]:raise ValueError('changed night mask')
    h,sets,sp,t=masks()
    props=read(JV/'potential.csv')
    for a,b in [(props,sp),(read(JV/'withheld.csv'),t)]:
        if a!=[{k:str(y)for k,y in z.items()}for z in b]:raise ValueError('selectors')
    if len(set(r['key']for r in props))!=359 or Counter(r['star']for r in props)!={LABEL:247,'Gl436':112}:raise ValueError('counts')
    if h['test']!=25 or h['original']!=30:raise ValueError('test')
    for x in props:
        if product(x['uri'])!=x['key'] or x['mode']!=('science'if x['star']==LABEL else 'control'):raise ValueError('object')
        x['id']='a00'if x['star']==LABEL else 'a05'
    files=json.loads((SJ/'public/11893637/metadata.json').read_bytes())['uploaded_files']
    if len(files)!=1 or files[0]['fid']!='44595'or 'Robo-AO'not in files[0]['fdesc']or files[0]['fname']!='TIC11893637I-cl20200115contrastcurve.txt':raise ValueError('attachment')
    t,d,dt,_=qr_receipts()
    return dict(IR=[x['key']for x in props],IR_fields=IR_KEYS,DR1=dict(path=DR_SOURCE,fields=DR_KEYS,target=DR_LABEL,BJD=dt.tolist()),
                HN=dict(path='quiet/discovery/q01.csv',sha256=dig(Q/'discovery/q01.csv'),BJD=sorted(num(u['time_jd'])for u in d)),
                imaging=CONTRAST,forbidden_q02=[x['recno']for x in t]),props
def approved(code):
    if AUTH.is_symlink()or dig(AUTH)!=code:raise ValueError('registration')
    lock=json.loads(AUTH.read_bytes())
    for k,v in lock['files'].items():
        f=Path(k)
        if f.is_symlink()or not f.resolve().is_relative_to(Path.cwd())or dig(f)!=v:raise ValueError('inputs '+k)
    plan,props=registry()
    if plan!=lock['selectors']:raise ValueError('changed')
    return plan,props
def optical(plan,code):
    # The optical sources are spent discovery arms only. Check identifiers again before projection.
    t=np.asarray(plan['DR1']['BJD'])
    a=read(plan['HN']['path'])
    if len(a)!=44 or max(abs(np.array(sorted(num(x['BJD'])for x in a))-plan['HN']['BJD']))>.000001:raise ValueError('HARPS-N dates')
    fn=OBS/'DR1.csv';meta=OBS/'DR1.json'
    if meta.exists():
        if dig(fn)!=json.loads(meta.read_bytes())['digest']:raise ValueError('old receipt')
        return
    if fn.exists():raise FileExistsError(fn)
    pa.set_cpu_count(1);pa.set_io_thread_count(1);p=ROOT/DR_SOURCE
    if p.is_symlink()or not p.resolve().is_relative_to(ROOT.resolve()):raise ValueError('bank')
    sel=[('object','=',DR_LABEL),('bjd','in',t.tolist())]
    tab=pq.read_table(p,columns=DR_KEYS,filters=sel,use_threads=False)
    a=sorted(tab.to_pylist(),key=lambda z:z['bjd'])
    if len(a)!=71 or any(z['object']!=DR_LABEL for z in a)or not np.array_equal(t,[z['bjd']for z in a]):raise ValueError('earlier optical')
    write(fn,a);jwrite(meta,dict(utc=now(),seal=code,rows=len(a),digest=dig(fn),object=DR_LABEL,fields=DR_KEYS))
def imaging(code):
    note=OBS/'RoboAO.json'
    if note.exists():return
    item=dict(url=CONTRAST,seal=code,utc=now())
    try:
        with requests.get(CONTRAST,stream=True,allow_redirects=False,timeout=(8,25))as r:
            item['status']=r.status_code
            if r.status_code==200:
                b=r.raw.read(512*1024+1,decode_content=True)
                if not 20<len(b)<=512*1024 or b'<html'in b.lower()or b'forbidden'in b.lower():raise ValueError('format')
                b.decode('utf-8-sig')
                (OBS/'RoboAO.txt').write_bytes(b)
                item.update(digest=sha(b),n=len(b))
    except Exception as exc:item.update(error=type(exc).__name__)
    jwrite(note,item)
class Route(transport.SameObject):
    def get(self,url,**kwargs):
        r=super().get(url,**kwargs)
        self.access.append(dict(status=r.status_code,url=r.url,content_range=r.headers.get('Content-Range','')))
        return r
def fetch(r):
    if not hasattr(transport.THREAD,'net'):
        transport.THREAD.net=Route()
        transport.THREAD.net.headers.update({'User-Agent':'CoolHostArchiveStudy/1.0','Accept-Encoding':'identity'})
    if not isinstance(transport.THREAD.net,Route):raise ValueError('transport')
    net=transport.THREAD.net;net.access=[]
    time.sleep(.76)
    x=transport.read_one(r)
    return dict(x,access=net.access)
def collect(code):
    plan,rows=approved(code)
    OBS.mkdir(exist_ok=True)
    receipt=OBS/'receipt.json';handle=OBS/'headers.jsonl'
    if receipt.exists():raise FileExistsError('finalized')
    optical(plan,code);imaging(code)
    prior={}
    if handle.exists():
        for line in handle.read_text().splitlines():
            z=json.loads(line)
            if z['seal']!=code or z['key']not in plan['IR']or z['key']in prior or z.get('error')=='service pause':raise ValueError('existing receipt')
            prior[z['key']]=z
    todo=[r for role in ['control','science']for r in rows if r['mode']==role and r['key']not in prior]
    print('D headers remaining',len(todo),flush=True)
    with handle.open('a')as fp,ThreadPoolExecutor(max_workers=2)as pool:
        for i in range(0,len(todo),2):
            for z in pool.map(fetch,todo[i:i+2]):
                z['seal']=code;prior[z['key']]=z
                fp.write(json.dumps(z,sort_keys=True)+'\n');fp.flush()
            if i%40==0 or i+2>=len(todo):
                print('retrieved',len(prior),dict(Counter(r.get('error','ok')for r in prior.values())),flush=True)
            if transport.HALT.is_set():raise RuntimeError('pause')
            if len(prior)>=8 and sum('data'in z for z in prior.values())<.25*len(prior):raise RuntimeError('transport failure')
    if set(prior)!=set(plan['IR']):raise ValueError('partial')
    jwrite(receipt,dict(utc=now(),digest=dig(handle),seal=code,n=len(prior),fail=sum('error'in r for r in prior.values())))
def opened(code):
    plan,props=approved(code);idx={r['key']:r for r in props}
    v=json.loads((OBS/'DR1.json').read_bytes())
    if v['seal']!=code or dig(OBS/'DR1.csv')!=v['digest']:raise ValueError('DR1 checksum')
    dr=read(OBS/'DR1.csv');hn=read(plan['HN']['path'])
    if [num(x['bjd'])for x in dr]!=plan['DR1']['BJD']or any(x['object']!=DR_LABEL for x in dr)or len(hn)!=44:raise ValueError('old data')
    f=OBS/'headers.jsonl'
    data=f.read_bytes()if f.exists()else gzip.decompress((OBS/'headers.jsonl.gz').read_bytes())
    rec=json.loads((OBS/'receipt.json').read_bytes())
    if rec['seal']!=code or rec['digest']!=sha(data):raise ValueError('header checksum')
    h=[json.loads(x)for x in data.splitlines()]
    if rec['n']!=len(h)or len(h)!=359 or set(x['key']for x in h)!=set(idx):raise ValueError('exact exposures')
    for x in h:
        r=idx[x['key']]
        if x['seal']!=code or any(x[k]!=r[k]for k in ['id','star','night','uri']):raise ValueError('assignment')
        if 'data'in x and set(x['data'])!=set(IR_KEYS):raise ValueError('projection')
        if any(not transport.identical(x['uri'],v['url'])for v in x['access']):raise ValueError('location')
    return dr,hn,h,idx
if __name__=='__main__':
    op,code=sys.argv[1:]
    if op=='--verify':
        p,v=approved(code);print('PASS',len(v),len(p['DR1']['BJD']),len(p['HN']['BJD']),len(p['forbidden_q02']))
    elif op=='--discovery':collect(code)
    else:raise ValueError('action')
