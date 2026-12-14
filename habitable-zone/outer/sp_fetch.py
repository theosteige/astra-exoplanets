"""Exact SPIRou discovery read list. Public CADC primary and first-extension headers only."""
from sp_split import *
from concurrent.futures import ThreadPoolExecutor
from urllib.parse import urlsplit
import threading
from astropy.io import fits
SEAL=SP/'allocation.json'
RAVEN='https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/raven/files/'
OUT=SP/'discovery'
STRINGS='VERSION OBJECT DRSOBJN DRSVERSION DPRTYPE'.split()
VALUES='BJD MJDMID EXPTIME BERV AIRMASS SPEMSNR CCFSNRST RV_OBJ RV_CORR RV_DRIFT WFPDRIFT MKT_ARV MKT_AERV CCFMFWHM CCFMCONT CCFMBISV TLPEH2O'.split()
HALT=threading.Event();THREAD=threading.local()
def approved(h):
    if dig(SEAL)!=h:raise ValueError('unregistered call')
    auth=raw(SEAL)
    for k,v in auth['files'].items():
        p=Path(k)
        if not p.resolve().is_relative_to(Path.cwd())or dig(p)!=v:raise ValueError('frozen dependency '+k)
    if auth['previous']!=TLOCK or auth['fields']!=STRINGS+VALUES:raise ValueError('scope')
    allowed_t(TLOCK)
    rows=read(SP/'allocation.csv.gz');index={r['key']:r for r in rows};sel=[r for r in rows if r['decision']=='D']
    if len(index)!=4787 or len(sel)!=2407 or any(r['wanted']!='D'for r in sel):raise ValueError('roles')
    if {r['night']for r in sel}&{r['night']for r in rows if r['decision']=='R'}:raise ValueError('shared date')
    missing={r['key']for r in read(OBS/'previous.csv.gz')}
    if set(index)&missing:raise ValueError('prior products')
    for q in proposals():
        qrows=read(OBS/(q['id']+'.csv.gz'));verify(qrows,q)
        for v in qrows:
            r=index[product(v['uri'])]
            if r['uri']!=v['uri']or r['star']!=q['star']or r['role']!=q['role']or r['id']!=q['id']:raise ValueError('identity')
            mid=(num(v['mjd_start'])+num(v['mjd_end']))/2.
            if int(mid)!=int(r['night'])or abs(mid-num(r['mjd']))>1.e-6:raise ValueError('night')
            if not re.fullmatch(r'cadc:CFHT/[0-9]+v\.fits',r['uri']):raise ValueError('URI')
    if [x['key']for x in sel]!=auth['keys']:raise ValueError('selection changed')
    return sel
def hread(b,j=0):
    n=j
    while n+2880<=len(b):
        if any(b[i:i+8]==b'END     'for i in range(n,n+2880,80)):
            n+=2880
            h=fits.Header.fromstring(b[j:n].decode('ascii','replace'))
            return h,n
        n+=2880
    return None,n
def parse_header(b):
    h,n=hread(b)
    if h is None or not h.get('SIMPLE')or h.get('NAXIS')!=0:return None
    x,n2=hread(b,n)
    if x is None:return None
    val={k:str(x.get(k,h.get(k,''))).strip()for k in STRINGS}
    for k in VALUES:
        a=num(x.get(k));val[k]=float(a)if np.isfinite(a)else None
    return dict(data=val,header_end=n2)
def read_one(r):
    # read_one receives only allowlisted descriptors, never a reserve, filename or user URL.
    if not hasattr(THREAD,'net'):
        THREAD.net=requests.Session()
        THREAD.net.headers.update({'User-Agent':'CoolHostArchiveStudy/1.0','Accept-Encoding':'identity'})
    result=dict(key=r['key'],uri=r['uri'],star=r['star'],id=r['id'],night=r['night'],utc=now(),attempts=[])
    for limit in [172800,288000]:
        for turn in range(2):
            if HALT.is_set():return dict(result,error='paused')
            time.sleep(.30 if not turn else 3.)
            try:
                with THREAD.net.get(RAVEN+r['uri'],headers={'Range':f'bytes=0-{limit-1}'},stream=True,timeout=(12,35),allow_redirects=False)as resp:
                    code=resp.status_code;meta=dict(status=code,limit=limit);result['attempts'].append(meta)
                    if code in (429,401,403):
                        HALT.set();return dict(result,error='service pause',retry=resp.headers.get('Retry-After',''))
                    if code in (500,502,503,504) and turn==0:continue
                    if code not in (200,206):return dict(result,error='public status '+str(code))
                    if code==206 and not resp.headers.get('Content-Range','').startswith('bytes 0-'):return dict(result,error='unexpected range')
                    buf=resp.raw.read(limit,decode_content=False)
                    meta.update(n=len(buf),sha256=sha(buf))
                try:parsed=parse_header(buf)
                except Exception as e:return dict(result,error='header '+type(e).__name__)
                if parsed is not None:return dict(result,**parsed)
                break
            except Exception as e:
                result['attempts'].append(dict(problem=type(e).__name__,limit=limit))
                if turn:return dict(result,error='connection '+type(e).__name__)
    return dict(result,error='header too short')
def stage(code):
    approved_rows=approved(code);OUT.mkdir(exist_ok=True)
    handle=OUT/'headers.jsonl';already={}
    if handle.exists():
        for line in handle.read_text().splitlines():
            h=json.loads(line)
            if h['seal']!=code or h['key']in already:raise ValueError('bad cache')
            already[h['key']]=h
        if not set(already)<={x['key']for x in approved_rows}:raise ValueError('non-discovery record')
    # Interleave targets so performance and alignment can be checked early on every series.
    left=[[x for x in approved_rows if x['id']==q['id'] and x['key']not in already]for q in proposals()]
    todo=[lst[i]for i in range(max(map(len,left)))for lst in left if len(lst)>i]
    if (OUT/'receipt.json').exists():raise FileExistsError('already finalized')
    print('authorized',len(approved_rows),'remaining',len(todo),flush=True)
    if not todo:return
    with handle.open('a')as fp, ThreadPoolExecutor(max_workers=2)as pool:
        # Restrict in-flight transfers and stop scheduling immediately on a service pause.
        for i in range(0,len(todo),2):
            for record in pool.map(read_one,todo[i:i+2]):
                if record.get('error')in ('paused','service pause'):
                    if record.get('error')=='service pause':
                        with (OUT/'pause.jsonl').open('a')as out:out.write(json.dumps(record,sort_keys=True)+'\n')
                    continue
                record['seal']=code;fp.write(json.dumps(record,sort_keys=True,allow_nan=False)+'\n');fp.flush()
                already[record['key']]=record
            errs=Counter(x.get('error','OK')for x in already.values())
            if i<8 or i%100==0:print(i+2,'processed',dict(errs),flush=True)
            if HALT.is_set()or (i>=4 and errs['OK']<min(4,len(already))):raise RuntimeError('paused')
    if len(already)!=len(approved_rows):raise ValueError('incomplete')
    jwrite(OUT/'receipt.json',dict(utc=now(),registration=code,total=len(already),sha256=dig(handle),status=dict(errs)))
    print('final',len(already),dict(errs),dig(handle),flush=True)
if __name__=='__main__':
    import sys
    stage(sys.argv[1])
