"""Exact public ESO D product roster, one serial worker, primary FITS header ranges only."""
from nr_split import *
from astropy.io import fits
from urllib.parse import urljoin,urlsplit,unquote
import shutil
ALLOC=N/'allocation.json';DEST=N/'discovery'
FILES='https://dataportal.eso.org/dataportal_new/file/'
TEXT=['INSTRUME','OBJECT','ARCFILE','ORIGFILE','PROCSOFT','PRODCATG','ESO PRO CATG','ESO PRO REC1 PIPE ID','ESO PRO REC1 DRS ID','ESO INS MODE','ESO INS1 MODE','ESO INS2 MODE','ESO INS GRAT1 NAME','ESO INS1 OPTI1 NAME','ESO QC CCF MASK','ESO QC CCF STATUS','ESO DRS CCF MASK','ESO DRS CCF MASK TYPE','ESO DPR TYPE','ESO QC SCIRED CHECK','ESO TPL ID']
NUM=['MJD-OBS','MJD-END','EXPTIME','RA','DEC','AIRMASS','SNR','WAVELMIN','WAVELMAX','SPEC_RES','ESO TEL AIRM START','ESO TEL AIRM END','ESO TEL AMBI RHUM','ESO TEL AMBI FWHM START','ESO TEL AMBI FWHM END',
     'ESO QC BJD','ESO DRS BJD','ESO QC BERV','ESO DRS BERV','ESO QC CCF RV','ESO QC CCF RV ERROR','ESO QC CCF FWHM','ESO QC CCF FWHM ERROR','ESO QC CCF CONTRAST','ESO QC CCF CONTRAST ERROR',
     'ESO QC CCF BIS SPAN','ESO QC CCF BIS SPAN ERROR','ESO QC CCF BIS','ESO QC CCF BIS ERROR','ESO QC CCF BISSPAN','ESO QC CCF BISSPAN ERROR','ESO QC DRIFT RV','ESO QC DRIFT NOISE','ESO QC SCIRED DRIFT','ESO QC DRIFT MEAN',
     'ESO QC TELLURIC H2O','ESO QC TELLURIC H2O ERROR','ESO QC TELLURIC WATER','ESO DRS CCF RVC','ESO DRS CCF RV','ESO DRS CCF NOISE','ESO DRS CCF FWHM','ESO DRS CCF CONTRAST','ESO DRS BIS SPAN',
     'ESO DRS DRIFT RV USED','ESO DRS DRIFT RV','ESO DRS CAL TH ERROR','ESO DRS CAL TH RMS','ESO DRS DRIFT NOISE']+['ESO QC ORDER%d SNR'%n for n in (5,10,20,30,40,45,50,60,70)]
LIMITS=[230400,460800,1152000]
def eligible():
    records,parts=roles();frozen=read(N/'allocation.csv.gz')
    if len(frozen)!=len(records)or len(SELECT:=[v for v in frozen if v['arm']=='D'])!=614:raise ValueError('count')
    for q,r in zip(records,frozen):
        if any(str(q[k])!=r[k]for k in ('id','star','archive','instrument','uid','night','role','block','arm')):raise ValueError('assignment')
    x=[q for q in SELECT if q['archive']=='ESO'and q['role']=='consider'and not q['reason']and q['instrument']in ('NIRPS','HARPS')]
    if len(x)!=614 or len({q['uid']for q in x})!=614 or any(not re.fullmatch(r'ADP\.\d{4}-\d\d-\d\dT\d\d:\d\d:\d\d\.\d{3}',q['uid'])for q in x):raise ValueError('source')
    if any(q['star']not in LIST or q['arm']!='D'or int(q['block'])in RESERVED for q in x):raise ValueError('leak')
    if {q['chile']for q in x}&{q['chile']for q in frozen if q['arm']=='R'}:raise ValueError('night')
    # Ordering is deterministic. Public controls and both instruments are exercised first.
    buckets=[]
    for i in [4,3,1,0,2]:
        for inst in ['NIRPS','HARPS']:
            items=[r for r in x if r['star']==LIST[i]and r['instrument']==inst]
            if items:buckets.append(sorted(items,key=lambda y:num(y['mjd'])))
    return [s[j]for j in range(max(map(len,buckets)))for s in buckets if j<len(s)]
def authorize(h):
    if dig(ALLOC)!=h:raise ValueError('unsealed')
    a=raw(ALLOC)
    for name,key0 in a['files'].items():
        f=Path(name)
        if not f.resolve().is_relative_to(Path.cwd())or dig(f)!=key0:raise ValueError('legacy '+name)
    q=eligible()
    if a['time']!=DIGEST or [v['uid']for v in q]!=a['order']or a['fields']!=[TEXT,NUM]or a['limits']!=LIMITS:raise ValueError('changed request')
    return q
def parse_header(b):
    n=next((i for i in range(0,len(b)-79,80)if b[i:i+8]==b'END     '),None)
    if n is None:return None
    n=(n//2880+1)*2880
    if n>len(b):return None
    h=fits.Header.fromstring(b[:n].decode('ascii',errors='replace'))
    if not h.get('SIMPLE'):raise ValueError('bad header')
    v={k:str(h.get(k,'')).strip()for k in TEXT}
    for k in NUM:
        x=num(h.get(k));v[k]=float(x)if np.isfinite(x)else None
    return dict(data=v,header_sha=sha(b[:n]),header_size=n)
def route(client,uid,lim):
    url=FILES+uid
    for i in range(4):
        a=urlsplit(url);p=unquote(a.path).rstrip('/')
        if a.scheme!='https'or not a.hostname or (a.hostname!='eso.org'and not a.hostname.endswith('.eso.org'))or a.port not in (None,443)or a.username or a.password or '..'in p.split('/')or not any(p.endswith('/'+uid+k)for k in ('','.fits')):raise ValueError('unrecognized ESO route')
        r=client.get(url,stream=True,allow_redirects=False,headers={'Range':f'bytes=0-{lim-1}'},timeout=(10,55))
        if r.status_code not in (301,302,303,307,308)or i==3:return r
        url=urljoin(url,r.headers.get('Location',''));r.close()
    raise ValueError('route')
def one(row,client,h):
    uid=row['uid'];note=dict(uid=uid,id=row['id'],star=row['star'],era=row['instrument'],night=row['night'],seal=h,utc=now(),attempts=[])
    for limit in LIMITS:
        for retry in range(2):
            time.sleep(3. if retry else .32)
            try:
                with route(client,uid,limit)as r:
                    code=r.status_code;z=dict(status=code,limit=limit);note['attempts'].append(z)
                    if code in (401,403,429):return dict(note,handoff='cooldown',wait=r.headers.get('Retry-After',''))
                    if code in (500,502,503,504)and not retry:continue
                    if code not in (200,206):return dict(note,error='status '+str(code))
                    if code==206 and not r.headers.get('Content-Range','').startswith('bytes 0-'):return dict(note,error='range')
                    b=r.raw.read(limit,decode_content=False);z.update(n=len(b),sha256=sha(b))
            except Exception as e:
                note['attempts'].append(dict(problem=type(e).__name__,limit=limit))
                if retry:return dict(note,error='stream '+type(e).__name__)
                continue
            try:q=parse_header(b)
            except Exception as e:return dict(note,error='header '+type(e).__name__)
            if q is not None:return dict(note,**q)
            break
    return dict(note,error='primary header incomplete')
def collect(h):
    selectors=authorize(h);allowed_keys={q['uid']for q in selectors}
    DEST.mkdir(exist_ok=True);p=DEST/'headers.jsonl';f=DEST/'receipt.json'
    if f.exists():raise FileExistsError('already complete')
    done={};counts=Counter()
    if p.exists():
        for r in list(map(json.loads,p.read_text().splitlines())):
            if r['uid']in done or r['uid']not in allowed_keys or r['seal']!=h:raise ValueError('prior input')
            done[r['uid']]=r;counts.update([r.get('error','OK')])
    with requests.Session()as client,p.open('a')as buf:
        client.headers.update({'User-Agent':'CoolHostArchiveStudy/1.0','Accept-Encoding':'identity'})
        for row in selectors:
            if row['uid']in done:continue
            if shutil.disk_usage('.').free<10*2**30:raise RuntimeError('space')
            record=one(row,client,h)
            if 'handoff'in record:
                with (DEST/'cooldown.jsonl').open('a')as b:b.write(json.dumps(record,sort_keys=True)+'\n')
                raise RuntimeError('cooldown')
            buf.write(json.dumps(record,sort_keys=True,allow_nan=False)+'\n');buf.flush()
            done[row['uid']]=record;counts.update([record.get('error','OK')]);n=len(done)
            if n<=10 or n%50==0:print(n,dict(counts),flush=True)
            if n>=5 and counts['OK']<min(4,n):raise RuntimeError('transport fails')
    if set(done)!=allowed_keys:raise ValueError('missing')
    jwrite(f,dict(utc=now(),seal=h,total=len(done),sha256=dig(p),status=dict(counts)));print('final',dict(counts),flush=True)
if __name__=='__main__':
    import sys
    collect(sys.argv[1])
