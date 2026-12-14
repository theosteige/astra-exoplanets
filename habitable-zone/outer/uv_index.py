"""Resolve the label vocabulary without dates. Keep raw token whitespace and explicit misses."""
import sys,urllib.parse
from uv_join import CODE,allow,UET,UT,UV,BASE,PATH,raw,Path,dig,jwrite,get,now,Counter,write,sha,re
LOCK=UV/'index_lock.json'
REQ={'-source':PATH,'-out':'Star','-out.max':'1696'}
def allow_index(code):
    allow(CODE);v=raw(LOCK)
    if dig(LOCK)!=code or v['time']!=CODE or v['params']!=REQ or v['url']!=BASE:raise ValueError('index digest')
    for k,h in v['files'].items():
        p=Path(k)
        if not p.resolve().is_relative_to(Path.cwd())or dig(p)!=h:raise ValueError(k)
def seal():
    allow(CODE)
    if LOCK.exists():raise FileExistsError
    fs=set(Path(k)for k in raw(UT)['files']);fs.update([UT,Path('uv_index.py'),Path('uv_transport.py'),Path('uv_join.py')])
    fs.update(UET/k for k in ('u00.json','u01.json','u00_retry.json'))
    if raw(UET/'u00_retry.json')['rows']!=0:raise ValueError('trigger')
    jwrite(LOCK,dict(utc=now(),time=CODE,reason='Different tables of same catalogue may use different labels. The first two Table 1 selectors returned timeout then empty, and a malformed or empty response, respectively. Preserve all misses.',role='Table 2 Star only. Count all labels preserving whitespace. Never read recno, dates, velocities, errors or associated measurements. Any label correction for a future time query requires separate registration.',url=BASE,params=REQ,files={str(p):dig(p)for p in sorted(fs)}))
    allow_index(dig(LOCK));print(dig(LOCK),len(fs))
def run(code):
    allow_index(code);out=UV/'label_index.csv';rec=UV/'label_receipt.json'
    if rec.exists()or out.exists():raise FileExistsError
    info,b=get(BASE,REQ,85);info.update(digest=code)
    txt=b.decode('utf8',errors='replace').splitlines()
    info['header']=[s[:170]for s in txt if s.startswith(('#Column','#INFO','#ERROR','#!','#Warning'))]
    lines=[s for s in txt if s.strip()and not s.startswith('#')]
    try:
        if info.get('status')!=200:raise ValueError('request')
        if not lines or lines[0].strip()!='Star':raise ValueError('schema')
        i=next(i for i,x in enumerate(lines)if re.fullmatch(r'[\s-]+',x))
        vals=lines[i+1:]
        if len(vals)!=1695 or any('\t'in v or len(v)>50 for v in vals):raise ValueError('count')
        stat=Counter(vals)
        labels=[dict(token=s,token_bytes=s.encode('utf8').hex(),decoded=urllib.parse.unquote(s).strip(),folded=re.sub('[^A-Z0-9]','',urllib.parse.unquote(s).upper()),n=n)for s,n in sorted(stat.items())]
        write(out,labels);info.update(output=dig(out),records=len(vals),names=len(labels));print([(z['decoded'],z['n']) for z in labels],flush=True)
    except Exception as e:
        info.update(failure=str(e)if isinstance(e,ValueError)and len(str(e))<=30 else type(e).__name__)
        print(info['failure'],info.get('status'),info['header'][-3:],flush=True)
    jwrite(rec,info)
if __name__=='__main__':
    if sys.argv[1]=='seal':seal()
    else:run(sys.argv[1])
