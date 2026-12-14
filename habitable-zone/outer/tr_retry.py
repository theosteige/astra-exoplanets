"""Retry the identical selector after a short malformed answer. No mirror or substitution."""
import tr_search as detector
from tr_fetch import *
import html
DS='6b645bc4cf0444f7f2e0b3adc4da459c8bc9b38cdd3a6f44eafb9929060e0e7c'
AMEND=R/'retry.json';FAIL=R/'D/08.json';DATA=R/'same_query'
def permit(code):
    if AMEND.is_symlink()or dig(AMEND)!=code:raise ValueError('transport authorisation')
    v=json.loads(AMEND.read_bytes())
    for k,h in v['files'].items():
        p=Path(k)
        if p.is_symlink()or not p.resolve().is_relative_to(Path.cwd())or dig(p)!=h:raise ValueError('dependency')
    plan=authorized(DS);old=json.loads(FAIL.read_bytes())
    if old['selector']!=plan[0]or old['seal']!=DS or old.get('output')or old['status']!=200 or old['nbytes']!=1327:raise ValueError('unexpected earlier access')
    if v['allocation']!=DS or v['targets']!=D_KEYS_as_list():raise ValueError('scope')
    if old['url']!=requests.Request('GET',plan[0]['url'],params=plan[0]['params']).prepare().url:raise ValueError('different endpoint')
    return plan
def D_KEYS_as_list():return list(D_KEYS)
def reason(r):
    # Only unprivileged server classifications. Do not echo data lines or tracing details.
    t=r.content[:8192].decode(errors='replace');ans={'header':r.headers.get('Content-Type','')[:72],'retry_after':r.headers.get('Retry-After','')[:50]}
    terms=['rate limit','too many','retry','later','temporary','excess','high load','unavailable','maintenance','timeout','temporar','blocked','robot','denied','limit','invalid','syntax','unknown','no such','error','warning','html','VizieR','unrecognized','not found','forbidden','Connection','busy','overload','wait','seconds','minutes','data base','message','query']
    ans['terms']=[s for s in terms if s.lower()in t.lower()]
    if 'html'in ans['terms']or len(r.content)<4096:
        text=' '.join(html.unescape(re.sub(r'<[^>]*>',' ',t)).split())
        m=re.findall(r'(?:error|warning|busy|blocked|limit|forbidden|sorry|wait|time out|please|denied|service|robot|maintenance|temporary|database|available|excess|server|overload|request|invalid|permission|again|currently|slow|down|connections|script|too many|frequent|subsequent|minutes|seconds|hours|pause|contact|daily|day|parallel|simultaneous|retries|later|retry|access|unavailable|occurred|temporarily|time|query|limitation|traffic|exceeded|delay|failure|no response|captcha|after|rejected|[0-9]{1,3}\s+(?:minutes?|seconds?|hours?))\b',text,flags=re.I)
        ans['diagnostic']=' '.join(m[:35])
    return ans
def retrieve_same(code):
    plan=permit(code);stamp=datetime.datetime.fromisoformat(json.loads(FAIL.read_bytes())['utc'])
    elapsed=(datetime.datetime.now(datetime.timezone.utc)-stamp).total_seconds()
    if elapsed<120:raise ValueError('minimum two-minute cooldown')
    DATA.mkdir(exist_ok=True)
    with requests.Session()as con:
        for c in plan:
            i=c['number'];f=DATA/('%02d.csv.gz'%i);s=DATA/('%02d.json'%i)
            if s.exists()or f.exists():raise FileExistsError('attempted')
            j=dict(utc=now(),selector=c,seal=DS,amendment=code,failed=[])
            for attempt in (1,2):
                try:r=con.get(c['url'],params=c['params'],headers={'User-Agent':'CoolHostArchiveStudy/1.0'},timeout=(28,100),allow_redirects=False)
                except requests.RequestException as e:
                    j['failed'].append(dict(utc=now(),error=type(e).__name__))
                    if attempt==1:time.sleep(8.)
                    continue
                j.update(status=r.status_code,sha256=sha(r.content),nbytes=len(r.content),url=r.url)
                if r.status_code==200:
                    try:
                        v=projected(i,r.content);write(f,v);j.update(output=dig(f),n=len(v))
                    except (UnicodeError,ValueError,StopIteration,KeyError)as exc:j['error']=type(exc).__name__
                if 'output'not in j:j['service']=reason(r)
                break
            jwrite(s,j);print(i,j.get('status'),j.get('n'),j.get('service',''),flush=True)
            if 'output'not in j:break
            time.sleep(5.)
def checked(code):
    for c in permit(code):
        i=c['number'];f=DATA/('%02d.csv.gz'%i);s=DATA/('%02d.json'%i)
        m=json.loads(s.read_bytes());a=read(f)
        if m['seal']!=DS or m['amendment']!=code or m['selector']!=c or dig(f)!=m.get('output')or len(a)!=m['n']:raise ValueError('data digest')
        check_rows(i,a)
        yield i,sorted(a,key=lambda z:(float(z['Time']),int(z['recno'])))
def score(code,dest):
    before=detector.verified
    try:
        detector.verified=checked
        detector.run(code,dest)
    finally:detector.verified=before
if __name__=='__main__':
    if len(sys.argv)==3 and sys.argv[1]=='--retry':retrieve_same(sys.argv[2])
    elif len(sys.argv)==3 and sys.argv[1]=='--score':
        if (R/'result').exists():raise FileExistsError('result exists')
        score(sys.argv[2],R/'result')
    elif len(sys.argv)==2:print('Verified unchanged selectors',len(permit(sys.argv[1])))
    else:raise SystemExit('Supply amendment SHA256.')
