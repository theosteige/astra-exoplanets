"""CDS-listed alternate public mirror. Same preflight keys, data parser and discovery model."""
from tr_retry import *
PRE='ce375b75aca73c8372ad0675772618d81555c26a40332040a9822823e036b957'
ALT=R/'alternate.json';M=R/'mirrors';DEST=R/'alternate'
HOST='http://vizier.china-vo.org';PATH=HOST+'/viz-bin/asu-tsv'
class Public(requests.auth.AuthBase):
    def __call__(self,request):
        if request.method!='GET'or not request.url.startswith(PATH+'?'):raise ValueError('public query only')
        for key in ['Authorization','Cookie','Referer']:
            request.headers.pop(key,None)
        return request
def selectors():
    old=permit(PRE)
    receipt=json.loads((M/'china.json').read_bytes());fields=json.loads((M/'china_http.json').read_bytes())
    if receipt['host']!=HOST or fields['url']!=HOST or not receipt['same']or not fields['identical']or fields['labels']!=ALL_FIELDS:raise ValueError('catalogue')
    if receipt['reference']!=dig(GROUND/'stars_trappist.csv.gz')or receipt['n']!=40:raise ValueError('names')
    err=json.loads((DATA/'08.json').read_bytes())
    if err['selector']!=old[0]or err['amendment']!=PRE or err.get('output')or err['nbytes']!=1327:raise ValueError('previous scope')
    return [dict(t,url=PATH)for t in old]
def validate(code):
    if dig(ALT)!=code or ALT.is_symlink():raise ValueError('transport')
    z=json.loads(ALT.read_bytes())
    for key,h in z['files'].items():
        p=Path(key)
        if p.is_symlink()or not p.resolve().is_relative_to(Path.cwd())or dig(p)!=h:raise ValueError('dependency '+key)
    plan=selectors()
    if z['queries']!=plan or z['previous']!=PRE:raise ValueError('selectors')
    return plan
def get_public(code):
    plan=validate(code);DEST.mkdir(exist_ok=True)
    for call in plan:
        i=call['number'];f=DEST/('%02d.csv.gz'%i);s=DEST/('%02d.json'%i)
        if f.exists()or s.exists():raise FileExistsError('already tried')
        u=requests.Request('GET',PATH,params=call['params']).prepare().url
        log=dict(utc=now(),selector=call,seal=DS,transport=code,failed=[])
        for attempt in [1,2]:
            try:
                r=requests.get(PATH,params=call['params'],timeout=(25,100),auth=Public(),allow_redirects=False,headers={'User-Agent':'CoolHostArchiveStudy/1.0'})
            except requests.RequestException as e:
                log['failed'].append(dict(utc=now(),error=type(e).__name__))
                if attempt==1:time.sleep(8.)
                continue
            log.update(status=r.status_code,nbytes=len(r.content),sha256=sha(r.content),url=r.url)
            if r.status_code==200 and r.url==u:
                try:
                    a=projected(i,r.content);write(f,a);log.update(n=len(a),output=dig(f))
                except (UnicodeError,ValueError,StopIteration,KeyError)as err:log['error']=type(err).__name__
            if not log.get('output'):log['service']=reason(r)
            break
        jwrite(s,log);print(i,log.get('status'),log.get('n'),log.get('service',''),flush=True)
        if not log.get('output'):break
        time.sleep(4.)
def authenticated_keys(code):
    for call in validate(code):
        i=call['number'];f=DEST/('%02d.csv.gz'%i);s=DEST/('%02d.json'%i)
        z=json.loads(s.read_bytes());a=read(f)
        if z['seal']!=DS or z['selector']!=call or z['transport']!=code or z['output']!=dig(f)or len(a)!=z['n']:raise ValueError('response')
        check_rows(i,a)
        yield i,sorted(a,key=lambda x:(float(x['Time']),int(x['recno'])))
def analyze(code,dest):
    before=detector.verified
    try:
        detector.verified=authenticated_keys
        detector.run(code,dest)
    finally:detector.verified=before
if __name__=='__main__':
    if len(sys.argv)==3 and sys.argv[1]=='--request':get_public(sys.argv[2])
    elif len(sys.argv)==3 and sys.argv[1]=='--score':
        if (R/'result').exists():raise FileExistsError('result exists')
        analyze(sys.argv[2],R/'result')
    elif len(sys.argv)==2:print('Same registered public keys',len(validate(sys.argv[1])))
    else:raise SystemExit('Supply amendment SHA256.')
