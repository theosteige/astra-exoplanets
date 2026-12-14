"""Repeat the exact authorized D query after an 887-byte response. No filter or model changes."""
import shutil
import gg_release as release
from gg_confirm import FIRST
from gg_run import *
SECOND='8f5f5e079200779a9652a5f69be49a1502f98b2b6333364069ee39c33c5169f5'
RETRY=U/'resend.json';OPATH=OBS;NEW=U/'resend'
SITES=['https://'+h+'/viz-bin/asu-tsv' for h in ['vizier.cfa.harvard.edu','vizier.cds.unistra.fr','vizier.u-strasbg.fr']]
def choose():
    release.OBS=OPATH
    r=authorized(FIRST,SECOND)['requested']
    localproof=[proof(x,FIRST,SECOND)for x in r[:2]]
    g=r[-1];err=json.loads((OPATH/'gaps.json').read_bytes())
    if err['error']!='ValueError'or err['selection']!=g or err['http'][0]['nbytes']!=887 or g['url']!=SITES[0]or(OPATH/'gaps.csv.gz').exists():raise ValueError('unexpected state')
    return dict(allocation=FIRST,confirmation=SECOND,local=localproof,request=g,sites=SITES,policy='Exactly one attempt per ASU service alias, 20 s between attempts, stop on 429 or 403, stop on identity or shape mismatch. Retry only transport or non-TSV responses. Never change any parameter.')
def check(code):
    m=once(RETRY,code);req=choose()
    if m['scope']!=req:raise ValueError('metadata')
    print('verified resend',len(m['files']),req['request']['n'],flush=True)
    return req['request']
def seal():
    if RETRY.exists()or NEW.exists()or RESULT.exists():raise ValueError('duplicate')
    files=[Path('gg_retry.py'),ALLOC,CONF,U/'first_fetch_start.txt',*sorted(OPATH.iterdir())]
    if len(files)!=9:raise ValueError('files')
    jwrite(RETRY,dict(utc=now(),scope=choose(),files={str(p):dig(p)for p in files}))
    print('sealed',dig(RETRY));check(dig(RETRY))
def fetch(code):
    if any(dig(Path('..')/k)!=v for k,v in GUARDS.items()):raise ValueError('external')
    g=check(code)
    if NEW.exists()or RESULT.exists():raise ValueError('already attempted')
    NEW.mkdir()
    for item in ('cls','vis'):
        for ext in ('.csv.gz','.json'):
            f=OPATH/(item+ext);shutil.copyfile(f,NEW/f.name)
    log=dict(code=FIRST,confirmation=SECOND,selection=g,utc=now(),phase='science',retry=code,http=[])
    m=NEW/'gaps.json';f=NEW/'gaps.csv.gz'
    try:
        params=dict(g['query'],**{'-out':','.join(g['science'])})
        for n,site in enumerate(SITES):
            if n:time.sleep(20)
            desc,b=get(site,params,150);log['http'].append(desc)
            if desc.get('status')in (403,429):raise ValueError('cooldown')
            if desc.get('status')!=200:continue
            lines=b.splitlines();headers=[x for x in lines if x and not x.startswith(b'#')]
            desc['body_meta']=dict(comment_count=sum(x.startswith(b'#')for x in lines),noncomments=len(headers),header_sha=sha(headers[0])if headers else None,messages=[x[:155].decode('ascii','replace')for x in lines if x.startswith((b'#ERROR',b'#INFO Error',b'#INFO Warning'))][:4])
            if not headers or not b.startswith(b'#'):continue
            rows=parse_tsv(b,g['science']);validate_rows(g,rows,'science');break
        else:raise ValueError('non-TSV')
    except Exception as e:
        jwrite(m,dict(log,error=type(e).__name__));raise
    write(f,rows);jwrite(m,dict(log,output=dig(f)))
    print('science',g['id'],len(rows),dig(f),flush=True)
    bind(code)
def bind(code):
    g=check(code);release.OBS=NEW
    for x in ('cls.csv.gz','vis.csv.gz','cls.json','vis.json'):
        if dig(NEW/x)!=dig(OPATH/x):raise ValueError('local copying')
    meta=json.loads((NEW/'gaps.json').read_bytes())
    if meta['retry']!=code or meta['selection']!=g:raise ValueError('retry')
    load(FIRST,SECOND)
if __name__=='__main__':
    cmd,*a=sys.argv[1:]
    if cmd=='seal' and not a:seal()
    elif cmd=='verify':check(*a)
    elif cmd=='fetch':fetch(*a)
    elif cmd=='run':sys.addaudithook(offline);bind(*a);run(FIRST,SECOND)
    else:raise ValueError('mode')
