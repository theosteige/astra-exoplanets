"""Follow the archive's HTTPS public location only for the identical registered file."""
from sp_fetch import *
import sp_fetch
from urllib.parse import urljoin,unquote
LOCK='8befc04b5540e5baddf6a107988c5161a542c217106bd4cad31f8abe99af53d8'
FAILED=OUT/'headers.jsonl'
OUT2=SP/'public_headers'
ROUTE=SP/'route.json'
def test_scope(h):
    if dig(ROUTE)!=h:raise ValueError('route seal')
    q=raw(ROUTE)
    if q['allocation']!=LOCK:raise ValueError('allocation changed')
    for k,d in q['files'].items():
        p=Path(k)
        if not p.resolve().is_relative_to(Path.cwd())or dig(p)!=d:raise ValueError('bad amendment path')
    approved_rows=approved(LOCK)
    old=[json.loads(s)for s in FAILED.read_text().splitlines()]
    if len(old)!=6 or any(x.get('error')!='public status 301'or 'data'in x or x['seal']!=LOCK or any(y['status']!=301 for y in x['attempts'])for x in old):raise ValueError('not only 301')
    if not {x['key']for x in old}<={x['key']for x in approved_rows}:raise ValueError('changed access')
    return approved_rows
class PublicFile(requests.Session):
    def get(self,url,**kwargs):
        if not re.fullmatch(re.escape(RAVEN)+r'cadc:CFHT/[0-9]+v\.fits',url):raise ValueError('source')
        if kwargs.get('allow_redirects',True):raise ValueError('requires checked redirects')
        target=url;origin=urlsplit(url)
        for step in range(4):
            r=super().get(target,**kwargs)
            if r.status_code not in (301,302,303,307,308)or step==3:return r
            loc=urljoin(target,r.headers.get('Location',''));p=urlsplit(loc)
            known=p.hostname==origin.hostname or bool(re.fullmatch(r'cadc-[a-z]+-[0-9]+\.canfar\.net',p.hostname or ''))
            if not known or p.scheme!='https'or p.query or p.fragment or p.username or p.password or p.port not in (None,443)or unquote(p.path)!=origin.path:return r
            r.close();target=loc
def checked(r):
    if not hasattr(THREAD,'net'):
        THREAD.net=PublicFile();THREAD.net.headers.update({'User-Agent':'CoolHostArchiveStudy/1.0','Accept-Encoding':'identity'})
    return read_one(r)
def run(h):
    test_scope(h)
    sp_fetch.OUT=OUT2;sp_fetch.read_one=checked
    sp_fetch.stage(LOCK)
if __name__=='__main__':
    import sys
    run(sys.argv[1])
