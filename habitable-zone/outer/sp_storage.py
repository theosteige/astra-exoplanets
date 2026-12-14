"""Allow the regional public storage router for the very same CADC product."""
from sp_canonical import *
PREV_ROUTE='059f8d89919e03e82aa4a1edfaab8bf73dbf05f113f199009ba326c4f71377a1'
SECOND=OUT2/'headers.jsonl'
OUT3=SP/'discovery_data'
STORE=SP/'storage.json'
def authorized_storage(h):
    if dig(STORE)!=h:raise ValueError('storage seal')
    q=raw(STORE)
    if q['previous']!=PREV_ROUTE:raise ValueError('routing change')
    for k,d in q['files'].items():
        p=Path(k)
        if not p.resolve().is_relative_to(Path.cwd())or dig(p)!=d:raise ValueError('amendment path')
    sel=test_scope(PREV_ROUTE)
    msgs=[json.loads(s)for s in SECOND.read_text().splitlines()]
    if len(msgs)!=6 or any(x.get('error')!='public status 303'or 'data'in x or x['seal']!=LOCK or any(y['status']!=303 for y in x['attempts'])for x in msgs):raise ValueError('not only 303')
    if not {x['key']for x in msgs}<={x['key']for x in sel}:raise ValueError('scope')
    return sel
def identical(uri,url):
    p=urlsplit(url);host=p.hostname or ''
    public=host==urlsplit(RAVEN).hostname or host.endswith('.canfar.net')or host.endswith('.cadc-ccda.hia-iha.nrc-cnrc.gc.ca')
    path=unquote(p.path)
    return bool(public and p.scheme=='https'and not (p.query or p.fragment or p.username or p.password)and p.port in (None,443)and path.endswith('/'+uri)and '..'not in path.split('/'))
class SameObject(requests.Session):
    def get(self,url,**kwargs):
        if not re.fullmatch(re.escape(RAVEN)+r'cadc:CFHT/[0-9]+v\.fits',url)or kwargs.get('allow_redirects',True):raise ValueError('source or route')
        target=url;uri=url[len(RAVEN):]
        for step in range(7):
            if not identical(uri,target):raise ValueError('detached URI')
            r=super().get(target,**kwargs)
            if r.status_code not in (301,302,303,307,308)or step==6:return r
            loc=urljoin(target,r.headers.get('Location',''))
            if not identical(uri,loc):return r
            r.close();target=loc
def exact(r):
    if not hasattr(THREAD,'net'):
        THREAD.net=SameObject();THREAD.net.headers.update({'User-Agent':'CoolHostArchiveStudy/1.0','Accept-Encoding':'identity'})
    return read_one(r)
def collect(h):
    authorized_storage(h);sp_fetch.OUT=OUT3;sp_fetch.read_one=exact;sp_fetch.stage(LOCK)
if __name__=='__main__':
    import sys
    collect(sys.argv[1])
