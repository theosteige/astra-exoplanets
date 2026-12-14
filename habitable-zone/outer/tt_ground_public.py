"""Visibility allowlist for sealed file IDs. No credentials, no redirects."""
import tt_ground_test as test
from tt_ground_visibility import SECOND,COMMIT
from tt_ground_test import *
def go():
    rows=verify(SECOND,COMMIT)
    cat={x['fid']:x for x in read(G/'visibility.csv')}
    assert len(cat)==len(rows)
    allowed=set()
    for r in rows:
        assert cat[r['fid']]['tic']==r['tic']
        assert cat[r['fid']]['category'] in ('tfopwg','','public')
        # ExoFOP tfopwg optional period of up to 12 months expires after first upload.
        assert '2010-01-01'<r['fdate']<'2025-12-01'
        allowed.add(r['url'])
    assert len(allowed)==63
    p=G/'public_only.json'
    if not p.exists():
        p.write_text(json.dumps(dict(utc=utc(),max_upload=max(r['fdate']for r in rows),policy='https://exofop.ipac.caltech.edu/tess/help.php',interpretation='The public field in visibility.csv records the literal fgroup string public only. tfopwg group membership and optional 12-month proprietary period are different fields. Every selected entry is older than that period and neither excluded 2026 proprietary tag occurs. Anonymous GET only, no sign-in or redirects.',fids=sorted(r['fid']for r in rows)),sort_keys=True,indent=2)+'\n')
    denied=set()
    def public_get(url,**options):
        if url not in allowed or url in denied:raise RuntimeError('not publicly available')
        with requests.Session()as s:
            s.trust_env=False
            a=s.get(url,allow_redirects=False,**options)
            if a.is_redirect or a.status_code in (401,403,407) or a.content.lstrip().startswith(b'<'):
                denied.add(url);raise RuntimeError('not publicly available')
            return a
    test.requests=NS(get=public_get,RequestException=requests.RequestException)
    test.run(SECOND,COMMIT)
if __name__=='__main__':go()
