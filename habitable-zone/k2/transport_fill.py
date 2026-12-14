"""Permit MAST's exact 303 -> public S3 route only for three registered S91 stamps."""
from pathlib import Path
from urllib.parse import urlsplit,parse_qs
import json,re,sys
from compat_fill import a,check,adapter,AUTH,HERE
LOCK=HERE/'transport.json'
PERMIT=HERE/'transport_authorized.json'
SESSION=a.session


def identity(url):
    r,=[x for x in a.roster()[1].itertuples() if x.url==url and x.method=='TESSCut']
    assert r.sector==91 and r.tid in ('715179','2625223','176964482')
    return r.tid+'_'+str(r.sector)


def valid_path(url,destination):
    tag=identity(url)
    p=urlsplit(url)
    assert p.scheme=='https' and p.netloc=='mast.stsci.edu' and p.path=='/tesscut/api/v0.1/astrocut'
    q=parse_qs(p.query,strict_parsing=True)
    assert (q['sector'],q['units'],q['x'],q['y'])==(['91'],['px'],['7'],['7'])
    ra=q['ra'][0];dec=q['dec'][0]
    item=f'astrocut_{ra}_{dec}_7.0x7.0px.zip'
    target=urlsplit(destination)
    assert target.scheme=='https' and target.netloc=='stpubdata.s3.amazonaws.com'
    assert not target.fragment and not target.query
    assert re.fullmatch(r'/tess/public/staged_cutouts/[0-9a-zA-Z_-]{6,80}/'+re.escape(item),target.path)
    return tag


class Transport:
    def get(self,url,**kw):
        assert kw['allow_redirects'] is False
        start=a.stamp()
        s=SESSION()
        r=s.get(url,**kw)
        if r.status_code!=303:return r
        with r:
            assert not r.content
            destination=r.headers['Location']
            tag=valid_path(url,destination)
            m=dict(started=start,url=url,mast_code=303,received=a.stamp(),bytes=0,destination=destination)
        q=s.get(destination,**kw)
        m.update(result=q.status_code,ended=a.stamp(),zip_bytes=len(q.content),zip_sha256=a.sha(q.content))
        path=HERE/'staging'/(tag+'.json')
        if path.exists():
            path=a.DATA/'replay'/(tag+'_stage_'+str(len(list((a.DATA/'replay').glob(tag+'_stage_*.json'))))+'.json')
        a.save(path,m)
        return q


def main(transport,compat,digest,stage,root):
    if not __debug__:raise RuntimeError('Checks require assertions')
    assert a.sha(LOCK.read_bytes())==transport
    for name,h in json.loads(LOCK.read_bytes()).items():
        assert a.sha(Path(name).read_bytes())==h,name
    check(compat)
    approval=json.loads(AUTH.read_bytes())
    assert approval['registration']==digest and approval['compatibility']==compat and approval['clearance']=='discovery'
    h=json.loads((HERE/'redirect_path.json').read_bytes())
    assert valid_path(h['url'],'https://stpubdata.s3.amazonaws.com'+h['destination'])=='715179_91'
    if stage=='--check':
        a.authorize(digest)
        print('Verified MAST staging path and all pre-existing file checks')
        return
    assert stage=='--restore'
    p=json.loads(PERMIT.read_bytes())
    assert p['registration']==digest and p['compatibility']==compat and p['transport']==transport
    assert re.fullmatch('[0-9a-f]{40}',p['private_remote']) and p['clearance']=='discovery'
    a.authorize(digest,online=True)
    a.pixels=adapter
    a.session=Transport
    a.restore(Path(root))


if __name__=='__main__':main(*sys.argv[1:])
