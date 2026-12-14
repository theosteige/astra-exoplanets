"""Explicit public-only source guard. A restriction is an omission, never a substitution."""
from tt_ground_test import *
SECOND='a6bce25747f8b260a3ac7c2fbe68602c417b10229835f88bf7a0f3dd0a1834ee'
COMMIT='8131b2d16cb73c4a45ac1847f537cc5a43db6f81'
def run():
    rows=verify(SECOND,COMMIT);audit=[]
    for tid,src in json.loads((G/'sources.json').read_bytes()).items():
        z=requests.get(src['url'],timeout=(8,40));z.raise_for_status()
        assert hashlib.sha256(z.content).hexdigest()==src['raw_sha256']
        files={str(r['fid']):r for r in z.json()['files']}
        for r in rows:
            if r['tic']!=tid:continue
            a=files[r['fid']];assert hashlib.sha256(a['fname'].encode()).hexdigest()==r['fname_sha256']
            tag=str(a['ftag']);group=str(a['fgroup']or'').lower()
            assert tag not in ('464153','474856')
            audit.append(dict(tic=tid,fid=r['fid'],category=group,public=int(group=='public'),utc=utc()))
    assert len(audit)==63
    write(G/'visibility.csv',audit);print(Counter((v['tic'],v['category'])for v in audit),flush=True)
if __name__=='__main__':run()
