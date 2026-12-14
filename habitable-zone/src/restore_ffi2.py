"""Rebuild discovery caches only, with immutable public-source and output checks."""
from pathlib import Path
import sys,csv,gzip,io,requests,datetime,json
import numpy as np
D=Path(__file__).resolve().parents[1]/'provenance/ffi2-cache'
sys.path.insert(0,str(D))
import reconstruct as rr
import verify as vr
def check():
    assert rr.D==D and vr.D==D
    assert vr.digest(D/'SHA256SUMS')=='9c7c9cb080106a3e0854e86e9dbb1b7d2b84124c244e4902fcbd005c23ee0c77'
    for line in (D/'SHA256SUMS').read_text().splitlines():
        h,f=line.split('  ',1)
        assert vr.digest(D/f)==h,f
    vr.check_index()
    z={r['g']:r for group in vr.ALLOWED for r in vr.selected(group)}
    assert len(z)==4862
    return z
def fetch(g,record,files):
    assert record['g']==g and record['state'] in vr.ALLOWED
    pairs=[v for v in files if v['g']==g]
    assert len(pairs)==int(record['visits'])
    a={}
    for v in pairs:
        assert v['state']==record['state'] and v['role']in {'D','T'}
        assert v['url'].startswith(('https://stpubdata.s3.amazonaws.com/','https://archive.stsci.edu/'))
        if v['sec']in a:raise ValueError('Duplicate sector')
        with requests.get(v['url'],timeout=(12,60),stream=True)as response:
            response.raise_for_status()
            raw=response.raw.read(int(v['bytes'])+1,decode_content=True)
        a[v['sec']]=rr.parse(raw,v)
    stream=io.BytesIO()
    np.savez_compressed(stream,**a)
    raw=stream.getvalue()
    assert len(raw)==int(record['bytes']) and rr.sha(raw)==record['npz_sha256']
    return raw
def run(action,stars):
    group=check()
    with gzip.open(D/'inputs.csv.gz','rt')as f: files=list(csv.DictReader(f))
    assert len(files)==19641
    if action=='audit':
        for cls in vr.ALLOWED:vr.verify(Path('ffi2'),cls)
        return
    assert action in ('recheck','restore') and stars
    for g in stars:
        rec=group[g]
        data=fetch(g,rec,files)
        path=Path('ffi2')/rec['source']
        if path.exists():assert path.read_bytes()==data
        elif action=='restore':
            path.parent.mkdir(parents=True,exist_ok=True)
            with path.open('xb') as output:output.write(data)
        print(json.dumps(dict(utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),action=action,star=g,
            size=len(data),sha256=rr.sha(data),visits=rec['visits'],group=rec['state'])),flush=True)
if __name__=='__main__':run(sys.argv[1],sys.argv[2:])
