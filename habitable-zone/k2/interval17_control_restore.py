"""Optional reconstruction of only the previously signed non-target comparison inputs."""
import sys,io,gzip,time,json
from pathlib import Path
import numpy as np
from astropy.io import fits
from acquire import session
from interval17_access import prefix,room
from interval17_freeze import verify
from interval17_guard import controls,sha,blob,digest,pin,C5,A,NEVER,TARGET,POSITIVES
from interval17_data import links,authorized,ANALOG,POSITIVEDIR,positive,analog

def download(url,size,allowed,kind):
    if url not in allowed or kind not in ('K2SFF','mission','FCOR'):raise ValueError('Exposure excluded')
    if not 0<size<1200000:raise ValueError('Size cap')
    assert not any(str(e)in url for e in NEVER+TARGET)
    room();time.sleep(1.8)
    h={'Accept-Encoding':'identity'}
    if kind=='FCOR':h['Range']='bytes=0-'+str(size-1)
    with session().get(url,headers=h,stream=True,timeout=(12,60))as r:
        r.raise_for_status()
        b=r.raw.read(size)
        if kind=='FCOR':b=prefix(b)
        assert len(b)==size
        return b
def repack(e,c,b):
    with fits.open(io.BytesIO(b),memmap=False)as hd:
        h=hd[0].header
        assert int(h.get('KEPLERID',e))==e and int(h.get('CAMPAIGN',c))==c
        z=hd[1].data;t=z['TIME'].astype(float);f=z['FCOR'].astype(float);q=z['QUALITY'].astype(np.int32)
        good=np.isfinite(t)&np.isfinite(f)&(f>0)
        out=io.BytesIO();np.savez_compressed(out,t=t[good],f=f[good],q=q[good])
        return out.getvalue()
def restore(key):
    verify(key);x,rec,pos=controls();permitted=authorized()
    allowed={u for e in permitted for u in links(e).values()}|{links(e,c)[k]for e,c in POSITIVES for k in ('K2SFF','FCOR')}
    for v in rec:
        e=int(v['epic'])
        if e not in permitted:continue
        name=v['product'];p=ANALOG/f'{e}_c17_{name}.gz'
        assert v['url']==links(e)[name]
        if not p.exists():
            b=download(v['url'],int(v['bytes']),allowed,name)
            assert sha(b)==v['sha256']
            pin(p,gzip.compress(b,2,mtime=0))
        assert sha(gzip.decompress(p.read_bytes()))==v['sha256']
    ledger=json.loads(gzip.decompress((C5/'history.json.gz').read_bytes()))['receipts']
    for v in pos:
        e=int(v['epic']);c=int(v['campaign'])
        assert (e,c)in POSITIVES and (POSITIVEDIR/f'{e}_{c}.npz').is_file()
        for k,p in [('FCOR',A/v['archive']/f'{e}_{c}.npz'),('SFF',A/'train'/f'{e}_c{c}.txt.gz')]:
            note=p.with_suffix('.json');text=ledger[str(note)].encode();assert sha(text)==v[k+'_receipt']
            if not p.exists():
                b=download(v[k+'_url'],int(v[k+'_size']),allowed,'K2SFF'if k=='SFF'else k)
                assert sha(b)==v[k]
                payload=repack(e,c,b)if k=='FCOR'else gzip.compress(b,mtime=0)
                if k=='FCOR':assert sha(payload)==v['packed']
                pin(p,payload)
            pin(note,text)
        positive(e,c)
    for e in permitted:analog(e)
if __name__=='__main__'and len(sys.argv)==3 and sys.argv[1]=='--restore':restore(sys.argv[2])
