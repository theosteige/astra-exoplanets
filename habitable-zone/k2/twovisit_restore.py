"""Offline verification or optional replay of the signed two-visit discovery inputs.

On a fresh machine, the regional mission time + status projections under the
results folder replace the absent earlier standard-light-curve bundles. Only
the EVEREST and K2SFF retrievals can use the network during a replay.
"""
from pathlib import Path
import json,gzip,sys,shutil,time
from twovisit_catalog import assignments,check,A,R,F,sha,keep
from twovisit_history import HISTORY
from compacts_restore import download,repack
from acquire import product,paths
from everest_prefix import prefix,url
def names():
    for (e,c),v in assignments().items():
        assert v['FCOR_url']==url(e,c)
        assert v['SFF_url']=='https://archive.stsci.edu/hlsps/'+product(e,c)
        assert c in (5,18)and v['archive']=='everest_light'
        yield e,c,v,A/v['archive']/f'{e}_{c}.npz',paths(e,c)[0]
def receipts():
    items=json.loads(gzip.decompress(HISTORY.read_bytes()))['receipts']
    for e,c,v,a,b in names():
        for k,p in [('FCOR',a),('SFF',b),('status',A/'pdc'/f'{e}_c{c}.npz')]:
            data=items[str(p.with_suffix('.json'))].encode()
            assert sha(data)==v[k+'_receipt']
            q=json.loads(data)
            assert q['epic']==e and q['camp']==c and q['sha256']==v[k]and q['url']==v[k+'_url']
    return items
def restore(seal):
    b=(R/'registration.json').read_bytes()
    assert __debug__ and sha(b)==seal
    for k,h in json.loads(b)['inputs'].items():assert sha(Path(k).read_bytes())==h
    check();items=receipts()
    report=json.loads((F/'sha256.json').read_bytes())
    for e,c,v,a,b in names():
        if not(A/'pdc'/f'{e}_c{c}.npz').exists():
            q=F/'status'/f'{e}_{c}.npz'
            assert sha(q.read_bytes())==report[str(q)]
    for e,c,v,a,b in names():
        if a.is_file():assert sha(a.read_bytes())==v['packed']
        else:
            f=prefix(download(v['FCOR_url'],int(v['FCOR_size'])))
            assert sha(f)==v['FCOR']
            packet=repack(e,c,f);assert sha(packet)==v['packed']
            keep(a,packet)
        if b.is_file():assert sha(gzip.decompress(b.read_bytes()))==v['SFF']
        else:
            data=download(v['SFF_url']);assert sha(data)==v['SFF']
            keep(b,gzip.compress(data,mtime=0))
        for p in (a,b):
            k=p.with_suffix('.json')
            keep(k,items[str(k)].encode())
if __name__=='__main__':
    if sys.argv[1:]==['--check']:receipts()
    elif len(sys.argv)==3 and sys.argv[1]=='--restore':restore(sys.argv[2])
    else:raise RuntimeError('Use --check or --restore SHA')
