"""Freeze an explicitly retrospective discovery-only morphology challenge."""
import sys,json,gzip
from pathlib import Path
from anchored_catalog import prepare,G,F,R,KEY,PRIOR,verify,sha,pin,stamp
def create():
    prepare()
    d=json.loads((R/'registration.json').read_bytes())
    prior=json.loads((F/'sha256.json').read_bytes())
    files={Path(x)for x in set(d['inputs'])|set(prior)}
    files.update({F/'sha256.json',R/'registration.json',R/'seal.json'})
    files.update(Path(x)for x in ('anchored_model.py','anchored_mock.py','anchored_catalog.py','anchored_freeze.py','anchored_report.py','anchored_run.py'))
    files.update(G/p for p in ('products.csv','comparisons.csv','clocks.csv','PROTOCOL.md','synthetic.csv'))
    for p in files:
        b=p.read_bytes();assert len(b)<5000000 and b'/'+b'Users/'not in b,p
        if p.suffix=='.gz':assert b'/'+b'Users/'not in gzip.decompress(b),p
    t=stamp()
    post=dict(utc=t,parent=KEY,previous=PRIOR,
       scope='Repeated assessment after inspecting parent Deep search. 107 already opened C5 or C18 paired products, all else closed.',
       rule='Only the 28 fixed periods, both signs, nominated clocks and controls. No follow-up without separate authorization.',
       release='After detached verification of this registration. Zero retrievals. No inference on C16, C17, unseen C18, TESS or other archives.',
       inputs={str(p):sha(p.read_bytes())for p in sorted(files)})
    key=G/'registration.json';pin(key,(json.dumps(post,indent=2)+'\n').encode())
    lock=sha(key.read_bytes())
    msg=dict(utc=t,registration_sha256=lock,clocks=sha((G/'clocks.csv').read_bytes()),products=sha((G/'products.csv').read_bytes()))
    pin(G/'seal.json',(json.dumps(msg,indent=2)+'\n').encode())
    verify(lock);print(len(files),'inputs. Seal',sha((G/'seal.json').read_bytes()))
if __name__=='__main__':
    if sys.argv[1:]==['--create']:create()
    elif len(sys.argv)==3 and sys.argv[1]=='--check':verify(sys.argv[2])
    else:raise RuntimeError('--create or --check SHA')
