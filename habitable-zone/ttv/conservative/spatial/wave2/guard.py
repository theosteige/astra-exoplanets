"""Verify the local disk-threshold exception without changing any earlier commitment."""
from freeze_headers import *
import difflib
def check(root=D):
 h=verify(root);b=load(root/'mask_release.json')
 assert h==b['sha256']=='844ebaccc24b24e29f2635b8140203b30b8ceb7f8644785f67e0a62b9ee1c9dc'
 assert b['commit']=='c30e54f3aae579a7eaf5b93fb6cfdd673c6912b9'
 src=(root/'mask_run.py').read_bytes();s=b'free>10.5*2**30'
 assert src.count(s)==1 and (root/'mask_small.py').read_bytes()==src.replace(s,b'free>9.3*2**30')
 u=load(root/'storage.json')
 assert u['base']==h and u['hashes']=={k:digest(root/k)for k in ('guard.py','mask_release.json','mask_small.py')}
 d=digest(root/'storage.json')
 assert (root/'storage.sha256').read_text()==d+'  storage.json\n'
 return d
if __name__=='__main__':
 if sys.argv[1:]==['seal']:
  assert not (D/'ranges').exists()and not (D/'requests.jsonl').exists()
  save(D/'storage.json',dict(utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),base=verify(),purpose='Effective for structural metadata only. Substitute 9.3 GiB for the 10.5 GiB scratch margin under a total temporary 18 MiB incremental cap while below 10.5 GiB. The signed 136-header scope, strict 206 gate, single worker, timing and all other limits remain exact. No measurement access. Use mask_small.py preflight and rest after separate verification.',hashes={k:digest(D/k)for k in ('guard.py','mask_release.json','mask_small.py')}))
  with (D/'storage.sha256').open('x')as f:print(digest(D/'storage.json')+'  storage.json',file=f)
 print(check())
