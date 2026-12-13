"""Get H Company public candidate deposit and verify Zenodo checksums."""
import hashlib,json,requests,zipfile
from pathlib import Path
meta=Path('h_meta.json')
if not meta.exists():
 r=requests.get('https://zenodo.org/api/records/24033274',timeout=35);r.raise_for_status();meta.write_bytes(r.content)
d=json.loads(meta.read_bytes());print(d['metadata']['title'])
for f in d['files']:
 p=Path('h_'+f['key'])
 if not p.exists():
  r=requests.get(f['links']['self'],timeout=60);r.raise_for_status();p.write_bytes(r.content)
 assert 'md5:'+hashlib.md5(p.read_bytes()).hexdigest()==f['checksum']
 if p.suffix=='.zip':
  with zipfile.ZipFile(p) as z:
   print(z.namelist()[:20]);print([(k,z.getinfo(k).file_size)for k in z.namelist() if k.endswith('.csv')][:9])
