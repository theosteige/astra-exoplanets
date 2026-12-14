"""Read-only check of an offloaded copy. No archive access, no edits."""
from pathlib import Path
import argparse,csv,gzip,json,hashlib
from collections import defaultdict
D=Path(__file__).resolve().parent
ALLOWED=('unreferenced','unsealed_reference')
def digest(f):
    a=hashlib.sha256()
    with f.open('rb') as z:
        for part in iter(lambda:z.read(2**20),b''):a.update(part)
    return a.hexdigest()
def check_index():
    x=json.loads((D/'counts.json').read_text())
    for n,h in x['attested'].items():
        if n.startswith('offload/'):
            f=D/Path(n).name
            if digest(f)!=h:raise ValueError(n)
    return x
def selected(cls):
    if cls not in ALLOWED:raise ValueError('Unsupported class')
    with gzip.open(D/(cls+'.csv.gz'),'rt')as f:rows=list(csv.DictReader(f))
    h={p:k for k,p in (line.split('  ',1)for line in (D/(cls+'.sha256')).read_text().splitlines())}
    if len(h)!=len(rows):raise ValueError('Digest count')
    for r in rows:
        if not r['g'].isdigit()or r['source']!='discovery/'+r['g']+'.npz' or r['keep_because'] or r['state']!=cls:raise ValueError('Selection mismatch')
        if not (r['repacked_sha256']==r['npz_sha256']==h[r['source']]):raise ValueError('Wrong digest')
    return rows
def verify(root,cls):
    x=check_index();rows=selected(cls);seen=set();size=0
    for r in rows:
        rel=r['source'];f=root/rel
        if f.is_symlink() or not f.resolve().is_relative_to(root.resolve()) or not f.is_file():raise ValueError(f)
        if f.stat().st_size!=int(r['bytes']) or digest(f)!=r['npz_sha256']:raise ValueError(f)
        seen.add(rel);size+=f.stat().st_size
    if len(seen)!=x['class_counts'][cls]['files'] or size!=x['class_counts'][cls]['bytes']:raise ValueError('Totals changed')
    print('Verified',cls,len(seen),'files',size,'bytes')
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('root',type=Path);a.add_argument('group',choices=ALLOWED);q=a.parse_args()
    verify(q.root,q.group)
