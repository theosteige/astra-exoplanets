"""Conservative metadata audit of all prospective held-out sectors against the earlier campaign."""
import csv, re, os, hashlib, json, datetime
from pathlib import Path
P=Path(os.environ['P'])
def rows(p):
 with open(p) as f:yield from csv.DictReader(f)
def digest(p):
 return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def check():
 split=Path('split.csv')
 assert digest(split)==json.loads(Path('split.sha256.json').read_bytes())['split.csv']
 targets={(int(x['tic']),int(x['sector'])):x['method'] for x in rows(split) if x['discovery']=='False' and x['role']=='test'}
 flagged={k:set() for k in targets};stars=set(t for t,s in targets)
 for f in sorted((P/'results'/'extra_sectors').glob('*_lock.csv')):
  for row in rows(f):
   if 'sector' not in row:continue
   k=int(row['tic']),int(row['sector'])
   if k in targets:flagged[k].add(f.name)
 for tic in sorted(stars):
  for tree in ['sparse','focused','tpf','lc','dv']:
   base=P/'data'/tree/str(tic)
   if not base.is_dir():continue
   for f in base.rglob('*'):
    if not f.is_file():continue
    m=re.match(r'^(?:qlp-s|tp_|ffi_|fast|spoc-s|s)?(\d{1,4})\.(?:fits|txt|npz|wcs|hdr|json)',f.name)
    if m:
     k=(tic,int(m[1]))
     if k in targets:flagged[k].add(tree+'/'+f.name)
    elif tree in ('sparse','focused','tpf') and re.search(r'(?:\.npz|\.fits)$',f.name) and not re.match(r'^(?:sm_|tess[0-9]+-prf|poss|[0-9]+_[0-9]+)',f.name):
     for k in targets:
      if k[0]==tic:flagged[k].add('inspect/'+tree+'/'+f.name)
 out=Path('prior_access.csv')
 with out.open('w',newline='') as h:
  w=csv.writer(h);w.writerow(['tic','sector','method','history'])
  for k in sorted(targets):w.writerow([*k,targets[k],';'.join(sorted(flagged[k]))])
 print(len(targets),'test slots',len(stars),'stars',sum(bool(v)for v in flagged.values()),'flagged',digest(out))
if __name__=='__main__':check()
