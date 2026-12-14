"""First-pass public host-name matching only. A non-match never establishes novelty."""
from acquire import D,A,write,sha,csv,io,Path,json,sys,stamp
from collections import defaultdict,Counter
import re

def snapshots(catalog,trees):
 for name in ['nasa_toi','exo_toi','exo_ctoi','k2']:
  p=catalog/(name+'.dat');info=json.loads(p.with_suffix('.json').read_text())
  yield name,p,info['url']
 p=catalog/'prior_scan'/'h24033274_README.md'
 yield 'H24033274',p,'https://zenodo.org/api/records/24033274/files/README.md/content'
 for name in ['candidate_table','tce_table']:
  p=trees/'lastovka'/(name+'.txt');info=json.loads(p.with_suffix('.txt.meta').read_text())
  yield 'lastovka_'+name,p,info['url']
 for name in ['exo_tree','sky_tree']:
  p=trees/(name+'.txt');url=p.read_text().splitlines()[0]
  yield name,p,url+'?recursive=1'
 sha_ref=url.split('/')[-1]
 for p in sorted(trees.glob('tess-*.md')):
  yield 'skydex_'+p.stem,p,'https://raw.githubusercontent.com/macrogrants/skydex/'+sha_ref+'/findings/'+p.name
def ids(name,body):
 if name in ['nasa_toi','exo_toi','exo_ctoi','k2']:
  for v in csv.DictReader(io.StringIO(body.lstrip('\ufeff'))):
   if name=='k2':
    for key in ['tic_id','epic_hostname']:
     z=re.search(r'\d+',v[key]or'')
     if z:yield ('tic'if key=='tic_id'else'epic'),z.group(0)
   else:
    tid=v['tid'if name=='nasa_toi'else'TIC ID']
    if tid.strip().isdigit():yield 'tic',tid.strip()
 elif name.startswith('lastovka_'):
  for v in re.findall(r'^\s*([0-9]{4,12})\s+',body,re.M):yield 'tic',v
 elif name=='H24033274':
  for v in re.findall(r'\|\s*(\d{5,12})\s*\|',body):yield 'tic',v
 elif name=='exo_tree':
  for v in re.findall(r'(?:candidates|checked|reviews)/(\d{3,11})[-_]',body):yield 'tic',v
 else:
  for v in re.findall(r'(?<!\d)(\d{4,20})(?!\d)',body):
   yield 'tic',v;yield 'epic',v;yield 'gaia',v
def screen(records):
 index=defaultdict(set);metadata=[]
 for name,p,url in records:
  b=p.read_bytes();entries=set(ids(name,b.decode()))
  metadata.append(dict(name=name,url=url,sha256=sha(b),bytes=len(b),id_keys=len(entries)))
  for entry in entries:index[entry].add(name)
 rows=[];ct=Counter();count=0
 for group in ['primary','external','blocked']:
  d=D if group=='primary'else D/group
  for s in csv.DictReader((d/'sample.csv').open()):
   count+=1;matched=set()
   for tag,key in [('tic','tid'),('epic','epic'),('gaia','Gaia')]:
    matched.update(index[tag,s[key]])
   if not matched:continue
   ct.update(matched)
   rows.append(dict(stage=group,epic=s['epic'],tid=s['tid'],k2_entry=s['known'],identifier_hits=' '.join(sorted(matched))))
 out=io.StringIO();w=csv.DictWriter(out,list(rows[0]),lineterminator='\n');w.writeheader();w.writerows(rows)
 return out.getvalue().encode(),dict(stars=count,matched_stars=len(rows),counts=dict(sorted(ct.items())),metadata=metadata)
def build(root,tree):
 data,meta=screen(snapshots(Path(root),Path(tree)));p=Path('findings/identifier_hits.csv')
 if p.exists():raise RuntimeError('index exists')
 meta.update(utc=stamp(),sha256=sha(data),scope='Identifier filter. Skydex uses repository filenames plus five TESS collections. Exofinder uses candidate, checked and review paths. No absence claim from an index or from metadata. TCE matches and nearby hosts require manual review.')
 write(p,data);write(p.with_suffix('.json'),(json.dumps(meta,indent=2)+'\n').encode())
 print('stars',meta['stars'],'matches',meta['matched_stars'],meta['counts'])
def refresh():
 from prep import get
 source=json.loads(Path('findings/identifier_hits.json').read_text())
 rows=[]
 for rec in source['metadata']:
  name,url=rec['name'],rec['url'];p='public_index/'+name+'.raw';b=get(p,url)
  if b is None:raise RuntimeError(name)
  if name in ('exo_tree','sky_tree'):
   prefix=('candidates/','checked/','reviews/')if name=='exo_tree'else'findings/'
   obj=json.loads(b)
   if obj.get('truncated'):raise RuntimeError('incomplete source tree')
   z=[x['path']for x in obj['tree']if x['path'].startswith(prefix)]
   p='public_index/'+name+'.txt'
   write(A/p,(url.split('?')[0]+'\n'+'\n'.join(z)+'\n').encode())
  rows.append((name,A/p,url))
 data,meta=screen(rows);write(Path('tmp/identifier_refresh.csv'),data)
 print('current data',meta['counts'],'same matches',sha(data)==source['sha256'])
if __name__=='__main__':
 if sys.argv[1]=='build':build(*sys.argv[2:4])
 elif sys.argv[1]=='refresh':refresh()
 else:raise ValueError(sys.argv[1])
