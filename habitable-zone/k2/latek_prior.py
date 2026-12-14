"""Identifier-only triage of the added repeat stars against survey-time snapshots."""
from public_index import *
def compare(source):
 rows=list(csv.DictReader(open('design/latek/sample.csv')))
 index=defaultdict(set);data=[]
 for name,p,url in source:
  b=p.read_bytes();entries=set(ids(name,b.decode()))
  data.append(dict(name=name,url=url,sha256=sha(b),size=len(b)))
  for key in entries:index[key].add(name)
 hits=[]
 for r in rows:
  matches=set()
  for tag,key in [('tic','tid'),('epic','epic'),('gaia','Gaia')]:matches.update(index[tag,r[key]])
  if matches:hits.append(dict(epic=r['epic'],tid=r['tid'],identifier_hits=' '.join(sorted(matches))))
 s=io.StringIO();w=csv.DictWriter(s,['epic','tid','identifier_hits'],lineterminator='\n');w.writeheader();w.writerows(hits)
 return s.getvalue().encode(),data
def build(catalog,trees):
 b,src=compare(snapshots(Path(catalog),Path(trees)))
 f=Path('findings/latek/identifier_hits.csv')
 if f.exists():assert f.read_bytes()==b
 else:
  write(f,b);write(f.with_suffix('.json'),(json.dumps(dict(utc=stamp(),sources=src,sha256=sha(b),scope='Initial index only. Absence of an index identifier is insufficient to show novelty.'),indent=2)+'\n').encode())
 print('possible prior records',b.count(b'\n')-1)
if __name__=='__main__':build(*sys.argv[1:])
