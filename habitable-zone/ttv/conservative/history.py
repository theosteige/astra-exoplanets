"""Role guard covering previous commitments, including spent windows. No product reads."""
from shortlist import *
import zipfile
def main():
 t0=read(D/'pairs.csv')
 extra=[r for r in read(I/'pairs.csv')if r['KIC']in {s['KIC']for s in read(I/'screen.csv')if s['ranked']=='1'}]
 current={t['KIC']:t for t in t0+extra};assert len(current)==61
 P=D.parent.parent;blocked=set();markers={};receipts={};seen={};input_hashes={}
 for tag in ['kepler','temper']:
  base=A/tag
  for p in sorted(base.rglob('prospective.json')):
   v=json.loads(p.read_text());b=sorted(str(t['KIC'])for t in v['targets'])
   key=str(p.relative_to(P));blocked.update(b);markers[key]=b;input_hashes[key]=digest(p.read_bytes())
  pattern=tag+'_reserved'
  q=sorted(x.name for x in (P/pattern).iterdir()if x.is_dir() and x.name.isdigit())
  markers[pattern]=q;blocked.update(q)
  r=read(base/'roster.csv.gz')
  input_hashes[str((base/'roster.csv.gz').relative_to(P))]=digest((base/'roster.csv.gz').read_bytes())
  for t in r:
   k=t['KIC']
   if k not in current:continue
   assert k not in seen and t['control']=='False'
   hit=current[k]
   assert t['train']==hit['train']and t['test']==hit['test']
   assert numbers(t['train'])==numbers(hit['static_train'])|numbers(hit['skip_D'])
   assert numbers(t['test'])==numbers(hit['static_test'])|numbers(hit['skip_H'])
   assert not numbers(t['test'])&numbers(t['train'])
   seen[k]=dict(survey=tag,train=t['train'],test=t['test'],D=hit['static_train'],H=hit['static_test'],blocked=k in blocked)
 assert set(current)==set(seen)and not blocked.intersection(current)
 p=A/'kepler/training_receipts.jsonl.gz'
 input_hashes[str(p.relative_to(P))]=digest(p.read_bytes())
 with gzip.open(p,'rb')as f:
  for b in f:
   m=json.loads(b)['m'];k=str(m['kic'])
   if k not in seen:continue
   assert seen[k]['survey']=='kepler'and k not in receipts
   rec={str(t['QUARTER']):t['sha256']for t in m['records']}
   assert set(map(int,rec))<=numbers(seen[k]['train'])
   assert not set(map(int,rec))&numbers(seen[k]['test'])
   receipts[k]=dict(record_sha256=digest(b.rstrip(b'\n')),train=rec,missing=sorted(numbers(seen[k]['D'])-set(map(int,rec))))
 # Only ZIP *names* for Temper, not any entry contents at this stage.
 for p in sorted((A/'temper/discovery').glob('rows_*.zip')):
  with zipfile.ZipFile(p)as z:
   names=set(z.namelist())
   for k in seen:
    if 'temper_results/'+k+'.json.gz' in names:
     assert seen[k]['survey']=='temper'and k not in receipts
     receipts[k]=dict(archive=str(p.relative_to(A)),entry='temper_results/'+k+'.json.gz')
 assert receipts.keys()==seen.keys()
 save(D/'history.json',dict(scope='Assignments and D receipts only. No H or D arrays. No Temper entries opened.',targets=seen,directories=markers,receipt=receipts,sources=input_hashes))
 print('targets',len(seen),'guarded',len(blocked),'sets',len(markers),'Kepler receipts',sum('train'in u for u in receipts.values()),'incomplete',[k for k in receipts if receipts[k].get('missing')])
if __name__=='__main__':main()
