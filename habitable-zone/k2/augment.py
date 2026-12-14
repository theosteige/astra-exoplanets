"""Fetch only missing TIC metadata in shorter batches, with independent IDs checked."""
from tic import *
def restore():
 tab=sample();ids=list(dict.fromkeys(int(x.tid)for x in tab.values()if x.tid))
 d={};s=[]
 def read(p):
  b=p.read_bytes();q=json.loads(p.with_suffix(p.suffix+'.json').read_text())
  if q['sha256']!=sha(b):raise ValueError(p)
  z=json.loads(b)
  assert z['status']=='COMPLETE'
  s.append(q)
  for a in z['data']:
   assert int(a['ID'])in ix
   d[int(a['ID'])]=a
 ix=set(ids)
 for p in sorted((A/'tic').glob('*.raw')):read(p)
 todo=[i for i in ids if i not in d]
 print(len(d),'present',len(todo),'missing',flush=True)
 for i in range(0,len(todo),72):
  part=todo[i:i+72];p=f'tic/s_{sha(str(part).encode())[:14]}.raw'
  b=get(p,qry(part,COLUMNS))
  if b:read(A/p)
  time.sleep(.7)
 f=Path('tmp/stellar.csv')
 with f.open('w')as out:
  wr=csv.DictWriter(out,fieldnames=['epic']+COLUMNS.split(','),lineterminator='\n',extrasaction='ignore')
  wr.writeheader()
  for r in tab.values():
   if r.tid and int(r.tid)in d:wr.writerow(dict(epic=r.epic,**d[int(r.tid)]))
 Path('tmp/tic_sources.json').write_text(json.dumps(s,indent=2)+'\n')
 print('unique',len(d),'of',len(ids))
if __name__=='__main__':restore()
