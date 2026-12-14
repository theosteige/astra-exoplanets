"""Retrieve TIC catalog rows by the disjoint late-K EPIC crossmatch. No photometry."""
from burst import send,COLUMNS,URL
from acquire import *
from pathlib import Path
from latek_candidates import BASE,pin
def collect():
 seq=list(csv.DictReader((BASE/'potential.csv').open()))
 ids=[int(r['tid'])for r in seq]
 ledger=[];rows={}
 for i in range(0,len(ids),875):
  part=ids[i:i+875];f=A/f'latek/tic{i:05d}.gz';index=f.with_suffix('.json')
  h=sha(','.join(map(str,part)).encode())
  if f.is_file()and index.is_file():
   b=gzip.decompress(f.read_bytes());q=json.loads(index.read_bytes())
   assert q['input']==h and q['sha256']==sha(b)
  else:
   b=send(part);q=dict(input=h,service='Mast.Catalogs.Filtered.Tic.Rows',url=URL[:-1],columns=COLUMNS,sha256=sha(b),size=len(b),n=len(part))
   write(f,gzip.compress(b,mtime=0));write(index,(json.dumps(q,indent=2)+'\n').encode())
  ledger.append(q);x=json.loads(b);assert x['status']=='COMPLETE'
  for a in x['data']:
   assert int(a['ID'])in part and int(a['ID'])not in rows
   rows[int(a['ID'])]=a
  print(i,len(part),len(x['data']),flush=True)
 def render():
  z=io.StringIO();writer=csv.DictWriter(z,['epic']+COLUMNS.split(','),extrasaction='ignore',lineterminator='\n');writer.writeheader()
  for r in seq:
   if int(r['tid'])in rows:writer.writerow(dict(epic=r['epic'],**rows[int(r['tid'])]))
  return z.getvalue().encode()
 pin(BASE/'tic.csv',render())
 pin(BASE/'tic_sources.json',(json.dumps(ledger,indent=2,sort_keys=True)+'\n').encode())
 print('TIC',len(rows),'of',len(ids),flush=True)
if __name__=='__main__':collect()
