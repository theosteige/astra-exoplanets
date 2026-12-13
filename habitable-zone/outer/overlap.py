"""Conservative, access-only amendment. No test flux, score, ranking or signal revision."""
import csv, pathlib,json,hashlib,datetime,math
from pathlib import Path
def read(p):
 with open(p,newline='')as f:return list(csv.DictReader(f))
def digest(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def run():
 assert not Path('heldout').exists()
 freeze='prospective/freeze.json'
 assert digest(freeze)=='27f61aba23d42ebf2ef01f971558b73d68b6c795d3f4e8301b114ff4117e9fc1'
 split={(int(x['tic']),int(x['sector'])):x for x in read('split.csv')}
 tests={(int(x['tic']),int(x['sector']))for x in read('prospective/tests.csv')}
 pairs=[]
 for t,s in sorted(tests):
  a=split[t,s]
  for (t0,s0),b in split.items():
   if s!=s0 or t==t0 or (a['camera'],a['ccd'])!=(b['camera'],b['ccd']):continue
   dist=math.hypot(float(a['x'])-float(b['x']),float(a['y'])-float(b['y']))
   if dist<5.0 and (b['discovery']=='True' or (t0,s0)in tests):
    pairs.append(dict(tic=t,sector=s,neighbor=t0,other_role=b['role'],distance_pixels=dist))
 print(len(tests),'planned visits',pairs,flush=True)
 with open('prospective/overlap.csv','w',newline='')as f:
  w=csv.DictWriter(f,fieldnames=['tic','sector','neighbor','other_role','distance_pixels']);w.writeheader();w.writerows(pairs)
if __name__=='__main__':run()
