"""Conservative proximity audit across all frozen K2 discovery and test assignments."""
from acquire import D,sha,sample,write,io,csv,Path
from acquire_ext import ext_sample
from collections import defaultdict,Counter
import math

def plan(stage,r):
 c=set(r.train);h=set()
 if stage=='primary':h=set(r.test)
 elif r.kind=='paired11':h={111}
 elif r.kind=='blocked':h=c.copy()
 return c,h

def audit(limit=60.):
 by_cell=defaultdict(list);rows=[];ids=set();tics=Counter()
 for stage in ['primary','external','blocked']:
  stars=sample()if stage=='primary'else ext_sample(stage)
  for r in stars.values():
   assert r.epic not in ids;ids.add(r.epic)
   if r.tid:tics[str(r.tid)]+=1
   x,y=float(r.ra),float(r.dec);cell=(int(x*30),int((y+90)*30))
   c,h=plan(stage,r)
   for j in range(cell[0]-1,cell[0]+2):
    for k in range(cell[1]-1,cell[1]+2):
     for prior,q in by_cell[(j,k)]:
      dx=(float(q.ra)-x)*math.cos(math.radians(y));dy=float(q.dec)-y
      sep=math.hypot(dx,dy)*3600.
      if sep>limit:continue
      d,i=plan(prior,q)
      retrain=sorted(h&d);rev=sorted(i&c)
      rows.append(dict(first_epic=q.epic,first_stage=prior,second_epic=r.epic,second_stage=stage,sep_arcsec=round(sep,3),
         same_tic=bool(r.tid and str(r.tid)==str(q.tid)),same_2mass=bool(r.tm_name and r.tm_name==q.tm_name),
         same_gaia=bool(r.Gaia and r.Gaia==q.Gaia),discovery_shared=' '.join(map(str,sorted(c&d))),
         first_reserved_second_training=' '.join(map(str,rev)),second_reserved_first_training=' '.join(map(str,retrain))))
   by_cell[cell].append((stage,r))
 rows.sort(key=lambda v:(v['sep_arcsec'],v['first_epic']))
 f=io.StringIO();w=csv.DictWriter(f,list(rows[0]),lineterminator='\n');w.writeheader();w.writerows(rows)
 a=f.getvalue().encode();p=Path('findings/pairs.csv')
 if p.exists():assert a==p.read_bytes()
 else:write(p,a)
 print('catalog IDs',len(ids),len(tics),'repeated TIC',sum(n>1 for n in tics.values()),'pairs',len(rows),'digest',sha(a))
 for cutoff in [6.,12.,24.,40.,60.]:
  close=[r for r in rows if r['sep_arcsec']<=cutoff]
  overlap=[r for r in close if r['first_reserved_second_training']or r['second_reserved_first_training']]
  print('radius',cutoff,'pairs',len(close),'potential crossover',len(overlap))
if __name__=='__main__':audit()
