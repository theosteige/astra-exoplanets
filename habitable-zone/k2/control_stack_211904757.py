"""Stack detector-star responses, including measurements of both signs."""
from detector_211904757 import *
from collections import defaultdict
def stack():
 rows=list(csv.DictReader((DEST/'detector_per_event.csv').open()))
 geo=list(csv.DictReader((DEST/'members.csv').open()))
 series=defaultdict(list);stats=[];pool=defaultdict(list)
 for row in rows:
  e,src,c,j=int(row['epic']),row['source'],int(row['campaign']),int(row['cycle'])
  z=dict(depth=float(row['depth']),err=float(row['err']))
  series[e,src].append(dict(**z,c=c,j=j))
  pool[src,c,j].append(z)
 for (e,src),records in sorted(series.items()):
  q=next(a for a in geo if int(a['epic'])==e)
  z=weighted(records);bright=weighted([dict(depth=-a['depth'],err=a['err'])for a in records])
  stats.append(dict(epic=e,source=src,kepmag=float(q['kepmag']),offset_arcsec=3600*float(q['sep_deg']),campaigns=' '.join(map(str,sorted({r['c']for r in records}))),**z,bright_drop=bright['drop']))
 save(DEST/'field_clock.csv',stats)
 events=[]
 for (src,c,j),rec in sorted(pool.items()):
  q=weighted(rec);v=np.array([a['depth']/a['err']for a in rec])
  events.append(dict(camp=c,cycle=j,source=src,n_stars=len(rec),median_score=np.median(v),mad_score=mad(v),positive=int(sum(v>0)),over3=int(sum(v>=3.)),under3=int(sum(v<=-3.)),**q))
 save(DEST/'field_events.csv',events)
 for src in ['PDC','SAP']:
  sel=[x for x in stats if x['source']==src]
  for sign in [1,-1]:
   v=max(sel,key=lambda r:r['z']*sign)
   print(src,len(sel),v['epic'],round(v['z'],3),round(v['chi'],2),v['campaigns'],round(v['offset_arcsec'],1),flush=True)
if __name__=='__main__':stack()
