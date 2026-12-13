"""Additional disclosure of proximity to expanded parallel cohorts after the two previous tests."""
import csv,json,math,gzip
from pathlib import Path
from collections import defaultdict
from overlap import read,digest
def run():
 stars={r['tic']:r for r in read('target_list.csv')}
 primary={(r['tic'],int(r['sector']))for r in read('prospective/tests.csv')}
 skipped={(r['tic'],int(r['sector']))for r in read('prospective/overlap.csv')+read('prospective/other_coverage.csv')}
 groups={'primary':primary-skipped,'dense':{(r['tic'],int(r['sector']))for r in read('deeper/prospective/tests.csv')},'SPECULOOS-3':{('230741378',75)}}
 spots=defaultdict(set)
 for name,pairs in groups.items():
  for t,s in pairs:spots[t].add(s)
 bands=defaultdict(list)
 for t in spots:
  r=stars[t];d=float(r['dec']);bands[math.floor(d)].append((t,float(r['ra']),d))
 hits=[];counts={}
 for path in ['../survey/stars.csv','../survey/hybrid/stars.csv.gz','../ffi/cohort.csv']:
  p=Path(path);counts[path]=dict(sha256=digest(p),n=0)
  with (gzip.open(p,'rt')if path.endswith('gz')else p.open()) as f:
   for r in csv.DictReader(f):
    ra,de=float(r.get('ra16',r.get('ra'))),float(r.get('dec16',r.get('dec')))
    if not math.isfinite(ra+de):continue
    counts[path]['n']+=1
    pm=math.hypot(float(r.get('pmra')or 0),float(r.get('pmdec')or 0));b=105.+.027*(pm if math.isfinite(pm)else 0.)
    for band in range(math.floor(de)-1,math.floor(de)+2):
     for t,x,y in bands[band]:
      sep=3600.*math.hypot(math.remainder(x-ra,360.)*math.cos(math.radians((de+y)*.5)),y-de)
      if sep>b:continue
      sectors=set(int(v)for k in ['sectors','reserve','ffi_test','ffi_train']for v in (r.get(k)or'').split()if v.isdecimal())
      hits.append(dict(tic=t,source=path,other=r.get('tic',r.get('source_id')),sep=sep,margin=b,heldout=sorted(spots[t]),catalogued_overlap=sorted(spots[t]&sectors),ffi_train=sorted(spots[t]&set(map(int,r.get('ffi_train','').split()))),ffi_test=sorted(spots[t]&set(map(int,r.get('ffi_test','').split())))))
 ffi_sources={h['other']:h for h in hits if h['source']=='../ffi/cohort.csv'}
 footprint='../ffi/sectors.csv.gz'
 counts[footprint]=dict(sha256=digest(footprint),n=0)
 with gzip.open(footprint,'rt')as f:
  for line in f:
   if line.startswith('sec,'):continue
   counts[footprint]['n']+=1
   sid=line.rstrip().rsplit(',',1)[-1]
   if sid in ffi_sources:
    sector=int(line.split(',',1)[0]);h=ffi_sources[sid]
    if sector in h['heldout']:h['catalogued_overlap'].append(sector)
 for k,x in ffi_sources.items():x['active_train_file']=Path('../ffi/train',k+'.npz').exists()
 out=dict(post_test=True,visits={k:len(v)for k,v in groups.items()},catalogs=counts,nearby=hits)
 Path('followup_sky.json').write_text(json.dumps(out,sort_keys=True,indent=2)+'\n')
 print(out['visits'],hits)
if __name__=='__main__':run()
