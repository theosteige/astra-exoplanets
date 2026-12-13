"""Audit same-sky visits including previous, concurrent and disjoint cohorts before opening the new sample."""
from overlap import read,digest,Path,math,csv,json
import os,datetime
D=Path('deeper/prospective')
CONTROL={262530407:105,158588995:111,231949697:33,321669174:51}
def main():
 assert not (D/'freeze.json').exists() and not Path('deeper/heldout').exists()
 tests={(int(r['tic']),a[0])for r in read('deeper/screen.csv')if r['usable']=='True'for a in __import__('ast').literal_eval(r['tests'])}
 tests.update(CONTROL.items())
 pos={int(x['tic']):(float(x['ra']),float(x['dec']))for x in read('target_list.csv')}
 used={(int(x['tic']),int(x['sector']))for x in read('prospective/tests.csv')}|{(230741378,75)}
 split={(int(x['tic']),int(x['sector'])):x for x in read('split.csv')}
 good={(int(x['tic']),int(x['sector']))for x in read('prior_access.csv') if not x['history']}
 assert tests<=good and not(tests & used)
 bysec={};over=[];coverage={}
 records=['split.csv','target_list.csv','prior_access.csv','prospective/tests.csv','speculoos/freeze.json']
 for t,s in sorted(tests):
  bysec.setdefault(s,[]).append(t)
  g=split[t,s]
  assert g['role']=='test' and g['discovery']=='False'
  for (a,b),j in split.items():
   if b!=s or a==t or (g['camera'],g['ccd'])!=(j['camera'],j['ccd']):continue
   if (a,b)not in tests|used and j['discovery']!='True':continue
   dist=math.hypot(float(g['x'])-float(j['x']),float(g['y'])-float(j['y']))
   if dist<5.:over.append((t,s,'other_cohort',a,dist*21.))
 def compare(tag,source,a,d,sects):
  coverage[tag]=coverage.get(tag,0)+1
  for s in sects:
   for t in bysec.get(s,[]):
    ra,dec=pos[t];dist=3600.*math.hypot(math.remainder(ra-a,360.)*math.cos(math.radians(dec)),dec-d)
    if dist<105.:over.append((t,s,tag,source,round(dist,4)))
 survey='../survey/stars.csv';ffi='../ffi/cohort.csv';records+=[survey,ffi]
 for r in read(survey):
  compare('parallel',r['tic'],float(r['ra16']),float(r['dec16']),[int(x)for x in r['sectors'].split()])
 active=set(x.stem for x in Path('../ffi/train').glob('*.npz'))
 for r in read(ffi):
  if r['source_id']in active:compare('parallel_ffi',r['source_id'],float(r['ra']),float(r['dec']),range(1,56))
 for g in (Path(os.environ['P'])/'data/lc').iterdir():
  if not g.is_dir()or not g.name.isdecimal():continue
  files=[f for f in g.glob('*.json')if f.stem.isdecimal()and int(f.stem)in bysec]
  if files:
   z=json.loads(files[0].read_bytes())
   if z.get('RA_OBJ') is not None and z.get('DEC_OBJ')is not None:
    compare('previous_lc',g.name,float(z['RA_OBJ']),float(z['DEC_OBJ']),[int(f.stem)for f in files])
 report=dict(utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),visits=sorted(tests),excluded=over,position_checks=coverage,catalog_sha256={r:digest(r)for r in records})
 (D/'sky.json').write_text(json.dumps(report,sort_keys=True,indent=2)+'\n')
 print(len(tests),'visits',coverage,'excluded',over)
if __name__=='__main__':main()
