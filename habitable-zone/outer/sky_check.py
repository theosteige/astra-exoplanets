"""Compare proposed directions with other campaign catalogs before flux retrieval."""
from overlap import *
import os
def main():
 assert not Path('heldout').exists()
 sky={int(r['tic']):(float(r['ra']),float(r['dec']))for r in read('target_list.csv')}
 tests={(int(r['tic']),int(r['sector']))for r in read('prospective/tests.csv')}
 bysec={}
 for t,s in tests:bysec.setdefault(s,[]).append(t)
 out=[]
 def check(label,cat,ra,dec,sect):
  for s in sect:
   for t in bysec.get(s,[]):
    a,d=sky[t];sep=3600.*math.hypot((ra-a)*math.cos(math.radians(d)),dec-d)
    if sep<105.:out.append(dict(tic=t,sector=s,source=label,neighbor=cat,sep_arcsec=round(sep,2)))
 p=Path('../survey/stars.csv')
 if p.exists():
  for r in read(p):
   check('parallel',r['tic'],float(r['ra16']),float(r['dec16']),[int(x)for x in r['sectors'].split()])
 p=Path('../ffi/cohort.csv')
 if p.exists():
  active=set(x.stem for x in Path('../ffi/train').glob('*.npz'))
  for r in read(p):
   if r['source_id'] in active:check('parallel_ffi',r['source_id'],float(r['ra']),float(r['dec']),range(1,56))
 path=Path(os.environ['P'])/'data/lc'
 for g in path.iterdir():
  if not g.is_dir() or not g.name.isdecimal():continue
  files=[f for f in g.glob('*.json')if f.stem.isdecimal() and int(f.stem)in bysec]
  if not files:continue
  d=json.loads(files[0].read_bytes())
  if d.get('RA_OBJ') is not None and d.get('DEC_OBJ')is not None:
   check('previous_lc',g.name,float(d['RA_OBJ']),float(d['DEC_OBJ']),[int(f.stem)for f in files])
 print(out)
 with open('prospective/other_coverage.csv','w',newline='')as f:
  w=csv.DictWriter(f,fieldnames=['tic','sector','source','neighbor','sep_arcsec']);w.writeheader();w.writerows(out)
if __name__=='__main__':main()
