"""Supplementary disjoint-direction audit for late team reservations. No photometry."""
from design import *
def pos(row,ep):
 x,y=[float(row.get(k+'16')or row[k])for k in ['ra','dec']]
 y0=math.radians(y)
 return (math.radians(x+(ep-2016.)*float(row.get('pmra')or 0.)/(3600000.*math.cos(y0))),math.radians(y+(ep-2016.)*float(row.get('pmdec')or 0.)/3600000.))
def coords(x):
 return [pos(x,y)for y in [1998.5,2000,2008,2011.,2016.,2027.]]
def distance(a,b):
 x,y=a;u,v=b
 return 2.*math.asin(min(1.,.5*math.hypot(2.*math.sin((x-u)*.5)*math.sqrt(math.cos(v)*math.cos(y)),2.*math.sin((y-v)*.5))))*206264.806
def run():
 report={}
 for key in ['k2/tmp/triplet/guard.csv','outer/yields/stars.csv']:
  path=D.parent.parent/key
  if key.startswith('k2/'):assert digest(path)=='9a9c1d8b19e43abbdfa1b161a6906a2d34b60cef8dcc2ebc6f49253a9ff4fd92'
  names=rows(path);dates={r.get('tid',r.get('tic')):coords(r)for r in names}
  ref=dict(sha256=digest(path),n=len(names));report[key]=ref
  for filename in ['identity.csv']+(['../ffi_footprint.csv']if key.startswith('k2/')else []):
   tab=rows(D/filename)
   sky=[(coords(q),q.get('KIC')or q['tic'])for q in tab]
   summary=[]
   for title,track in dates.items():
    assert title not in {str(q.get('TIC')or q.get('tic'))for q in tab}
    near=min((distance(a,b),target) for d,target in sky for a in track for b in d)
    assert near[0]>400.
    summary.append(dict(tic=title,sep_arcsec=near[0],peer=near[1]))
   ref[filename]=dict(rows=len(tab),sha256=digest(D/filename),matches=summary)
   print(key,filename,min(v['sep_arcsec']for v in summary))
 (D/'guard_recent.json').write_text(json.dumps(report,indent=1)+'\n')
if __name__=='__main__':run()
