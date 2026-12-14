"""Classify missing products and nonphysical EVEREST series in the discovery subset."""
from everest_fetch import *
import sys

def check_failed(e,c):
 assert c in roster()[e].train
 u=url(e,c)
 with session().get(u,headers={'Range':'bytes=0-699999','Accept-Encoding':'identity'},stream=True,timeout=(12,45))as r:
  if r.status_code==404:return dict(epic=e,camp=c,sha256='',bytes=0,n=0,status='HTTP_404',url=u)
  r.raise_for_status()
  if r.status_code==206:assert r.headers['Content-Range'].startswith('bytes 0-')
  b=prefix(r.raw.read(700000))
 with fits.open(io.BytesIO(b),memmap=False)as h:
  assert h[0].header['KEPLERID']==e and h[0].header['CAMPAIGN']==c
  assert h[1].header['BJDREFI']==2454833 and h[1].header['TIMESYS']=='TDB'
  a=h[1].data;t=a['TIME'];f=a['FCOR'];ok=np.isfinite(t)&np.isfinite(f)&(f>0.)
 if ok.sum()<=250:reason='insufficient_positive_flux'
 elif np.any(np.diff(t[ok])<=0):reason='nonmonotone_time'
 else:raise RuntimeError('Unclassified source '+str((e,c)))
 return dict(epic=e,camp=c,sha256=sha(b),bytes=len(b),n=int(ok.sum()),status=reason,url=u)
def check():
 out=[];failed=set()
 for row in roster().values():
  for c in row.train:
   e=row.epic
   f=A/'everest_light'/f'{e}_{c}.npz'
   try:
    _,m=source(e,c)
    out.append(dict(epic=e,camp=c,sha256=m['sha256'],bytes=m['size'],n=m['n'],status='available',url=m['url']))
   except (requests.HTTPError,AssertionError):
    if f.exists():raise
    a=check_failed(e,c);failed.add(e);out.append(a)
    print('Excluded',a,flush=True)
 w=io.StringIO();wr=csv.DictWriter(w,list(out[0]),lineterminator='\n')
 wr.writeheader();wr.writerows(out);p=OUT/'receipts.csv';b=w.getvalue().encode()
 if p.exists():assert p.read_bytes()==b
 else:write(p,b)
 print(sha(b),len(out),'visits',len(roster())-len(failed),'complete stars',flush=True)
if __name__=='__main__':check()
