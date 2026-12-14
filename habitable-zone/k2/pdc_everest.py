"""A third reduction of the PDC and K2SFF comparison stars, with both signs."""
from everest_prefix import cases,fetch as e_fetch,OUT as EVERROOT
from joint import *
from depth_stress import save
from scan_pdc import measure
from astropy.io import fits
def campaign(e,c,which):
 b,u=e_fetch(e,c)
 with fits.open(io.BytesIO(b),memmap=False)as h:
  d=h[1].data
  assert h[1].header['BJDREFI']==2454833 and h[1].header['TIMESYS']=='TDB'
  t=d['TIME'].astype(float);f=d[which].astype(float)
  q=d['QUALITY'].astype(int)
  k=np.isfinite(t)&np.isfinite(f)&(f>0)&((q&1130799)==0)
  t=t[k];y=(f[k]/np.median(f[k])-1.)*1.e6
  sig=max(10.,mad(np.diff(y)[np.diff(t)<1.5*CAD])*.70710678)
  return c,t,y,sig
def check():
 rows=[];details=[]
 for entry in cases():
  e=entry['epic'];v=entry['trial'];n=entry['sign'];seed=entry['ledger']
  for col in ['FCOR','FLUX']:
   data=[campaign(e,c,col)for c in sample()[e].train]
   q,ev=measure(data,v)
   if not q:continue
   rec=dict(epic=e,sign=n,source=col,period=v['period'],radius=v['estimate_rp'],flux=v['estimate_s'],sff=seed['z0'],pdc=seed['z1'],**q)
   rows.append(rec);details.extend(dict(epic=e,sign=n,source=col,**r)for r in ev)
   if col=='FCOR':print(e,n,np.round([q[k]for k in ['z','drop','worst','chi']],2),[round(t['z'],1)for t in ev],flush=True)
 save(EVERROOT/'reduction.csv',rows);save(EVERROOT/'events.csv',details)
if __name__=='__main__':check()
