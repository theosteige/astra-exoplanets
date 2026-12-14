"""Use identical clocks for PDCSAP, SAP and two additional K2 discovery reductions."""
from nearby_compare_plan import *
from nearby_fetch import curves,sff
from acquire import A
from prep import get
from astropy.io import fits
from astropy.timeseries import LombScargle
from c5_sensitivity import event_windows,stat2
from repeat_diagnostics import margins,shift_scores,seq
from depth_stress import save
from search import phase
import io,math,numpy as np
PINS='ef28168f44b0726cbcb08d2342c2f3bd6a64a548ffc555b4e38389c6bba7e5b1'
def selection():
 b=LIST.read_bytes()
 if sha(b)!=PINS:raise ValueError('changed diagnostic list')
 z=json.loads(b)
 if z['comparison_sha256']!=sha(BASE.read_bytes())or z['selection']!=SPLIT:raise ValueError('changed discovery list')
 return z['entries']
def fetch(v):
 e,c=v['epic'],v['camp'];s=roster()[e]
 if c not in s.train or c in s.test or v not in selection():raise ValueError('reserved campaign')
 u=address(e,c,'mast');assert u==v['predicted']
 p=f'nearby_check/{e}_{c}.fits'
 b=get(p,u)
 if not b:b=get(p,u.replace('https://archive.stsci.edu/missions/k2/','https://mast.stsci.edu/api/v0.1/Download/file/?uri=mast:K2/'))
 if not b:raise RuntimeError('unavailable data')
 info=json.loads((A/(p+'.json')).read_text());assert info['sha256']==sha(b)
 with fits.open(io.BytesIO(b),memmap=False)as h:
  assert int(h[0].header['KEPLERID'])==e and int(h[0].header['CAMPAIGN'])==c
  assert h[1].header['BJDREFI']==2454833 and h[1].header['TIMESYS']=='TDB'
  d=h[1].data;t=d['TIME'].astype(float);q=d['SAP_QUALITY'].astype(int)
  series=dict(FCOR=list(curves(e)),K2SFF=list(sff(s)))
  for label,col in [('PDC','PDCSAP_FLUX'),('SAP','SAP_FLUX')]:
   f=d[col].astype(float);mask=np.isfinite(t)&np.isfinite(f)&(f>0)&((q&1130799)==0)
   series[label]=[(c,t[mask],(f[mask]/np.median(f[mask])-1)*1.e6,info)]
 return series
def parity(ev):
 a=[]
 for k in (0,1):
  use=[q for q in ev if (q['cycle']%2)==k]
  if not use:return dict(parity=None,even=None,odd=None)
  w=np.array([j['err']**(-2)for j in use]);d=np.array([j['depth']for j in use])
  a.append((w@d/w.sum(),1./w.sum()))
 return dict(parity=(a[0][0]-a[1][0])/math.sqrt(a[0][1]+a[1][1]),even=a[0][0],odd=a[1][0])
def run():
 rows=[];events=[];motions=[];receipts=[];freqs=[]
 for entry in selection():
  e,c=entry['epic'],entry['camp'];v=dict(entry)
  sets=fetch(entry)
  for name,curves0 in sets.items():
   data=seq(curves0)
   if not data:continue
   _,t,y,sig=data[0]
   if len(t)<200:continue
   meta=curves0[0][3];key=dict(epic=e,campaign=c,source=name,sign=v['sign'])
   receipts.append(dict(**key,sha256=meta['sha256'],url=meta['url'],size=meta['size']))
   n=int(math.floor((t[-1]-v['first']+.5*v['duration'])/v['period']))
   v['last']=v['first']+n*v['period']
   b=shift_scores([(c,t,v['sign']*y,sig)],v);motions.append(dict(**key,**b))
   k=(abs(phase(t,v['period'],v['first']))>v['duration'])&(abs(y-np.median(y))<8.*np.std(y))
   ls=LombScargle(t[k],y[k]);f,p=ls.autopower(minimum_frequency=.03,maximum_frequency=8.,samples_per_peak=8)
   i=np.argmax(p);freqs.append(dict(**key,peak=1/f[i],power=p[i],at_orbit=ls.power(1./v['period']),at_twice=ls.power(2./v['period'])))
   for order,bound,preserve,sec in [(1,4.,True,False),(1,4.,False,False),(2,2.85,True,False),(2,5.,True,False),(1,4.,True,True)]:
    test=dict(v,first=v['first']+sec*v['period']*.5)
    w=event_windows(data,test,order,bound,preserve=preserve);q,ev=stat2(w,test)
    if not q:continue
    z=dict(**key,degree=order,bound=bound,preserve=preserve,secondary=sec)
    for l in w:
     l.ky=l.ky*v['sign']
    rows.append(dict(**z,**q,**margins(w,v),**parity(ev)))
    assert all(a['campaign']==c for a in ev)
    events.extend({**z,**k}for k in ev)
    if order==1 and preserve and not sec:print(e,c,name,'sign',v['sign'],round(q['z'],2),round(q['drop'],2),round(b['calibrated'],2),flush=True)
 for k,z in [('measurements',rows),('events',events),('receipts',receipts),('phase',motions),('rotation',freqs)]:save(ROOT/(k+'.csv'),z)
if __name__=='__main__':run()
