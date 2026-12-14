"""Prespecified fixed-phase C16 check of EPIC 211904757 and one 26.67 d clock."""
from discovery_211904757 import E,ROOT,DRAWS,sources,seq
from c16_score import score,control_replay
from joint import *
from depth_stress import save
TEST=ROOT/'c16'
CYCLES=(36,37,38)
def xdraw():
 x=np.loadtxt(DRAWS,delimiter=',',skiprows=1)
 assert x.shape==(1024,5) and np.all(x[:,1]>26.66)and np.all(x[:,1]<26.68)
 return x

def assess(out):
 a=out['dip'];b=out['rise']
 rows=[u for u in out['events']if u['cycle']in CYCLES and u['n']>=2 and u['support']>=.40]
 if len(rows)<2 or a['measured_depth']is None:return dict(usable=len(rows),primary=False,secondary=False,positive=False)
 d=np.array([r['depth']for r in rows]);w=np.array([r['err']**-2 for r in rows]);z=d*np.sqrt(w)
 keep=np.arange(len(z))!=z.argmax()
 drop=float(w[keep]@d[keep]/np.sqrt(w[keep].sum()))
 chi=float(w@((d-w@d/w.sum())**2)/(len(d)-1))
 ratio=float(a['measured_depth']/out['median_depth'])
 positive=a['corrected']>0. and a['corrected']>b['corrected']
 secondary=positive and a['corrected']>=2.75 and a['phase_rank']<=.025 and .25<=ratio<=1.95 and np.sum(z>.5)>=2
 primary=secondary and a['corrected']>=4.5 and a['phase_rank']<=.002 and .40<=ratio<=1.70 and np.sum(z>=1.5)>=2
 primary=primary and min(z)>-1.5 and drop>=2.5 and chi<=5.
 return dict(usable=len(rows),primary=bool(primary),secondary=bool(secondary),positive=bool(positive),drop=drop,chi=chi,ratio=ratio)
def decide(a):
 if set(a)!={'FCOR','PDC','K2SFF'}:raise ValueError('missing product')
 f,p,k=[assess(a[s])for s in ('FCOR','PDC','K2SFF')]
 if min(x['usable']for x in (f,p,k))<2:return 'inconclusive'
 ok=f['primary']and p['positive']and k['positive']and (p['secondary']or k['secondary'])
 return 'recovery'if ok else 'miss'

def test_injection():
 # Translate the full C5 train into a synthetic campaign with the median
 # ephemeris. This tests the implementation with no C16 times or flux.
 x=xdraw();e,p,d,g,h=np.median(x,axis=0);data=sources(E)
 records=[]
 for offset in (-.83,1.93,4.31):
  for sg in [0,1,-1]:
   result={}
   for label in ('FCOR','PDC','K2SFF'):
    c,t,y,sig=seq(data[label])[0];assert c==5
    ts=t+36*p+offset
    k=abs(phase(t,p,e))>.14
    f=y-sg*h*shape(phase(ts,p,e),d,g)
    result[label]=score(16,ts[k],f[k],x)
   verdict=decide(result)
   for src,a in result.items():
    records.append(dict(shift_d=offset,polarity=sg,source=src,z=a['dip']['corrected'],rank=a['dip']['phase_rank'],reverse_z=a['rise']['corrected'],usable=assess(a)['usable'],verdict=verdict))
 save(TEST/'injections.csv',records)
 return records
if __name__=='__main__':
 for b in test_injection():
  if b['source']=='FCOR':print(b)
