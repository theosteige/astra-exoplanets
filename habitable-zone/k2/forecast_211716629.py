"""Calculate the C5+C18 conditional forecast without opening any C16 visit of this star."""
import csv,io,json,math
from pathlib import Path
import numpy as np
from acquire import A,D,LOCK,sha,write,stamp,product,sample
from joint import shape,phase,mad
from c16_score import score,control_replay
from depth_stress import save
from repeat_diagnostics import get as discovery_data,seq,clocks
from register_c16_pair import pack
from continuation_fetch import SPLIT

E=211716629;ROOT=Path('findings/secondary')/str(E);TEST=ROOT/'c16'
DRAWS=TEST/'draws.csv';CYCLES=(53,54,55,56,57)
SEAL=TEST/'seal.json';REG=TEST/'registration.json';RESULT=TEST/'result.json'

def rows():
 r,v,data=discovery_data(E)
 if r.train!=(5,18)or r.test!=(16,):raise ValueError('different split')
 z=seq(data['FCOR'])
 x,fit=clocks(E,v,z,degree=1,bound=4.,preserve=True,power=17)
 if fit['n']!=7 or x.shape!=(1024,5):raise ValueError('invalid training windows')
 if not np.all((x[:,1]>17.83)&(x[:,1]<17.85))or not np.all(np.isfinite(x)):raise ValueError('invalid draws')
 pts=[.005,.025,.16,.50,.84,.975,.995]
 predictions={str(j):np.quantile(x[:,0]+j*x[:,1],pts).tolist()for j in CYCLES}
 info=dict(epic=E,clock=v,primary='EVEREST FCOR',fit=fit,probabilities=pts,predictions=predictions,parameter_quantiles=np.quantile(x,pts,axis=0).T.tolist())
 return x,info
def write_or_verify(p,b):
 if p.exists():
  if p.read_bytes()!=b:raise ValueError('changed '+str(p))
 else:write(p,b)
def read_draws():
 x=np.loadtxt(DRAWS,delimiter=',',skiprows=1)
 assert x.shape==(1024,5)and np.isfinite(x).all()and np.all(abs(x[:,1]-17.8388)<.002)
 return x

def suppress_rotation(t,y,x):
 # Mask both predicted halves to keep the sinusoid fit external to each crossing.
 e,p,d,g,h=np.median(x,axis=0)
 mask=abs(phase(t,.5*p,e))>max(.16,3*d)
 if mask.sum()<100:raise ValueError('sparse baseline')
 arg=2*np.pi*(t-np.median(t))/8.916
 X=np.column_stack([np.ones(len(t)),(t-np.median(t))/40.]+[f(n*arg)for n in (1,2,3)for f in (np.cos,np.sin)])
 keep=mask.copy()
 for j in range(4):
  beta=np.linalg.lstsq(X[keep],y[keep],rcond=None)[0];z=y-X@beta
  keep=mask&(abs(z-np.median(z[mask]))<4.5*max(mad(z[mask]),1.))
 return z

def measures(t,y,x):
 q=score(16,t,y,x);stress=score(16,t,suppress_rotation(t,y,x),x)
 half=x.copy();half[:,0]+=.5*half[:,1]
 secondary=score(16,t,y,half)
 return dict(nominal=q,rotation=stress,secondary=secondary)
def assess(q):
 a=q['dip'];b=q['rise']
 ev=[j for j in q['events']if j['cycle']in CYCLES and j['support']>=.40 and j['n']>=2]
 if len(ev)<3 or a['measured_depth']is None:return dict(usable=len(ev),primary=False,secondary=False,positive=False)
 d=np.array([j['depth']for j in ev]);w=np.array([j['err']**-2 for j in ev]);z=d*np.sqrt(w)
 k=np.arange(len(d))!=z.argmax();drop=float((w[k]@d[k])/np.sqrt(w[k].sum()))
 chi=float(w@((d-w@d/w.sum())**2)/(len(d)-1))
 ratio=float(a['measured_depth']/q['median_depth'])
 positive=a['corrected']>0 and a['corrected']>b['corrected']
 secondary=positive and a['corrected']>=2.75 and a['phase_rank']<=.025 and .25<=ratio<=1.95 and np.sum(z>.5)>=2
 primary=secondary and a['corrected']>=4.5 and a['phase_rank']<=.002 and .4<=ratio<=1.7 and np.sum(z>=1.5)>=2 and min(z)>-1.5 and drop>=2.5 and chi<=5.
 return dict(usable=len(ev),primary=bool(primary),secondary=bool(secondary),positive=bool(positive),drop=drop,chi=chi,ratio=ratio)
def decide(data):
 if set(data)!={'FCOR','PDC','K2SFF'}:raise ValueError('incomplete set')
 f,p,k=[assess(data[s]['nominal'])for s in ('FCOR','PDC','K2SFF')]
 if min(q['usable']for q in (f,p,k))<3:return 'inconclusive'
 if not(f['primary']and p['positive']and k['positive']and(p['secondary']or k['secondary'])):return 'miss'
 r=data['FCOR']['rotation']['dip']
 if r['corrected']<3.5 or r['phase_rank']>.012:return 'rotation_sensitive'
 if any(row['secondary']['dip']['corrected']>=3.5 and row['secondary']['dip']['phase_rank']<=.01 for row in data.values()):return 'secondary_flag'
 return 'recovery'
def injecting(x):
 # Translate C5 cadences only. They do not encode a test-sector time, quality or flux.
 e,p,d,g,h=np.median(x,axis=0);r,v,datasets=discovery_data(E)
 rows=[]
 for offset in (-.83,1.93,4.31):
  for sign in (0,1,-1):
   products={}
   for name in ('FCOR','PDC','K2SFF'):
    c,t,y,m=datasets[name][0];assert c==5
    ts=t+53*p+offset;keep=abs(phase(t,p,e))>.14
    f=y-sign*h*shape(phase(ts,p,e),d,g)
    products[name]=measures(ts[keep],f[keep],x)
   outcome=decide(products)
   for label,m in products.items():
    a=m['nominal']
    rows.append(dict(shift_d=offset,polarity=sign,source=label,z=a['dip']['corrected'],rank=a['dip']['phase_rank'],reverse=a['rise']['corrected'],rotation=m['rotation']['dip']['corrected'],secondary=m['secondary']['dip']['corrected'],usable=assess(a)['usable'],outcome=outcome))
 save(TEST/'injections.csv',rows)
 return rows
def prepare():
 x,f=rows();b=io.StringIO();np.savetxt(b,x,delimiter=',',header='epoch_bkjd,period_d,duration_d,ingress_fraction,depth_ppm',comments='',fmt='%.17g')
 write_or_verify(DRAWS,b.getvalue().encode());write_or_verify(TEST/'forecast.json',pack(f))
 print('Forecast',f['fit'],{k:round(v[3],6)for k,v in f['predictions'].items()},flush=True)
 for a in injecting(x):
  if a['source']=='FCOR':print(a,flush=True)
if __name__=='__main__':prepare()
