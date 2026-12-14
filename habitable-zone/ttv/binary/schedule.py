"""Unspent schedules using only published metadata. No individual cadence, timestamp or new flux."""
from menu import *
import numpy as np
from scipy.special import ndtr
from math import pi
from types import SimpleNamespace
FULL=read(D/'calendar.csv')
START=np.array([float(v['start'])+.7 for v in FULL]);END=np.array([float(v['end'])-.7 for v in FULL]);SPAN=END-START
def zone(T,R,M,L=0.):
 if not T or not R or not M or R<=0 or M<=0 or not 2600<=T<=7200:return None
 y=T-5780.;L=L or R*R*(T/5772.)**4
 per=lambda coeff:365.256*(L/sum(a*y**i for i,a in enumerate(coeff)))**.75/math.sqrt(M)
 return [per([1.776,2.136e-4,2.533e-8,-1.332e-11,-3.097e-15]),per([.320,5.547e-5,1.526e-9,-2.874e-12,-5.011e-16]),T,R,M,L]
def model(q,m,known,prf,extra=None,N=8192):
 tr=np.array(list(map(int,q.train.split())))-1;te=np.array(list(map(int,q.test.split())))-1
 assert len(set(np.r_[tr,te]))==len(tr)+len(te)==q.nq
 anchors=list(map(float,m['anchors'].split()));system=anchors+list(map(float,m['prior'].split()))
 rng=np.random.default_rng(int(q.KIC)+7200456)
 ph=rng.random(N);p=q.prv*np.exp(rng.random(N)*np.log(q.pem/q.prv))
 ecc=np.minimum(.40,abs(rng.normal(size=N))*(.055 if len(anchors)>=2 else .12))
 es=ecc*np.sin(rng.uniform(0.,2*pi,N))
 within=(p<q.dataspan*.409)&(p/q.prv>=(1.-ecc**2)**(-.375))
 other=zone(q.teff,q.radius,q.mass)
 h1,h2=max(q.prv,other[0])if other else q.pem,min(q.pem,other[1])if other else q.prv
 if extra is not None:h1=max(h1,extra['h1']);h2=min(h2,extra['h2'])
 band=(p>=h1)&(p<=h2)
 near=np.zeros(N,dtype=bool)
 for a in system:
  rat=np.maximum(p/a,a/p)
  within&=(rat>=1.22)&((rat**(2./3.)*np.where(p>a,1.-ecc,1./(1.+ecc)))>1.1)
  for j in [1.25,4./3.,1.5,2.]:near|=abs(np.log(rat/j))<.026
 mask=min(.40,sum(max(num(a['koi_duration']),1.)*2.8/(24.*float(a['koi_period']))for a in known))
 if extra is not None and 'mask' in extra:
  mask=extra['mask']
  within&=(p>=extra['pmin'])&(p<=extra['pmax'])
 live=np.clip(.95*q.dataspan*q.dutycycle/sum(SPAN[np.r_[tr,te]]),.06,.975)*(1.-mask)
 epoch=(np.floor(END[None,:]/p[:,None]+ph[:,None])-np.floor(START[None,:]/p[:,None]+ph[:,None])).astype('i')
 sampled=rng.binomial(epoch,live);a=sampled[:,tr];b=sampled[:,te]
 n=a.sum(axis=1);nt=b.sum(axis=1);nb=(b>0).sum(axis=1)
 usable=within&(n>=4)&(nt>=2)&((a>0).sum(axis=1)>=3)&(nb>=2)
 robust=usable&(nt>=3)
 b0=.00465047*q.Rad/(q.Mass*(max(anchors)/365.256)**2)**(1./3.)
 bo=.00465047*q.Rad/(q.Mass*(p/365.256)**2)**(1./3.)*(1.+es)/(1.-ecc**2)
 def weight(sig):
  def F(z):return z*ndtr(z)+np.exp(-z*z/2.)/np.sqrt(2.*np.pi)
  sig=np.deg2rad(sig)
  return np.clip((F((bo+b0)/sig)-F((bo-b0)/sig))*sig/b0-1.,0.,1.)
 w=weight(1.7 if len(anchors)>1 else 5.5);broad=weight(3.2 if len(anchors)>1 else 10.)
 impact=rng.uniform(.02,.95,N)
 dur=1.815*q.Rad*(p/q.Mass)**(1./3.)*np.sqrt(1.-impact**2)*np.sqrt(1.-ecc**2)/(1.+es)
 cdpp=np.exp(np.interp(np.log(dur),np.log([1.5,3.,6.,12.]),np.log([q.rrmscdpp01p5,q.rrmscdpp03p0,q.rrmscdpp06p0,q.rrmscdpp12p0])))
 empirical=[]
 for z in prf:
  e=[num(z[key])for key in ['koi_dicco_mra_err','koi_dicco_mdec_err','koi_dicco_msky_err']]
  sn=num(z['koi_model_snr'])
  if sn>0 and min(e)>0:empirical.append(max(e)*sn)
 scale=float(np.median(empirical))if empirical else 1.e6
 sep=min(num(m['sep'],6.5)-.35,extra['sep']if extra is not None else 12.)
 need=lambda c,b:3.*c/math.sqrt(sep**2-(3*b)**2)if sep>3*b else 1.e6
 zmin=need(scale,.2);zstress=need(1.5*scale,.30)
 scores=dict(KIC=q.KIC,name=q.kepler_name,confirmed=m['confirmed'],mask_fraction=mask,live=live,h1=h1,h2=h2,sched3=float(np.mean(robust)),common3=float(np.mean(robust&band)),sched2=float(np.mean(usable&~robust)),common2=float(np.mean(usable&~robust&band)),predicted_valid=float(np.mean(n)),predicted_test=float(np.mean(nt)),sep=sep,nprf=len(empirical),scale=scale,zmin=zmin,zstress=zstress)
 for radius in [1.3,1.6,2.3]:
  label=str(round(radius*10))
  z0=.72e6*(.0091577*radius/q.Rad)**2/cdpp/(extra["dilution"]if extra is not None else 1.)
  ztest=z0*np.sqrt(nt);zd=z0*np.sqrt(n);ztot=z0*np.sqrt(n+nt)
  p0=ndtr(zd-7.3)*ndtr(ztest-4.65)
  p1=ndtr(z0*np.sqrt(np.maximum(nt-1.,0.))-2.2)**2
  triple=robust*p0*p1
  double=usable*(~robust)*(z0>=3.75)*ndtr(zd-7.8)*ndtr(ztest-5.3)*ndtr(z0-3.)**2
  optical=triple+double
  q1=optical*(ztot>=zmin);q2=optical*(ztot>=zstress)
  for key,trial in [('detect',optical*w),('raw',q1*w),('common',q1*w*band),('conservative',q2*w*band),('isotropic',q1*bo*band),('broad',q1*broad*band),('near',q1*w*band*near),('room',q1*band),('double',double*(ztot>=zmin)*w*band),('triple',triple*(ztot>=zmin)*w*band),('room_stress',q2*band)]:scores[key+label]=float(np.mean(trial))
 by=[.075,.075,.070]
 for key in ('detect','raw','common','conservative','isotropic','broad','near','double','triple'):
  scores[key]=sum(occ*scores[key+label]for occ,label in zip(by,['13','16','23']))
 scores['rocky']=sum(occ*scores['common'+label]for occ,label in zip(by,['13','16']))
 scores['priority']=scores['common']+.8*scores['rocky']+.65*scores['conservative']+.20*scores['triple']
 return scores
def cast(w):
 fields='nq prv pem dataspan dutycycle Rad Mass rrmscdpp01p5 rrmscdpp03p0 rrmscdpp06p0 rrmscdpp12p0 teff radius mass'
 return SimpleNamespace(**{a:(num(b)if a in fields.split()else b)for a,b in w.items()})
def run():
 allstars={v['KIC']:cast(v)for v in read(D/'pairs.csv')}
 koi=read(K/'koi.csv.gz');prf=read(D/'known_prf.csv');out=[]
 for row in read(D/'menu.csv'):
  if row['flags']or row['tier']!='broad':continue
  k=row['KIC'];q=allstars[k]
  out.append(model(q,row,[v for v in koi if v['kepid']==k],[v for v in prf if v['kepid']==k]))
 out.sort(key=lambda v:-v['priority']);write(D/'schedule.csv',out)
 for v in out[:20]:print(v['KIC'],v['name'],v['confirmed'],*[round(v[q],5)for q in ['common3','common2','room16','room23','common','double','rocky']])
 for n in (3,6,10,20,30,45,len(out)):
  print('first',n,' '.join(f'{k}={sum(r[k]for r in out[:n]):.5f}'for k in ['common','conservative','isotropic','broad','rocky','double','triple']))
if __name__=='__main__':run()
