"""Deterministic static orbit scheduling with DR25 timing and morphology surrogates. No observations."""
from scenery import *
import numpy as np
from scipy.special import ndtr
from math import pi
from types import SimpleNamespace
FULL=rows(D/'calendar.csv')
START=np.array([float(v['start'])+.7 for v in FULL]);END=np.array([float(v['end'])-.7 for v in FULL]);SPAN=END-START
def astro(q,r,known,N=8192):
 tr=np.array(list(map(int,q.train.split())))-1;te=np.array(list(map(int,q.test.split())))-1
 assert len(set(np.r_[tr,te]))==len(tr)+len(te)==q.nq
 anchors=list(map(float,q.anchors.split()));rng=np.random.default_rng(int(q.KIC)+7200456)
 ph=rng.random(N);p=q.prv*np.exp(rng.random(N)*np.log(q.pem/q.prv))
 ecc=np.minimum(.40,abs(rng.normal(size=N))*(.055 if len(anchors)>=2 else .12))
 es=ecc*np.sin(rng.uniform(0.,2*pi,N))
 within=(p<q.dataspan*.409)&(p/q.prv>=(1.-ecc**2)**(-.375))
 band=(p>=r.HZ1)&(p<=r.HZ2)
 near=np.zeros(N,dtype=bool)
 for a in anchors:
  rat=np.maximum(p/a,a/p)
  within&=(rat>=1.22)&((rat**(2./3.)*np.where(p>a,1.-ecc,1./(1.+ecc)))>1.1)
  for j in [1.25,4./3.,1.5,2.]:near|=abs(np.log(rat/j))<.026
 mask=min(.36,sum(max(float(a['koi_duration']),1.)*2.8/(24.*float(a['koi_period']))for a in known))
 live=np.clip(.95*q.dataspan*q.dutycycle/sum(SPAN[np.r_[tr,te]]),.06,.975)*(1.-mask)
 epoch=(np.floor(END[None,:]/p[:,None]+ph[:,None])-np.floor(START[None,:]/p[:,None]+ph[:,None])).astype('i')
 sampled=rng.binomial(epoch,live);a=sampled[:,tr];b=sampled[:,te]
 n=a.sum(axis=1);nt=b.sum(axis=1);nb=(b>0).sum(axis=1)
 useful=within&(n>=4)&(nt>=3)&((a>0).sum(axis=1)>=3)&(nb>=2)
 # The timing tests also require measurements on multiple quarters.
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
 scores=dict(KIC=int(q.KIC),name=q.kepler_name,mask_fraction=mask,live=live,scheduled=float(np.mean(useful)),robust_calendar=float(np.mean(useful&band)),predicted_valid=float(np.mean(n)),predicted_test=float(np.mean(nt)))
 for radius in [1.3,1.6,2.3]:
  label=str(round(radius*10))
  z0=.72e6*(.0091577*radius/q.Rad)**2/cdpp/(r.primary_Rscale or 1.)**2
  ztest=z0*np.sqrt(nt);zd=z0*np.sqrt(n);ztot=z0*np.sqrt(n+nt)
  p0=ndtr(zd-7.3)*ndtr(ztest-4.65)
  p1=ndtr(z0*np.sqrt(np.maximum(nt-1.,0.))-2.2)**2
  optical=useful*p0*p1
  # Decisions condition on the expected signal itself rather than an independent statistical experiment.
  q1=optical*(ztot>=r.zmin);q2=optical*(ztot>=r.zstress)
  for key,trial in [('detect',optical*w),('raw',q1*w),('common',q1*w*band),('conservative',q2*w*band),('isotropic',q1*bo*band),('broad',q1*broad*band),('near',q1*w*band*near),('room',q1*band),('room_stress',q2*band)]:scores[key+label]=float(np.mean(trial))
 by=[.075,.075,.070]
 for key in ('detect','raw','common','conservative','isotropic','broad','near'):
  scores[key]=sum(occ*scores[key+label]for occ,label in zip(by,['13','16','23']))
 scores['rocky']=sum(occ*scores['common'+label]for occ,label in zip(by,['13','16']))
 scores['priority']=scores['common']+.8*scores['rocky']+.65*scores['conservative']
 return scores
def cast(w,n):
 return SimpleNamespace(**{a:(num(b)if a in n.split()else b)for a,b in w.items()})
def run():
 allstars=idx('KIC','potential.csv');koi=rows(D/'kois.csv');out=[]
 for row in rows(D/'triage.csv'):
  if row['flags']:continue
  k=row['KIC'];r=cast(row,'HZ1 HZ2 primary_Rscale zmin zstress')
  q=cast(allstars[k],'nq prv pem dataspan dutycycle Rad Mass rrmscdpp01p5 rrmscdpp03p0 rrmscdpp06p0 rrmscdpp12p0')
  metrics=astro(q,r,[v for v in koi if v['kepid']==k])
  out.append(metrics)
 out.sort(key=lambda v:-v['priority']);save(D/'power.csv',out)
 for v in out:print(v['KIC'],v['name'],*[round(v[q],5) for q in ['robust_calendar','room16','room23','common','conservative','rocky']])
 for n in (3,6,10,len(out)):
  print('first',n,' '.join(f'{k}={sum(r[k]for r in out[:n]):.6f}'for k in ['detect','raw','common','conservative','isotropic','broad','rocky']))
if __name__=='__main__':run()
