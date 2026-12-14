"""One planet per selected discovery series with paired positive and negative runs."""
from design import *
import numpy as np
def schedule():
 out=[r for r in rows(D/'roster.csv') if int(r['science'])]
 assert len(out)==29
 rng=np.random.default_rng(202612141)
 plans=[];swaps={}
 cal={int(v['q']):(float(v['start']),float(v['end']))for v in rows(D/'calendar.csv')}
 for n,(i,amp)in enumerate(zip([0,5,9,12,15,20,23,27],[0.,.79,.48,.90,.0,.74,.93,.58])):
  r=out[i];k=r['KIC']
  M,R=float(r['M']),float(r['R'])
  U=np.log([float(r['pmin']),float(r['pmax'])])
  P=float(np.exp(U[0]+rng.uniform(.19,.74)*(U[1]-U[0])))
  E=820.+P*float(rng.uniform(-.5,.5));m=np.arange(-120,121)
  b=float(rng.uniform(.18,.68));a=215.03*(M*(P/365.256)**2)**(1./3.)/R
  S=max(P*4.05,float(rng.uniform(318.,926.)));ang=float(rng.uniform(0.,2.*math.pi))
  train=list(map(int,r['train'].split()))
  pz=9.5 if n%3==1 else 13.
  rr=.025
  for j in range(4):
   d=P/math.pi*math.asin(math.sqrt(((1.+rr)**2-b*b)/(a*a-b*b)))
   A=amp*d*math.sin(ang);B=amp*d*math.cos(ang)
   t=E+P*m+A*np.sin(2.*np.pi*m*P/S)+B*np.cos(2.*np.pi*m*P/S)
   def count(qq):return int(sum(((t>cal[q][0])&(t<cal[q][1])).sum()for q in qq))
   available=count(train);live=count(map(int,r['test'].split()))
   ideal=(.83*available*24.*d/3.)**.5*1.e6/float(r['rrms3'])
   rr=math.sqrt(pz/ideal)
  assert .26<R*109.076*rr<2.5 and amp*d<.012*P and available>=7
  plans.append(dict(KIC=int(k),P=P,E=E,d=d,b=b,a=a,rr=rr,Rp=R*109.076*rr,A=A,B=B,k=int(amp>0.),j=0,inner=S if amp else 0.,sign=1,amplitude=amp,predicted=pz,D=available,H=live))
 for i in [2,7,10,14,21,25]:
  r=out[i];q=list(map(int,r['train'].split()))
  swaps[r['KIC']]=sorted(map(int,rng.choice(q,size=len(q)//2,replace=False)))
 record=dict(seed=202612141,notes='Calendar only. Approximate training significance from 3-hour CDPP. Synthetic signals are added before clipping. Identical D exposure noise for either sign on the same injected star. Half of training quarters inverted in six other stars as a calibration, not a population FAP.',plans=plans,swaps=swaps)
 (D/'injection_plan.json').write_text(json.dumps(record,indent=1,allow_nan=False)+'\n')
 for q in plans:print(q['KIC'],round(q['P'],3),round(q['Rp'],2),q['amplitude'],q['D'],q['H'],q['predicted'])
if __name__=='__main__':schedule()
