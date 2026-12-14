"""Discovery-only sign controls. Selection and timing depend on published geometry alone."""
from design import *
import numpy as np
SEED=202612143
def schedule():
 allstars=[r for r in rows(D/'roster.csv') if int(r['science'])]
 assert 13<=len(allstars)<=19
 plan=[];swaps={}
 rng=np.random.default_rng(SEED)
 cal={int(v['q']):(float(v['start']),float(v['end']))for v in rows(D/'calendar.csv')}
 # Stratify by HZ inner period. Alternate signs use identical cadence noise, masks and signal locations.
 allstars.sort(key=lambda v:(float(v['pmin']),int(v['KIC'])))
 idx=np.rint(np.linspace(0,len(allstars)-1,8)).astype(int)
 for n,(i,amp)in enumerate(zip(idx,[0.,.69,.0,.93,.0,.58,.42,.0])):
  r=allstars[i];k=r['KIC']
  M,R=float(r['M']),float(r['R'])
  U=np.log([float(r['pmin']),float(r['pmax'])])
  P=float(np.exp(U[0]+rng.uniform(.10,.47)*(U[1]-U[0])))
  E=820.+P*float(rng.uniform(-.5,.5));m=np.arange(-120,121)
  b=float(rng.uniform(.18,.68));a=215.03*(M*(P/365.256)**2)**(1./3.)/R
  S=max(P*4.05,float(rng.uniform(318.,926.)));ang=float(rng.uniform(0.,2.*math.pi))
  pz=10. if n%3==1 else 13.
  rr=.025
  for j in range(6):
   d=P/math.pi*math.asin(math.sqrt(((1.+rr)**2-b*b)/(a*a-b*b)))
   A=amp*d*math.sin(ang);B=amp*d*math.cos(ang)
   t=E+P*m+A*np.sin(2.*np.pi*m*P/S)+B*np.cos(2.*np.pi*m*P/S)
   def count(side):
    return int(sum(((t>cal[q][0])&(t<cal[q][1])).sum()for q in map(int,r[side].split())))
   available=count('train');live=count('test')
   ideal=(.83*available*24.*d/3.)**.5*1.e6/float(r['rrms3'])
   rr=min(2.45/(R*109.076),math.sqrt(pz/max(ideal,1.e-9)))
  assert .0<R*109.076*rr<2.5 and amp*d<.012*P
  plan.append(dict(KIC=int(k),P=P,E=E,d=d,b=b,a=a,rr=rr,Rp=R*109.076*rr,A=A,B=B,k=int(amp>0.),j=0,inner=S if amp else 0.,sign=1,amplitude=amp,predicted=rr**2*ideal,D=available,H=live))
 remainder=[r for i,r in enumerate(allstars)if i not in idx]
 for r in remainder[:6]:
  q=list(map(int,r['train'].split()))
  swaps[r['KIC']]=sorted(map(int,rng.choice(q,size=len(q)//2,replace=False)))
 record=dict(seed=SEED,notes='No signal selection. Eight paired signed injections into identical D noise, capped at 2.45 Earth radii. Guiding z from three-hour CDPP. Include low-coverage and zero-power trials. Half of D quarters inverted on remaining controls. No empirical FAP inferred from this small calibration.',plans=plan,swaps=swaps)
 with (D/'injection_plan.json').open('x')as f:json.dump(record,f,indent=1,allow_nan=False);f.write('\n')
 for q in plan:print(q['KIC'],round(q['P'],3),round(q['Rp'],2),q['amplitude'],q['D'],q['H'],round(q['predicted'],3))
if __name__=='__main__':schedule()
