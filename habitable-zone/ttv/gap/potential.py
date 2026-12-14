"""Calendar-only sensitivity projection before any useful survey interpretation."""
from design import *
import numpy as np
def simulate(r,cal,masks):
 # Uniform in log period within the common nominal HZ. Condition on a geometric transit.
 rng=np.random.default_rng(16338+int(r['KIC']));n=24000
 lo,hi=float(r['inmax']),float(r['outmin'])
 p=np.exp(rng.uniform(math.log(lo),math.log(hi),n));phase=rng.uniform(0.,1.,n)*p+130.
 impact=rng.uniform(0.,1.,n);chord=np.sqrt(1.-impact**2)
 duty=float(r['dutycycle']);q=float(r['R']);sn=float(r['z16']);nev=float(r['nev']);p0=float(r['P'])*1.16
 depth_snr=sn/math.sqrt(nev)*np.sqrt(chord/.8)*(p/p0)**(1./6.)
 width=1.815*chord*q*(p/float(r['M']))**(1/3)/24.
 counts=[];p_keep=min(.95,max(.70,duty))
 for role in ('train','test'):
  total=np.zeros(n,int)
  for j in map(int,r[role].split()):
   a,b=cal[j];a=a+1.8*width;b=b-1.8*width
   first=phase+np.ceil((a-phase)/p)*p
   for k in range(1+int(100./lo)):
    t=first+k*p;ok=(t<=b)&(rng.random(n)<p_keep)
    for mp,me,md in masks:ok&=abs((t-me+.5*mp)%mp-.5*mp)>(md+.5*width)
    total+=ok
  counts.append(total)
 c,d=counts
 result=dict(KIC=r['KIC'],draws=n,mean_train=c.mean(),mean_test=d.mean(),covered=np.mean((c>=3)&(d>=2)),Plo=lo,Phi=hi)
 for rp in (1.,1.6,2.5):
  s=depth_snr*(rp/1.6)**2
  for noise in (1.,1.3):
   result[f'R{rp}_noise{noise}']=np.mean((c>=3)&(d>=2)&(s*np.sqrt(c)>=8.*noise)&(s*np.sqrt(d)>=4.2*noise))
 return result
if __name__=='__main__':
 cal={int(r['q']):(float(r['start']),float(r['end']))for r in rows(D/'calendar.csv')};masks=rows(D/'masks.csv')
 out=[simulate(r,cal,[(float(a['period']),float(a['epoch']),float(a['halfwidth_days']))for a in masks if a['kepid']==r['KIC']])for r in rows(D/'roster.csv')]
 save(D/'prospects.csv',out)
 print('KIC covered 1.6/2.5 base+noise')
 for r in out:print(r['KIC'],*[round(r[s],3)for s in ['covered','R1.6_noise1.0','R1.6_noise1.3','R2.5_noise1.0','R2.5_noise1.3']])
