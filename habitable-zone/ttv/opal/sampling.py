"""Paired sign injections at three radii in four log-period strata per target."""
from design import *
def unit(*args):return int(sha(repr(('Opal Q short V1',*args)).encode())[:13],16)/16**13
def plans(root=D):
 out=[]
 for v in rows(root/'roster.csv'):
  k=int(v['KIC']);R=float(v['R']);M=float(v['M']);lo=float(v['inmax']);hi=float(v['outmin'])
  for i in range(4):
   p=lo*(hi/lo)**((i+.10+.8*unit(k,i,'p'))/4.)
   e=(220. if k==10273058 else 674.)+p*(unit(k,i,'e')-.5)
   b=.06+.75*unit(k,i,'b')
   for j,rad in enumerate([1.,1.6,2.4]):
    a=(M*(p/365.256)**2)**(1/3)/(.00465047*R)
    rr=.0091577*rad/R
    duration=p/math.pi*math.asin(math.sqrt(((1.+rr)**2-b*b)/(a*a-b*b)))
    nominal=float(v['pred16_train'])*(rad/1.6)**2*(float(v['P0'])/p)**.4
    out.append(dict(KIC=k,stratum=3*i+j+1,bin=i,Rp=rad,rr=rr,P=p,E=e,b=b,a=a,d=duration,nominal=nominal))
 assert len(out)==60 and len({(u['KIC'],u['stratum'])for u in out})==60
 return out
def manifest(root=D):
 return dict(signs=[1,-1],sampling=digest(root/'sampling.py'),detector={n:digest(root/n)for n in ['discovery.py','filtering.py','detect.py','pairs.c','injections.py']},plans=plans(root))
if __name__=='__main__':save(D/'injection_plan.json',manifest())
