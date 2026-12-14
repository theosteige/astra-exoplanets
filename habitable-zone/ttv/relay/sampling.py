"""Geometric injection schedule on discovery clocks only. Apply each radius at the same phase and inclination."""
from engine import *
import csv,json
def read(n):return list(csv.DictReader((ROOT/n).open()))
def plans():
 c={int(z['q']):(float(z['start']),float(z['end']))for z in read('calendar.csv')}
 masks=read('masks.csv');u=[r for r in read('roster.csv')if int(r['science'])];rng=np.random.default_rng(760704201)
 slots=[]
 for r in u:
  k=r['KIC'];m=[(float(t['period']),float(t['epoch']),float(t['halfwidth_days'])) for t in masks if t['kepid']==k and t['mode']=='hard']
  l,h=[float(r[v])for v in ['pmin','pmax']]
  train=list(map(int,r['train'].split()));test=list(map(int,r['test'].split()))
  R=float(r['R']);M=float(r['M']);rd=float(r['Rscale'])
  offset=bool(int(r['near']))
  valid=[x for x in intervals(r,l,h)if bool(x[1])==offset and x[3]<168.]
  assert valid
  for tries in range(4000):
   j,num,pin,low,high,_=valid[rng.integers(len(valid))]
   p=math.exp(rng.uniform(math.log(low),math.log(min(168.,high))))
   if offset and abs(p*num/pin-j)*1400./p<.58:continue
   a=215.032*(M*(p/365.256)**2)**(1/3)/R;b=rng.uniform(.07,.81);ep=843.+rng.uniform(-.5,.5)*p
   def dur(rr):return p/math.pi*math.asin(math.sqrt(((1.+rr)**2-b*b)/(a*a-b*b)))
   d=dur(2.3/109.076/R)
   amp=d*rng.uniform(.38,.87)if offset else 0.;th=rng.uniform(-math.pi,math.pi)
   pars=dict(KIC=k,P=p,E=ep,b=b,a=a,j=j,k=num,inner=pin,A=amp*math.sin(th),B=amp*math.cos(th),Rscale=rd)
   hand=centers(pars)
   clean=np.ones(len(hand),bool)
   for u0,v,t in m:clean&=abs((hand-v+.5*u0)%u0-.5*u0)>t+.5*d
   def covered(qs):
    sel=[q for q in qs for t in hand[clean]if c[q][0]+d<t<c[q][1]-d]
    return len(sel),len(set(sel))
   nt,nq=covered(train);nv,vq=covered(test)
   if nt>=(6 if offset else 4)and nq>=3 and nv>=2 and vq>=2:
    for rp in [1.30,1.60,2.30]:
     rr=rp/109.076/R
     slots.append(dict(pars,training=nt,verification=nv,rr=rr,d=dur(rr),Rp=rp))
    break
  else:raise ValueError(k)
 assert len(set(r['KIC']for r in slots))==6 and len(slots)==18
 return slots
if __name__=='__main__':
 obj=dict(signs=[1,-1],plans=plans())
 (ROOT/'injection_plan.json').write_text(json.dumps(obj,indent=1)+'\n')
 for plan in obj['plans'][::3]:print(plan['KIC'],plan['j'],plan['k'],round(plan['P'],4),plan['training'],plan['verification'])
