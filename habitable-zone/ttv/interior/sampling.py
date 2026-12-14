"""Injection schedule is purely geometric. Registered before loading numeric series."""
from engine import *
import csv,json,hashlib
def read(n):return list(csv.DictReader((ROOT/n).open()))
def plans():
 ck=read('calendar.csv');c={int(z['q']):(float(z['start']),float(z['end']))for z in ck}
 masks=read('masks.csv');u=[r for r in read('roster.csv')if int(r['science'])];rng=np.random.default_rng(782323743)
 slots=[]
 for offset in [True,False]:
  eligible=[r for r in u if not any(z['KIC']==r['KIC']for z in slots)];rng.shuffle(eligible);cnt=0
  for r in eligible:
   if cnt>=6:break
   k=r['KIC'];m=[(float(t['period']),float(t['epoch']),float(t['halfwidth_days'])) for t in masks if t['kepid']==k]
   l,h=[float(r[v])for v in ['pmin','pmax']]
   train=list(map(int,r['train'].split()));test=list(map(int,r['test'].split()))
   R=float(r['R']);M=float(r['M']);rp=[1.30,1.60,2.30][cnt%3];rr=rp/109.076/R
   intervals1=[x for x in intervals(r,l,h)if bool(x[1])==offset and x[0]==0 and x[3]<168.]
   if not intervals1:continue
   for tries in range(500):
    j,num,pin,low,high,_=intervals1[rng.integers(len(intervals1))]
    p=math.exp(rng.uniform(math.log(low),math.log(min(168.,high))))
    if offset:pin=math.exp(rng.uniform(math.log(560.),math.log(1980.)))
    a=215.032*(M*(p/365.256)**2)**(1/3)/R;b=rng.uniform(.07,.81);ep=843.+rng.uniform(-.5,.5)*p
    d=p/math.pi*math.asin(math.sqrt(((1.+rr)**2-b*b)/(a*a-b*b)))
    amp=d*rng.uniform(.38,.87)if offset else 0.;th=rng.uniform(-math.pi,math.pi)
    model=dict(KIC=k,P=p,E=ep,d=d,b=b,a=a,Rp=rp,rr=rr,j=j,k=num,inner=pin,A=amp*math.sin(th),B=amp*math.cos(th))
    hand=centers(model)
    clean=np.ones(len(hand),bool)
    for u0,v,t in m:clean&=abs((hand-v+.5*u0)%u0-.5*u0)>t+.5*d
    def covered(qs):
     sel=[q for q in qs for t in hand[clean]if c[q][0]+d<t<c[q][1]-d]
     return len(sel),len(set(sel))
    nt,nq=covered(train);nv,vq=covered(test)
    if nt>=(6 if offset else 4)and nq>=3 and nv>=3 and vq>=2:
     model.update(training=nt,verification=nv);slots.append(model);cnt+=1;break
  assert cnt==6,(cnt,offset)
 assert len(set(r['KIC']for r in slots))==len(slots)==12
 return slots
if __name__=='__main__':
 obj=dict(signs=[1,-1],plans=plans())
 (ROOT/'injection_plan.json').write_text(json.dumps(obj,indent=1)+'\n')
 for plan in obj['plans']:print(plan['KIC'],plan['Rp'],plan['j'],plan['k'],round(plan['P'],4),plan['training'],plan['verification'])
