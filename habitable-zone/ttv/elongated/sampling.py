"""Inject in a sample of calendars amenable to 2+2 or 3+2 recovery, before transit filtering."""
from design import *
def unit(*args):return int(sha(repr(('Kepler limited calendar v1',*args)).encode())[:13],16)/16**13
def plans():
 dates={int(t['q']):(float(t['start']),float(t['end']))for t in rows(D/'calendar.csv')}
 stars=sorted((v for v in rows(D/'roster.csv')if int(v['nknown'])==0 and int(v['science'])),key=lambda v:float(v['pred16_train']))
 def trial(v,bucket,rad):
  k=int(v['KIC']);R=float(v['R']);M=float(v['M']);lo=max(float(v['P']),float(v['pmin']));hi=min(1.92*lo,float(v['pmax']),float(v['End']))
  if lo>=hi:return
  def qs_count(label):
   return sum(max(0,math.floor((dates[q][1]-.65-e)/p)+1-math.ceil((dates[q][0]+.65-e)/p))for q in map(int,v[label].split()))
  for itr in range(2500):
   p=lo*(hi/lo)**unit(k,'p',itr);e=800.+p*(unit(k,'e',itr)-.5)
   train=qs_count('train');test=qs_count('test')
   if test>=2 and ((train==2 if bucket%2==0 else train>=3)or (itr>1100 and train>=2)):break
  else:return
  b=.08+.73*unit(k,'impact');a=(M*(p/365.256)**2)**(1/3)/(.00465047*R)
  rr=.0091577*rad/R
  width=float(p/math.pi*math.asin(math.sqrt(((1.+rr)**2-b*b)/(a*a-b*b))))
  nominal=float(v['pred16_train'])*(rad/1.6)**2*((1.16*float(v['P']))/p)**.4
  return dict(KIC=k,stratum=bucket,Rp=rad,rr=rr,P=p,E=e,b=b,a=a,d=width,nominal=nominal,training=train,verification=test,tries=itr+1)
 out=[];used=set()
 for block in range(6):
  for j,rad in enumerate([1.,1.6,2.4]):
   n=int((block*3+(j+block)%3+.5)*len(stars)/18.)
   for idx in sorted(range(len(stars)),key=lambda i:abs(n-i)):
    v=stars[idx]
    if v['KIC']in used:continue
    answer=trial(v,block,rad)
    if answer:
     out.append(answer);used.add(v['KIC']);break
 assert len(out)==len(used)==18
 return out
if __name__=='__main__':
 v=plans()
 (D/'injection_plan.json').write_text(json.dumps(dict(signs=[1,-1],sampling=digest(D/'sampling.py'),detector={n:digest(D/n)for n in ['discovery.py','filtering.py','detect.py','pairs.c','injections.py']},plans=v),indent=1)+'\n')
 print('injection pairs',len(v),'two discovery events',sum(q['training']==2 for q in v))
