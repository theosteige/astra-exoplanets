"""Public whole-quarter calendar bounds on uncommitted metadata directions only."""
from inventory import *
from scipy.special import ndtr
from scipy.stats import binom
CAL={int(v['q']):(float(v['start']),float(v['end']))for v in read(B/'calendar.csv')}
BIN=[.7,1.,1.3,1.6,2.3,2.5];WEIGHT=[.04,.06,.05,.05,.06,0.]
def near(v,radius):
 return {q for n,x,m,st,ex in json.loads(v['neighbors'])if x<=radius for q,b in enumerate(st,1)if b=='1'}
def opportunities(v,drop):
 D=[q for q in map(int,v['train'].split())if q not in drop]
 H=[q for q in map(int,v['test'].split())if q not in drop]
 if len(D)<8 or len(H)<3:return {}
 lo,hi=map(float,[v['prv'],v['pem']]);M,R=map(float,[v['Mass'],v['Rad']])
 p=lo*(hi/lo)**((np.arange(41)+.5)/41.)
 live=np.full(len(p),True)
 for known in map(float,v['periods'].split()):live&=(abs(np.log(p/known))>=np.log(1.23))
 if not live.any():return {}
 windows=np.array([CAL[q]for q in D+H])+[.55,-.55]
 f=(np.arange(48)+.5)/48
 n=(np.floor(windows[:,1,None,None]/p[None,:,None]+f)-np.floor(windows[:,0,None,None]/p[None,:,None]+f)).astype(int)
 nd=n[:len(D)].sum(0);nh=n[len(D):].sum(0)
 ne=(n[len(D):]>0).sum(0)
 # Analytic binomial chance of >=3 visible opportunities in at least two distinct quarters.
 # Cap the effective live fraction to account for internal gaps, quality flags and short masks.
 duty=min(.87,.90*float(v['dataspan'])*float(v['dutycycle'])/max(1.,sum(CAL[q][1]-CAL[q][0] for q in map(int,(v['train']+' '+v['test']).split()))))
 if v['periods']:duty*=.92
 hit=binom.sf(2,nh,duty)
 for j in n[len(D):]:hit-=binom.sf(2,j,duty)*(1.-duty)**(nh-j)
 hit=np.clip(hit,0.,1.)*(ne>=2)*live[:,None]
 a=(M*(p/365.256)**2)**(1./3.)
 tr=.86*1.816*R*(p/M)**(1./3.)
 noise=np.exp(np.interp(np.log(tr),np.log([1.5,3.,6.,12.]),np.log([float(v['rrmscdpp'+u])for u in ['01p5','03p0','06p0','12p0']])))
 single=(.94*1.e6/(109.076*R)**2*np.sqrt(tr/(tr+.49))/noise)[:,None]
 # Approximate, no selection-function claim. Both CDPP and visits are aggregate metadata.
 pd=np.maximum(nd*duty,.1);ph=np.maximum(nh*duty,3.)
 zdp=single*np.sqrt(pd)*.73;zhp=single*np.sqrt(ph)*.77
 geo=.00465047*R/a[:,None]
 o=dict(D=len(D),H=len(H),live=duty,three=float(np.mean(hit)),goodP=float(np.mean(live)),nd=int(np.median(nd)),nh=int(np.median(nh)),geo=float(np.mean(geo)),expect=0.,earth=0.,weak=0.,drift=0.,powerP=0.)
 for rad,w in zip(BIN,WEIGHT):
  raw=single*rad**2*np.sqrt((nd+nh)*duty);zd=zdp*rad**2;zh=zhp*rad**2
  power=hit*ndtr(zd-8.)*ndtr(zh-5.)*(nd>=5)
  val=w*float(np.mean(geo*power));o['expect']+=val
  o['weak']+=w*float(np.mean(geo*power*(raw*.82<10.)))
  o['drift']+=w*float(np.mean(geo*power*(raw*.36<10.)))
  if rad<=1.6:o['earth']+=val
  if rad in (1.6,2.5):
   code=str(int(rad*10));o['power'+code]=float(np.mean(power))
   o['best'+code]=float(np.max(np.mean(power,axis=1)))
   k=int(np.argmax(np.mean(power,axis=1)));o['period'+code]=float(p[k]);o['zD'+code]=float(np.median(zd[k]));o['zH'+code]=float(np.median(zh[k]))
 return o
def run():
 pool=[];qmap=[]
 for r in read(D/'eligibility.csv.gz'):
  train=set(map(int,r['train'].split()));hold=set(map(int,r['test'].split()))
  assert not train&hold and train|hold<={q for q,b in enumerate(r['st_quarters'],1)if b=='1'}
  tags={radius:near(r,radius)for radius in (55,80,125)}
  plan=opportunities(r,set())
  if not plan:continue
  links=[]
  for radius,blocked in tags.items():
   qd=train-blocked;qh=hold-blocked
   if not blocked:o=plan
   elif len(qd)<8 or len(qh)<3:o={}
   else:o=opportunities(r,blocked)
   plan.update({f'D{radius}':len(qd),f'H{radius}':len(qh),f'power{radius}':o.get('power25',0.)})
  for n,x,m,st,ex in json.loads(r['neighbors']):
   q={i for i,u in enumerate(st,1)if u=='1'}
   if q&(train|hold):links.append(dict(primary=r['KIC'],peer=n,rho=x,kp=m,sd=x<=125.,D=' '.join(map(str,sorted(q&train))),H=' '.join(map(str,sorted(q&hold))),minsep=ex))
  qmap+=links
  pri=(plan['drift']+.16*plan['earth']+.12*plan['expect'])*(.66+.34*min(1.,float(r['nearest_other_KIC'])/100.))
  pool.append(dict(**{k:r[k]for k in ['KIC','label','survey','tier','category','alignment','nearest_other_KIC','Rad','Teff','prv','pem','kepmag','adjacent']},score=pri,**plan))
 pool.sort(key=lambda v:-v['score'])
 save('calendar.csv.gz',pool);save('intervening.csv.gz',qmap)
 print('metadata',len(pool),'overlapping keys',len(qmap))
 for group in ['late','early','warm','single','multi']:
  g=[x for x in pool if x['tier']==group and x['category']=='blank' or x['category']==group]
  print(group,len(g),*[sum(x[f'power{k}']>.08 for x in g)for k in [16,25,55,80,125]],'expected gross',round(sum(x['expect']for x in g),4),'shifted',round(sum(x['drift']for x in g),4))
 for z in [x for x in pool if x['category']!='blank']:
  print(z['KIC'],z['label'],*[round(z[k],4)for k in ['power16','power25','best25','period25','zD25','zH25','power55']])
if __name__=='__main__':run()
