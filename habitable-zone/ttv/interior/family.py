"""Construct exact prospective forecasts and authorize no observations. Standard library only."""
from freeze import D,verify,load,read,digest,Counter
from pathlib import Path
from collections import defaultdict
import json,math,statistics
LOCK='7c60f45f0d62ed39b4aeb287d519f5e515ca8f01ee9cb552bed691388c5eb834'
REMOTE='ad60013d307090e9d769be155ad2ddafdc00ed68'
def phase_trials(obj):
 p=obj['prediction']['nominal'][0]
 return 65536 if p>=185 else 32768 if p>=95 else 16384
def center(pred,n,sample=None):
 if sample is not None:p,e,d,A,B=sample[:5]
 else:p,e,d=pred['nominal'];A,B=pred['offsets']
 j,k,pin=pred['resonance']
 if sample is not None and len(sample)==6:pin=sample[5]
 t=e+p*n
 if k:
  phase=2.*math.pi*n*(p*k/pin-j);t+=A*math.sin(phase)+B*math.cos(phase)
 return t
def calculate(root=D):
 assert verify(root)==LOCK
 roster={int(r['KIC']):r for r in read(root/'roster.csv')}
 cal={int(r['q']):[float(r['start']),float(r['end'])]for r in read(root/'calendar.csv')}
 urls=read(root/'roles.csv.gz');masks=read(root/'masks.csv');model=load(root/'model.json')
 retained=[r for r in read(root/'evidence_stress.csv')if r['gate']=='True'and float(r['score'])>=6.30]
 assert len(retained)>=1
 codes=[v['key']for v in retained]+[str(r['kepid'])+'_control'for r in read(root/'controls.csv')]
 output=defaultdict(list)
 for key in codes:
  k=int(key.split('_')[0]);r=roster[k]
  pred=load(root/'clock'/(key+'.json'));assert pred['allocation']==LOCK and pred['KIC']==k
  label=pred['skip']or key
  ctrl=key.endswith('_control');assert bool(pred['skip'])==ctrl and (not ctrl or pred['skip']==r['control'])
  scan=load(root/f'scan/{k}.json')
  assert scan['allocation']==LOCK
  subject=scan['linear_dip'][0]if ctrl else scan[key.split('_',1)[1].rsplit('_',1)[0]][int(key.split('_')[-1])]
  assert [subject[a]for a in ['P','E','d']]==pred['nominal']and [subject[a]for a in ['A','B']]==pred['offsets']
  assert [subject[a]for a in ['j','k','inner']]==pred['resonance']and pred['sign']==subject['sign']
  mask=[(float(r0['period']),float(r0['epoch']),float(r0['halfwidth_days']))for r0 in masks if int(r0['kepid'])==k and r0['label']!=pred['skip']]
  p,e,d=pred['nominal'];vis=[]
  for q in map(int,r['test'].split()):
   a,b=cal[q]
   for n in range(math.floor((a-e)/p)-2,math.ceil((b-e)/p)+3):
    t=center(pred,n);delta=min([abs((t-v+.5*u)%u-.5*u)-b0 for u,v,b0 in mask]+[1e8])
    if a<t<b and delta>.35*d:
     ticks=sorted(center(pred,n,g)for g in pred['sample'])
     vis.append(dict(q=q,n=n,t=t,t025=ticks[9],t50=ticks[192],t975=ticks[375],sd_h=24.*statistics.pstdev(ticks),edge_h=24.*min(t-a,b-t),mask_h=24.*delta))
  use=sorted(set(v['q']for v in vis))
  assert len(use)>=2 and (ctrl or len(vis)>=3),(key,use)
  sign=pred['sign'];ix=0 if ctrl else sign*(1+codes.index(key))
  mp,me,md,h=pred['mean'][:4]
  models={name:dict(HZ=u[0]<=mp<=u[1],Rp=109.076*u[3]*math.sqrt(max(0.,h*1e-6)),duration_ratio=24.*md/(1.816*u[3]*(mp/u[4])**(1./3.)))for name,u in model[str(k)].items()}
  output[str(k)].append(dict(KIC=k,choice=ix,sign=sign,n_science_trials=len(retained),skip=pred['skip'],label=label,prediction=pred,use=use,visits=vis,minimum={'n':2,'q':2},models=models))
 for key,group in output.items():
  qs=sorted({q for v in group for q in v['use']})
  test=[z for z in urls if z['KIC']==key and z['role']=='test'and int(z['quarter'])in qs]
  assert len(qs)==len(test)and all(not z['seen_sha']for z in test)
  for v in group:v['test']=test
 return dict(output)
def summary(root=D):
 g=calculate(root)
 for item in g.values():
  for r in item:
   p=r['prediction']; print(r['KIC'],r['choice'],r['use'],len(r['visits']),round(p['mean'][0],5),'sd_h',round(max(t['sd_h']for t in r['visits']),2),'edge',round(min(t['edge_h']for t in r['visits']),2),*[round(x['Rp'],2)for x in r['models'].values()])
 print('rows',sum(len(c)for c in g.values()),'targets',len(g),'files',sum(len(c[0]['test'])for c in g.values()),'bytes',sum(int(y['expected'])for c in g.values()for y in c[0]['test']))
 print('allow',repr({int(k):([v['choice']for v in u],sorted(int(z['quarter'])for z in u[0]['test']))for k,u in g.items()}))
if __name__=='__main__':summary()
