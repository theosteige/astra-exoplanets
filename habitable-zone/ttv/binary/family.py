"""Construct exact prospective forecasts and authorize no observations. Standard library only."""
from freeze import D,verify,load,read,digest,Counter
from pathlib import Path
from collections import defaultdict
import json,math,statistics
LOCK='095564489f9d6ee7ab8be60aa5dea7627ba0595d64173b681f1b497228f9c029'
REMOTE='3e1e67cc42a80b1d3dfe800923599523cb7c7dd5'
def phase_trials(obj):return 16384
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
 urls=read(root/'roles.csv.gz');masks=read(root/'masks.csv')
 pool=read(root/'evidence_stress.csv')
 retained=[r for r in pool if r['gate']=='True']
 assert len(pool)==18 and len(retained)==1 and retained[0]['key']=='8845205_offset_dip_8'
 codes=[r['key']for r in retained]+['8845205_control']
 output=defaultdict(list)
 for key in codes:
  k=int(key.split('_')[0]);r=roster[k];assert k==8845205
  assert r['test']=='6 9 12 15'
  pred=load(root/'clock'/(key+'.json'));assert pred['allocation']==LOCK and pred['KIC']==k
  ctrl=key.endswith('_control');label=pred['skip']or key
  assert pred['skip']==('Kepler-560 b'if ctrl else False)
  scan=load(root/f'scan/{k}.json');assert scan['allocation']==LOCK
  if ctrl:
   b=next(v for v in read(root/'kois.csv')if int(v['kepid'])==k)
   subject=dict(P=float(b['koi_period']),E=float(b['koi_time0bk']),d=float(b['koi_duration'])/24.,A=0.,B=0.,j=0,k=0,inner=0.,sign=1)
  else:subject=scan['offset_dip'][8]
  assert pred['jitter_minutes']==(2. if ctrl else 30.)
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
  assert use==[6,9,12,15]
  for direction in ([0]if ctrl else [1,-1]):
   weights=pred.copy();weights['sign']=1 if direction>=0 else -1
   output[str(k)].append(dict(KIC=k,choice=direction,sign=weights['sign'],n_science_trials=len(pool),skip=pred['skip'],label=label if direction>=0 else label+'_mirror',prediction=weights,use=use,visits=vis,minimum={'n':3,'q':2}))
 for key,group in output.items():
  qs=sorted({q for v in group for q in v['use']})
  test=[z for z in urls if z['KIC']==key and z['role']=='test'and int(z['quarter'])in qs]
  assert len(qs)==len(test)and all(not z['seen_sha']for z in test)
  for v in group:v['test']=test
 return dict(output)
if __name__=='__main__':
 a=calculate()
 for r in a['8845205']:
  print(r['label'],len(r['visits']),r['use'],'total LC bytes',sum(int(z['expected'])for z in r['test']))
  print('clock uncertainty h',*[round(z['sd_h'],3)for z in r['visits']])
