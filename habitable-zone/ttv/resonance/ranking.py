"""Inspect signed outputs and projected calendar opportunities. No observation retrieval."""
from engine import *
from design import *
from collections import Counter
import sys
def synopsis(root=D):
 host=index('roster.csv');cal=rows(D/'calendar.csv');masks=rows(D/'masks.csv')
 full=[];cs=[]
 for p in sorted((root/'scan').glob('*.json')):
  s=read(p);k=p.stem;r=host[k]
  if r['control']:continue
  qs=set(r['test'].split())
  controls=[(float(x['period']),float(x['epoch']),float(x['halfwidth_days']))for x in masks if x['kepid']==k]
  for gr in ['linear_dip','linear_bright','offset_dip','offset_bright']:
   for i,z in enumerate(s[gr]):
    if z['rank']<5.0:break
    ctrs=centers(z);hits=[]
    for t in ctrs:
     if any(abs((t-v+.5*u)%u-.5*u)<a+.4*z['d']for u,v,a in controls):continue
     for q in cal:
      if q['q']in qs and float(q['start'])<t<float(q['end']):hits.append(int(q['q']))
    r1=float(r['R']);sn=z['z']*math.sqrt(len(hits)/z['events']);drel=z['d']*24/(1.816*r1*(z['P']/float(r['M']))**(1/3));rad=109.076*r1*math.sqrt(abs(z['ppm'])*1e-6)
    full.append(dict(k=k,code=gr,i=i,s=z['sign'],R=rad,depth=z['ppm'],D=drel,span=z['events'],score=z['rank'],Z=z['z'],omit=z['omit'],ratio=z['P']/float(r['last']),P=z['P'],d=24*z['d'],test=sn,nq=len(set(hits)),n=len(hits)))
  cs.append(k)
 print('complete',len(cs),'of 80',Counter(t['code']for t in full if t['Z']>=6.7))
 sel=[t for t in full if t['nq']>=2 and t['omit']>=3.6 and t['test']>3.5 and .36<t['D']<1.4 and t['R']<=2.65]
 for s in [1,-1]:
  seen=set()
  for t in sorted([v for v in sel if v['s']==s],key=lambda v:-v['score']):
   if t['k']in seen:continue
   print(' '.join(str(round(t[a],5 if a=='P'else 2))if isinstance(t[a],float)else str(t[a])for a in ['k','code','i','P','R','D','score','omit','test','nq','span','ratio']))
   seen.add(t['k'])
   if len(seen)>=6:break
 return full
if __name__=='__main__':synopsis(Path(sys.argv[1])if len(sys.argv)>1 else D)
