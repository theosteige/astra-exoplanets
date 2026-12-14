"""Descriptive discovery-only summary of complete, original signed scan outputs."""
from freeze import *
import math
def inspect():
 assert verify()
 roster={x['KIC']:x for x in read(D/'roster.csv')}
 records=[];control=[];active={}
 for p in sorted((D/'scan').glob('*.json')):
  v=load(p);r=roster[p.stem]
  assert v['arrays']==load(D/'derived'/(p.stem+'.json'))['array_sha256']
  if r['control']:
   control.append(dict(KIC=p.stem,name=r['control'],linear=v['rank_linear_dip'],smooth=v['rank_smooth_dip']))
   continue
  for group in ['linear_dip','linear_bright','smooth_dip','smooth_bright']:
   for idx,peak in enumerate(v[group]):
    out=dict(KIC=p.stem,group=group,idx=idx,**peak)
    if int(r['variability']):active.setdefault(group,out)
    else:records.append(out)
 print('science signed peaks',len(records),'positive controls',[(x['name'],x['linear'],x['smooth'])for x in control])
 for group in ['linear_dip','linear_bright','smooth_dip','smooth_bright']:
  a=sorted([x for x in records if x['group']==group],key=lambda x:-x['rank'])
  print(group,len(a),[(x['KIC'],round(x['P'],4),round(x['z'],2),round(x['omit'],2),x['events'])for x in a[:3]])
 if active:print('variable',[(g,round(x['P'],4),round(x['z'],2))for g,x in active.items()])
if __name__=='__main__':inspect()
