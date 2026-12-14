"""Summarize grouped discovery maxima against nominal calendar dates without test data."""
from design import *
import sys
def summary(root=D,publish=False):
 h=index('roster.csv');c=rows(D/'calendar.csv');m=rows(D/'masks.csv');out=[]
 for y in sorted((root/'scan').glob('*.json')):
  r=h[y.stem]
  if not int(r['science']):continue
  catalog=[t for t in m if t['kepid']==y.stem and t['mode']=='hard']
  for key,v in read(y).items():
   if not key.endswith(('_dip','_bright'))or not v:continue
   for j,row in enumerate(v):
    p,e,d=row['P'],row['E'],row['d'];q,sg=row['rank'],row['sign']
    vis=[]
    for i in range(math.floor((120-e)/p)-1,math.ceil((1600-e)/p)+2):
     w=2*math.pi*i*(row['k']*p/row['inner']-row['j'])if row['k']else 0.
     t=e+p*i+row['A']*math.sin(w)+row['B']*math.cos(w)
     ok=all(abs((t-float(z['epoch'])+.5*float(z['period']))%float(z['period'])-.5*float(z['period']))>float(z['halfwidth_days'])+.35*d for z in catalog)
     if ok:vis.extend(x['q']for x in c if x['q']in r['test'].split()and float(x['start'])<t<float(x['end']))
    R=109.076*float(r['R'])*float(r['Rscale'])*math.sqrt(abs(row['ppm'])*1e-6)
    dur=24.*d/(1.816*float(r['R'])*(p/float(r['M']))**(1./3.))
    Z=row['z']*math.sqrt(len(vis)/row['events'])
    out.append(dict(KIC=y.stem,sign=sg,group=key,index=j,rank=q,z=row['z'],leave=row['omit'],P=p,E=e,d=d,n=row['events'],R=R,duration_ratio=dur,clock_h=math.hypot(row['A'],row['B'])*24.,proposed=' '.join(vis),n_test=len(vis),q_test=len(set(vis)),scale_test=Z,in_all=float(r['all_lo'])<=p<=float(r['all_hi'])))
 out.sort(key=lambda t:-t['rank'])
 if publish:save(root/'calendar_screen.csv.gz',out)
 print('completed',len(set(t['KIC']for t in out)),'max rows',len(out))
 for sign in [1,-1]:
  trial=[t for t in out if t['sign']==sign and (t['n_test']>=3 or (t['n_test']==2 and t['scale_test']>=3.75*math.sqrt(2.))) and t['q_test']>=2 and t['R']<=2.65 and .35<t['duration_ratio']<=1.36 and t['leave']>=3.65 and t['scale_test']>=3.8]
  print('covered ≥6',sum(t['rank']>=6. for t in trial),'≥6.50',sum(t['rank']>=6.5 for t in trial),'≥7',sum(t['rank']>=7. for t in trial))
  seen=set()
  for t in trial:
   if t['KIC']in seen:continue
   seen.add(t['KIC'])
   print(t['KIC'],t['group'],t['index'],round(t['P'],5),*(round(t[k],2)for k in ['rank','z','R','scale_test','n_test','n','clock_h']),t['in_all'])
   if len(seen)>=5:break
if __name__=='__main__':summary(publish=sys.argv[1:]==['publish'])
