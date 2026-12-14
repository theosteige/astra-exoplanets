"""Static rejection filter. Never infer actual rectangular clearance from plate corners."""
from freeze_headers import *
import math
WAVE='10118339 4735754 5597604 7917325 6104110'.split()
def sky(a,b,year):
 def pos(v):
  dec=float(v['dec']);mult=(year-float(v['ref_epoch']))/1000.
  return float(v['ra'])+mult*float(v['pmra']or 0.)/3600./math.cos(math.radians(dec)),dec+mult*float(v['pmdec']or 0.)/3600.
 ax,ay=pos(a);bx,by=pos(b)
 return (bx-ax)*3600*math.cos(math.radians((ay+by)*.5)),(by-ay)*3600
from placement import project
import numpy as np
def evaluate(root=D):
 with zipfile.ZipFile(root/'catalogs.zip')as z:table0=np.loadtxt(io.BytesIO(z.read('static/corners.txt')),skiprows=4)
 kic=keyed(root/'screen.csv')
 sr=load(root/'cones3.json')
 field0=rows(root/'field.csv');adj=gzrows(root/'intervening.csv.gz');summ=[];peers=[]
 for k,r in kic.items():
  if r['ranked']!='1':continue
  group={v['KIC']:v for v in field0 if v['host']==k and v['KIC'] and float(v['sep_min'])<=125}
  a=sr[k][0];assert group[k]['GaiaDR3']==a['source_id']
  frames=[project(table0,a,j)[0]for j in range(4)]
  visits={};skip=set();conflict=False;poor=set();bad=set()
  active={x['peer']:x for x in adj if x['primary']==k and x['sd']=='True'}
  if set(group)!={k,*active}:conflict=True
  for j,x in active.items():
   if j not in group:conflict=True;continue
   y=group[j]
   if y['nmatch']!='1'or not y['ks_sep']or float(y['ks_sep'])>.5 or not (y['pmra'] and y['pmdec'])or float(y['kepmag'])<=11.5:conflict=True
   u=next(b for b in sr[k]if b['source_id']==y['GaiaDR3'])
   for q in sorted(qs(x['D'])|qs(x['H'])):
    orientation=(q-1)%4;year=2009.39+.244*(q-1)
    dx,dy=np.asarray(sky(a,u,year))@frames[orientation]
    flag=abs(dx)<=16.;possible=abs(dx)>12.
    if flag:poor.add(q)
    if not possible:bad.add(q)
    if abs(dx)<=14.:skip.add(q)
    visits.setdefault(q,set()).add(j)
    peers.append(dict(KIC=k,peer=j,q=q,role='D'if q in qs(x['D'])else 'H',x=dx,y=dy,sep=math.hypot(dx,dy),safe_guess=int(not flag),possible=int(possible)))
  c=dict(KIC=k,wave1=int(k in WAVE),guards_ok=int(not conflict),score=r['score'],peer_count=len(active),files=sum(1+len(v)for v in visits.values()))
  for drop,name in ((set(),''),(bad,'12'),(skip,'14'),(poor,'16')):
   need=sum(1+len(v)for q,v in visits.items()if q not in drop)
   c.update({'D'+name:len(qs(r['train'])-drop),'H'+name:len(qs(r['test'])-drop),'scope'+name:need})
  summ.append(c)
 return summ,peers
if __name__=='__main__':
 s,v=evaluate()
 for z in s:print(z['KIC'],z['wave1'],z['guards_ok'],z['files'],'>',*(z[k]for k in ['D14','H14','D16','H16','scope16']))
 if sys.argv[1:]==['check']:
  for name,values in [('wave_filter.csv',s),('wave_filter_peers.csv',v)]:
   assert rows(D/name)==[{k:str(x)for k,x in r.items()}for r in values]
 if sys.argv[1:]==['save']:
  table(D/'wave_filter.csv',s);table(D/'wave_filter_peers.csv',v)
