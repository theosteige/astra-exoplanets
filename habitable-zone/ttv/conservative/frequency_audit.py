"""Optional discovery-only alias audit for the fixed shortlist; no measured times."""
from freeze import *
import math
from collections import defaultdict
from engine import centers
import numpy as np
def rows(path):
 with (gzip.open(path,'rt')if path.suffix=='.gz'else path.open())as f:
  yield from csv.DictReader(line for line in f if not line.startswith('##'))
def number(q):
 try:return float(q)
 except (TypeError,ValueError):return 0.
def distance(ra,dec,R,d):
 x=math.sin(math.radians((dec-d)/2.))**2+math.cos(math.radians(dec))*math.cos(math.radians(d))*math.sin(math.radians((ra-R)/2.))**2
 return math.degrees(2.*math.asin(min(1.,math.sqrt(x))))*3600.
def sources(top):
 files=load(D/'sources.json')['external']
 out=[];choices=['refs/kepler/tce.csv.gz','refs/kepler/koi.csv.gz','ttv/eclipse/current.csv','refs/kepler/ks.csv.gz']
 for name in choices:
  if digest(top/name)!=files[name]:raise ValueError('static source changed')
 for k in ('tce','koi'):
  for r in rows(top/f'refs/kepler/{k}.csv.gz'):
   p=number(r[k+'_period']);e=number(r[k+'_time0bk']);d=number(r[k+'_duration'])/24.
   if p<=.05 or e<=0 or d<=0:continue
   out.append(dict(KIC=r['kepid'],catalog=k,period=p,epoch=e,width=d,identity=r['tce_plnt_num'if k=='tce'else'kepoi_name']))
 for r in rows(top/'ttv/eclipse/current.csv'):
  p=number(r['period']);e=number(r['bjd0'])-54833.
  if p<=.05:continue
  # Epoch convention and dimensionless eclipse widths from keplerebs.villanova.edu/about.
  for src,delta,width in [('primary',0.,'pwidth'),('secondary',number(r['sep']),'swidth')]:
   if number(r[width])<=0:continue
   out.append(dict(KIC=r['#KIC'],catalog='EB',period=p,epoch=e+delta*p,width=number(r[width])*p,identity=src))
 return out
def run(top):
 assert verify()==load(D/'release.json')['sha256']
 static=sources(top);periods=np.array([s['period']for s in static]);epochs=np.array([s['epoch']for s in static]);width=np.array([s['width']for s in static])
 selected=read(D/'evidence_stress.csv')
 ids={r['KIC']for r in selected}|{r['KIC']for r in read(D/'roster.csv')if r['control']}
 hosts={r['KIC']:r for r in read(D/'roster.csv')}
 keys=[];cal={int(q['q']):(float(q['start']),float(q['end']))for q in read(D/'calendar.csv')}
 for x in selected:
  k=x['KIC'];keys.append((x['key'],k,load(D/f'scan/{k}.json')[x['group']][int(x['idx'])]))
 for k in ids:
  if hosts[k]['control']:keys.append(('control_'+k,k,load(D/f'scan/{k}.json')['truth']))
 results={}
 for name,k,u in sorted(keys):
  live=[cal[int(q)]for q in hosts[k]['train'].split()]
  clocks=[x for x in centers(u)if any(a<x<b for a,b in live)]
  candidates=[]
  if not clocks:results[name]=[];continue
  ratio=u['P']/periods;valid=np.zeros_like(periods,dtype=bool)
  for denominator in [1,2,3,4,5,6,8,10,12,16,24,32]:
   numerator=np.rint(ratio*denominator)
   same=(abs(numerator-ratio*denominator)<=.0015*numerator)&(numerator>=1)&(numerator<=64)
   valid|=same
  # Require at least 40% of nominal training centers to hit a compatible external clock.
  for j in np.flatnonzero(valid):
   p=periods[j];sep=abs((np.array(clocks)-epochs[j]+.5*p)%p-.5*p)
   limit=min(.16*p,.65*(min(width[j],.8)+u['d']))
   frac=np.mean(sep<limit)
   if frac<.40:continue
   q=dict(**static[j],close=int(sum(sep<limit)),n=len(sep),threshold=limit,median=float(np.median(sep)),relative=ratio[j])
   candidates.append(q);ids.add(q['KIC'])
  results[name]=candidates
 coordinates={r['kepid']:r for r in rows(top/'refs/kepler/ks.csv.gz')if r['kepid']in ids}
 for name,k,u in keys:
  if not k in coordinates:continue
  for r in results[name]:
   n=r['KIC']
   if n in coordinates:r['separation_arcsec']=distance(*[number(coordinates[t][q])for t in [k,n]for q in ['ra','dec']])
  results[name].sort(key=lambda q:(q.get('separation_arcsec',999999.),-q['close']))
 record=dict(reference='Kepler Eclipsing Binary Catalog https://keplerebs.villanova.edu/about, epochs BJD minus 2400000 converted to BKJD by subtracting 54833. DR25 and KOI time0bk are BKJD.',scope='Rational coincidences only on the public nominal D calendar. False coincidences become common for short periods and wide events. No claim of physical association or exhaustive matching.',size=len(static),results=results)
 with (D/'frequency_audit.json.gz').open('xb')as f:f.write(gzip.compress((json.dumps(record,indent=1,allow_nan=False)+'\n').encode(),mtime=0))
 print('clock inventory',len(static),'shortlist',len(selected),'controls',sum(k.startswith('control_')for k in results))
 for key,val in sorted(results.items()):print(key,len(val),[x['KIC']for x in val if x.get('separation_arcsec',1.e6)<1800])
if __name__=='__main__':run(Path(sys.argv[1])if len(sys.argv)>1 else D.parent.parent)
