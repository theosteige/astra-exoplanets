"""Evaluate a C5+C18 candidate at fixed discovery times using independent reductions.
The C16 observations never enter this module. BKJD = BJD_TDB minus 2454833.
"""
from joint import *
from check_products import records
from exofop_discovery import originals
from scan_pdc import measure
from depth_stress import save
ROOT=Path('findings/epic211756629')
EPIC=211756629
def load_trial():
 r=sample()[EPIC];assert r.train==(5,18)and r.test==(16,)
 v=json.loads((ROOT/'discovery.json').read_text())['trial']
 v.update(sign=1,rank=int(v['rank']))
 return r,v
def petigura():
 originals();p=A/f'records/{EPIC}/{EPIC}P-ep20160806.csv'
 x=list(csv.DictReader(line for line in p.read_text().splitlines()if not line.startswith('#')))
 t=np.array([float(q['t'])for q in x])-2454833.
 assert np.nanmin(t)>2290 and np.nanmax(t)<2400
 use=np.array([q['fmask']=='False'for q in x])
 for k in ['fsap','fdt_t_rollmed','fdt_t_roll_2D']:
  y=np.array([float(q[k] or 'nan')for q in x])
  m=use&np.isfinite(t)&(y>0)&np.isfinite(y)
  yield 'k2phot_'+k,5,t[m],(y[m]/np.median(y[m])-1.)*1.e6
def channels(r):
 for c,t,y,q in raw(r):yield 'K2SFF',c,t,y
 for c in r.train:
  for kind,names in [('mast',['PDCSAP_FLUX','SAP_FLUX']),('ever',['FCOR'])]:
   a,h,x=records(r.epic,c,kind)
   assert h['BJDREFI']==2454833 and h['TIMESYS']=='TDB'
   t=x['TIME'].astype(float);q=x['QUALITY'if kind=='ever'else'SAP_QUALITY'].astype(int)
   for k in names:
    y=x[k].astype(float);g=np.isfinite(t)&np.isfinite(y)&(y>0)&((q&1130799)==0)
    yield k,c,t[g],(y[g]/np.median(y[g])-1.)*1.e6
 yield from petigura()
def split(data,v,label):
 out=[]
 for degree in [1,2]:
  for shift in [0.,.5]:
   a={**v,'first':v['first']+v['period']*shift,'last':v['last']+v['period']*shift}
   z,ev=measure(data,a,degree=degree,bound=2.85)
   for q in ev:
    out.append(dict(source=label,baseline_order=degree,phase=shift,**q))
   if shift==0. and degree==2 and z:
    print(label,'common ppm',round(z['depth']),round(z['depth']/z['z']),'z',round(z['z'],2),'LOO z',round(z['drop'],2),'chi',round(z['chi'],2),flush=True)
    print('  ',[(q['cycle'],round(q['z'],2))for q in ev],flush=True)
 return out
def run():
 r,v=load_trial();data={};ev=[];sources=[]
 for label,c,t,y in channels(r):
  sig=mad(np.diff(y)[np.diff(t)<1.5*CAD])*.707106781
  data.setdefault(label,[]).append((c,t,y,sig))
  sources.append(dict(source=label,campaign=c,n=len(t),start=float(min(t)),end=float(max(t)),sig=float(sig)))
 for label,a in data.items():ev.extend(split(a,v,label))
 save(ROOT/'events.csv',ev);save(ROOT/'series.csv',sources)
 a,b=fit(r,v)
 print('fit median',np.round(np.median(a,axis=0),6),'spread',np.round(np.std(a,axis=0),6),'ess',b['ess'],flush=True)
 print('future',[(j,np.round(np.quantile(a[:,0]+j*a[:,1],[.025,.5,.975]),5))for j in (29,30,31)])
if __name__=='__main__':run()
