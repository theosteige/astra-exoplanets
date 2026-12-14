"""Sensitivity to significance, error and shape flags, keeping O-C-only flags.

Holczer et al. Table 3, bit 1 denotes no significant transit, 2/4 are timing
outliers, 8/16 duration/depth, 32 anomalous fitted uncertainty.
"""
from chopping import *
def savecase(obj,tag,rows):
 rows.append(dict(case=tag,**obj));save('quality.json',rows)
def run():
 d,m,_=data();out=[]
 for mode in ['quality','delete6','delete16']:
  s=dataset(d,m,3444,mode);bl=perturb(s)
  for x in load('minority.json'):
   if x['mode']!='base' or x['num']!=3444:continue
   r=perturb(s,x['x'][2:])
   print('3444',mode,len(s.zz[0].k),round(r['P'],3),round(r['mass'],2),round(bl['chi']-r['chi'],2),r['converged'],flush=True)
   savecase(dict(num=3444,mode=mode,start=x['P'],gain=bl['chi']-r['chi'],**r),'outer',out)
 s=prepare('quality');bl=model(s)
 for x in load('challenge.json'):
  if x['mode']!='base' or x['init']not in [101.016,91.165,34.2]:continue
  r=model(s,*x['xo'][4:],n=90)
  print('2529',s.mode,s.zz[1].n,round(r['P'],3),round(r['mass'],2),round(bl['chi']-r['chi'],2),r['converged'],flush=True)
  savecase(dict(num=2529,gain=bl['chi']-r['chi'],**r),'all',out)
 seeds=[x['x'][4:]for x in load('minority.json')if x['mode']=='base'and x['num']==1422 and x['P']<=52]
 for mode,mu,es in [('quality',1.,.035),('delete11',1.,.035),('clean',.6,.02),('clean',1.5,.065)]:
  s=System(mode,mu=mu,es=es)
  for seed in [None,*seeds]:
   x=s.fit(seed,n=75)
   if not seed:bl=x
   else:
    x.update(gain=bl['chi']-x['chi'],gain_cost=bl['cost']-x['cost'],gain_parts=(np.array(bl['parts'])-x['parts']).tolist())
   print(1422,mode,mu,es,x['converged'],x['n'],np.round([x.get(k,np.nan)for k in ['P','mass','Merr','gain','gain_cost']],3).tolist(),np.round(x.get('gain_parts',[]),2).tolist(),flush=True)
   savecase(dict(num=1422,es=es,**x),'full',out)
if __name__=='__main__':run()
