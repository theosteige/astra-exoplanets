"""Discovery-epoch local flare and shape stress. Uses no exposed verification epochs."""
from evidence import *
def local(k,choice=1,root=BASE):
 k=int(k);u=load(root/f'scan/{k}.json')['dip'][choice-1]
 p,e,d=u['P'],u['E'],u['d']
 data=prepare(k,root/'derived')
 f=BASE/f'yang_liu/{k}.csv';catalog=rows(f)if f.exists()else None
 trimmed=[];records=[]
 for row in data:
  m,t,y,s,sd,a,b,*_=row
  # Median trend at ~4 h. Compare the sign and extent of neighboring excursions.
  trend=median_filter(y,size=9,mode='nearest')
  z=(y-trend)/sd;hazard=np.ones(len(t),bool)
  if catalog is not None:
   for hit in catalog:
    if int(hit['Q'].strip().removeprefix('Q'))==m['q']:
     hazard&=(t<float(hit['Begin'])-1.25*LC)|(t>float(hit['End'])+1.25*LC)
  for n in range(math.ceil((t[0]-e)/p),1+math.floor((t[-1]-e)/p)):
   center=e+n*p;h=(abs(t-center)<=3.5*d);inside=abs(t-center)<.5*d+.5*LC
   if not h.any():continue
   near=None
   if catalog:
    near=min([max(0.,float(hit['Begin'])-center,center-float(hit['End']))for hit in catalog],default=None)
   base=np.median(y[h&~inside]);records.append(dict(n=n,q=m['q'],t=center,n_points=int(inside.sum()),hazard=int((~hazard&h).sum()),nearest_flare_d=near,dt=((t[h]-center)*1440.).round(2).tolist(),dimming=((y[h]-base)/sd).round(3).tolist(),isolated_z=z[h].round(3).tolist(),mad_firstdiff=sd))
  trimmed.append((m,t[hazard],y[hazard],s[hazard],sd,a,b,None,None))
 fits=observations(data,u);censored=observations(trimmed,u)
 ordinary=measure(fits);post=measure(censored)
 kept_events=[x for x in fits if not any(v['n']==x['n']and v['hazard']for v in records)]
 direct=measure(kept_events)
 result=dict(KIC=k,choice=choice,report_source=digest(f)if f.exists()else None,records=records,ordinary=ordinary,masked_points=post,masked_events=direct)
 out=root/'activity';out.mkdir(exist_ok=True)
 (out/f'{k}_{choice}.json').write_text(json.dumps(result,indent=1,allow_nan=False)+'\n')
 report=lambda v:(v['events'],round(v.get('nominal',0.),2),round(v.get('loo',0.),2))
 print(k,choice,'catalog',None if catalog is None else len(catalog),'ordinary',report(ordinary),'point trim',report(post),'event trim',report(direct),flush=True)
 for r in records:
  if r['hazard']:print('  near',r['n'],round(1440.*r['nearest_flare_d'],2),'min',r['dimming'],flush=True)
if __name__=='__main__':
 for s in sys.argv[1:]:local(*map(int,s.split(',')))
