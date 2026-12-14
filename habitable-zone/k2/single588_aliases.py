"""C6-only duration priors and separate post-adjudication integer-cycle check.

No periods inferred from C17 prior to a committed adjudication. A cycle with
a zero prior is unsupported by our conditional model, not rejected by data.
"""
import sys,json
from scipy.ndimage import gaussian_filter1d
from single588_test import *
from single588_prior import chain,prior
from optics_plan import sha
TAGS=('broad','circular','mk','wide_e','early','flat')
ORIGIN=2411.2880763767225
def prepare():
 # Histogram with width 0.005 in log period, smoothed with sigma=0.045.
 # Include the density truncation at hard edges via a smoothed support mask.
 model,_=chain('SAP_64',1,4.,seed=E,walkers=52,steps=5400,burn=1400)
 tables=[]
 edges=np.arange(np.log(25.),np.log(820.)+.005,.005)
 mids=.5*(edges[:-1]+edges[1:])
 for tag in TAGS:
  a=prior(model,tag)
  if tag=='broad':
   x=pd.read_csv(F/'single_posterior.csv');use=a['weight']>0
   for k in ('period_d','epoch_bkjd','radius','weight'):
    assert np.allclose(a[k][use],x[k],atol=1.e-8,rtol=1.e-9)
  p=a['period_d'];w=a['weight']
  def hist(v):
   h,_=np.histogram(np.log(p),bins=edges,weights=w*v)
   return gaussian_filter1d(h,.045/.005,mode='constant')
  Z=hist(1.);m=np.exp(mids)
  region=(m>=(30. if tag=='early'else 52.1))&(m<=720.)
  kernel=gaussian_filter1d(region.astype(float),.045/.005,mode='constant')
  d=Z/np.maximum(kernel,1.e-6);d/=d[region].sum()*.005
  t=pd.DataFrame(dict(scenario=tag,period_d=m,density_lnP=d,prob_hz=hist(a['in_hz'])/np.maximum(Z,1.e-20),
    mean_flux=hist(a['flux'])/np.maximum(Z,1.e-20),mean_rp=hist(a['rp_rearth'])/np.maximum(Z,1.e-20)))
  tables.append(t)
 pin(ROOT/'alias_prior.csv',pd.concat(tables).to_csv(index=False,lineterminator='\n').encode())
 print('Saved signed one-event period prior, C6 only',flush=True)
def compute(path,digest):
 # Run only after archiving a single C17 family verdict. Never infer a period
 # from a failed whole-window test.
 from single588_register import authorized
 record=(path/'adjudication.json').read_bytes()
 if sha(record)!=digest:raise ValueError('adjudication digest required')
 verdict=json.loads(record)
 authorized(verdict['seal'])
 if verdict['verdict']!='recovered':raise ValueError('recurrence not established')
 if sha((path/'target_grid.csv.gz').read_bytes())!=verdict['products']['target_grid.csv.gz']:raise ValueError('grid changed')
 c17=pd.read_csv(path/'target_grid.csv.gz');t2=verdict['target']['1']['selected']['center']
 data=c6();fits={tag:project(*data[tag],DEV)for tag in RED[:3]}
 ok06=np.all([v.ok for v in fits.values()],axis=0)
 ok17=c17['common'].astype(bool).to_numpy()
 assert np.allclose(c17.epoch_bkjd,GRID)
 dt=t2-ORIGIN;k=np.arange(1,int(dt/2.)+1)
 period=dt/k
 frame=pd.DataFrame(dict(cycles=k,period_d=period,c06_epoch_bkjd=ORIGIN,c17_epoch_bkjd=t2))
 def events(P,grid,ok,t):
  n=np.arange(-42,43)
  f=t+n*P
  v=f[(n!=0)&(f>=grid[0])&(f<=grid[-1])]
  j=np.rint((v-grid[0])/STEP).astype(int)
  return len(j),int(ok[j].sum())
 for g,ok,cen,name in ((DEV,ok06,ORIGIN,'c06'),(GRID,ok17,t2,'c17')):
  count=np.array([events(P,g,ok,cen)for P in period])
  frame[name+'_other_predicted']=count[:,0];frame[name+'_other_visible']=count[:,1]
 # If a second distinct passing signal exists, treat it as a potentially
 # unrelated event with a small chance weight. A genuine second passage must
 # be close to an integer number of trial periods from the primary event.
 additional=verdict['target']['1']['further']
 if additional is not None:
  interval=abs(additional['center']-t2)
  frame['second_offset_d']=abs(interval-np.maximum(1.,np.rint(interval/period))*period)
  frame['second_visible']=frame.second_offset_d<.07
 else:frame['second_offset_d']=np.nan;frame['second_visible']=False
 q=pd.read_csv(ROOT/'alias_prior.csv');ext=[]
 for tag in TAGS:
  r=q[q.scenario==tag]
  j=frame.copy()
  for name in ('density_lnP','prob_hz','mean_flux','mean_rp'):
   j[name]=np.interp(period,r.period_d,r[name],left=0.,right=0.)
  eligible=(period>=(30 if tag=='early'else 52.1))&(period<=720.)
  j.loc[~eligible,'density_lnP']=0.
  j.loc[~eligible,['prob_hz','mean_flux','mean_rp']]=np.nan
  # The timing Jacobian is dP/dt = 1/k. For a log-period density the
  # alias factor 1/(k*P)=1/dt is constant. No multiplication by k or 1/P.
  for miss in (.10,.60,.05):
   w=j.density_lnP*miss**(j.c06_other_visible+np.maximum(0,j.c17_other_visible-j.second_visible.astype(int)))
   if additional is not None:
    w=w*((1.e-4 if miss<.5 else .01)+np.exp(-.5*(j.second_offset_d/(.02 if miss<.5 else .05))**2))
   j['weight_miss_'+str(round(miss*100))]=w/w.sum()
  j['scenario']=tag
  ext.append(j)
 out=pd.concat(ext,ignore_index=True)
 pin(path/'aliases.csv',out.to_csv(index=False,lineterminator='\n').encode())
 weights=['weight_miss_10','weight_miss_60','weight_miss_5']
 v=out.groupby('cycles')[weights].min().min(axis=1)
 doc=dict(adjudication=digest,aliases_sha256=sha((path/'aliases.csv').read_bytes()),max_worst_weight=float(v.max()),unique_cycles=int(v.idxmax())if v.max()>.95 else None)
 pin(path/'alias_result.json',(json.dumps(doc,indent=2)+'\n').encode())
 print(doc)
if __name__=='__main__':
 if sys.argv[1]=='prepare':prepare()
 elif sys.argv[1]=='aliases':compute(REG,sys.argv[2])
 else:raise ValueError('use prepare or aliases')
