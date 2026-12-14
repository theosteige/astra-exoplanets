"""Two C5+C18 discovery clocks. Train PDC alone and freeze the C16 translation."""
from heldout import *
from scipy.special import logsumexp
from check_products import address
from pdc import products
from everest_prefix import cases
from depth_stress import save
from c5_sensitivity import event_windows,stat2
from c5_resilience import reduce,data

PAIRS={211840179:(18,19),211693763:(26,27,28)}
OUT=Path('findings/c16_pair')
def record(e):
 assert e in PAIRS
 star=sample()[e]
 assert star.train==(5,18) and star.test==(16,)
 return next(q['trial']for q in cases()if q['epic']==e and q['sign']==1)
def get_arrays(e):
 v=record(e)
 seq=[(c,t,y,max(8.,mad(np.diff(y)[np.diff(t)<1.5*CAD])*.70710678))for c,t,y,m in products(sample()[e])]
 assert [a[0]for a in seq]==[5,18]
 return v,seq
def draws(e,power=16,n=1024):
 v,seq=get_arrays(e)
 w=event_windows(seq,v,preserve=False)
 assert len(w)==3 and [a.camp for a in w]==[5,5,18]
 D=v['duration'];b=v['first'];N=round((v['last']-b)/v['period'])
 low=np.array([-.6,-.6,np.log(.65),.04])
 high=np.array([.6,.6,np.log(1.55),.36])
 a=low+(high-low)*qmc.Sobol(4,scramble=True,seed=e).random_base2(power)
 rows=[evaluate(w,D,1,a[i:i+2048]) for i in range(0,len(a),2048)]
 ll,mu,sd=[np.concatenate(x)for x in zip(*rows)]
 prob=np.exp(ll-logsumexp(ll))
 rng=np.random.default_rng(e+16)
 ix=np.searchsorted(np.cumsum(prob),(np.arange(n)+rng.uniform(size=n))/n)
 sample0=a[ix];sample0[:,0:2]*=D
 depth=mu[ix]+sd[ix]*rng.normal(size=n)
 bad=depth<=0
 while bad.any():
  depth[bad]=mu[ix[bad]]+sd[ix[bad]]*rng.normal(size=bad.sum());bad=depth<=0
 x=np.c_[b+sample0[:,0],v['period']+(sample0[:,1]-sample0[:,0])/N,D*np.exp(sample0[:,2]),sample0[:,3],depth]
 center=np.median(x,axis=0);ev=[diagnostics(a,*center[:4])for a in w]
 quantiles=np.array([.005,.025,.16,.5,.84,.975,.995])
 timing={str(j):np.quantile(x[:,0]+j*x[:,1],quantiles).tolist()for j in PAIRS[e]}
 return x,dict(epic=e,tid=v['tid'],clock=v,cycles=list(PAIRS[e]),ess=float(1./(prob@prob)),quantiles=quantiles.tolist(),
     parameter_intervals=np.quantile(x,quantiles,axis=0).T.tolist(),events=ev,predictions_bkjd=timing,
     pdc_url=address(e,16,'mast'),sff_url='https://archive.stsci.edu/hlsps/'+product(e,16))
def compare_alias(e):
 v=record(e);out=[]
 ds,meta,reset=data(e)
 for src,curves in ds.items():
  seq=reduce(sample()[e],curves,reset)
  for j in range(-4,5):
   n=round((v['last']-v['first'])/v['period'])+j
   p=(v['last']-v['first'])/n
   trial=dict(v,period=p)
   q,ev=stat2(event_windows(seq,trial,preserve=False),trial)
   if q:out.append(dict(epic=e,source=src,offset=j,ncycle=n,period=p,**q))
 return out
def csv_draws(x):
 f=io.StringIO()
 np.savetxt(f,x,delimiter=',',comments='',header='epoch_bkjd,period_d,duration_d,ingress_fraction,depth_ppm',fmt='%.16g')
 return f.getvalue().encode()
def forecast():
 rows=[];out={}
 for e in PAIRS:
  alt=compare_alias(e);rows+=alt
  x,summary=draws(e);out[str(e)]=summary
  p=OUT/(str(e)+'_draws.csv')
  if p.is_file():np.testing.assert_allclose(x,np.loadtxt(p,skiprows=1,delimiter=','),rtol=1.e-9,atol=1.e-9)
  else:write(p,csv_draws(x))
  print(e,'median',np.median(x,axis=0),'ESS',round(summary['ess']),'spread',np.std(x,axis=0),flush=True)
  print('BKJD',summary['predictions_bkjd'],flush=True)
  print('PDC aliases',[(a['offset'],round(a['z'],2),a['n'])for a in alt if a['source']=='PDC'],flush=True)
 save(OUT/'integer_aliases.csv',rows)
 return out
if __name__=='__main__':forecast()
