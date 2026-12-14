"""D-only importance-resampled local forecasts for all D stress survivors.

Allow a five-dimensional shift family for the sinusoidal solutions, two dimensions
for strictly linear solutions. This is intentionally conditional on each discovery.
The same model and support as the first conditional calculation are retained.
"""
from phase_uncertainty import *
import collections
COLUMNS=['P','E','A','B','cycles_per_day','depth_ppm']
def standardized(x,u):
 p=u['P'];d=u['d'];L=u['span']
 period=p+x[:,1]*1.20*d*p/L;epoch=u['E']+x[:,0]*.55*d
 if u['k']:
  a=u['A']+x[:,2]*.45*d;b=u['B']+x[:,3]*.45*d;rate=L/u['inner']+.45*x[:,4]
  ok=(rate>=.64)&(rate<=5.85)&(rate*period<=.25*L)&(np.hypot(a,b)<=np.minimum(.012*period,1.05*d))
  points=np.column_stack([period,epoch,a,b,rate/L])
 else:
  ok=np.ones(len(x),bool);points=np.column_stack([period,epoch,np.zeros((len(x),3))])
 return points,ok&np.all(abs(x)<=1.,axis=1)
def precompute(data,u):
 events,q=safe(data,u);t={v['q']:(t,y,sd)for v,t,y,_,sd,*_ in data}
 d=u['d'];grid=np.linspace(-2.,2.,135)*d;obj=[]
 for e in events:
  a,f,s=t[e['q']];dx=a-e['t'];use=abs(dx)<max(3.55*d,8.*LC);dx=dx[use]
  X=np.stack([np.ones_like(dx),dx/d,(dx/d)**2],axis=1)
  m=shape(dx[:,None]-grid[None,:],d)
  m-=X@np.linalg.lstsq(X,m,rcond=None)[0]
  power=(m**2).sum(axis=0)
  scale=max(s,e['error']*np.sqrt(power[len(grid)//2]))*1.15
  obj.append((e,m.T@(f[use]*u['sign'])/scale**2,power/scale**2))
 def evaluate(p):
  num=np.zeros(len(p));den=np.zeros_like(num)+1./1500.**2
  for e,signal,prec in obj:
   offset=predicted(p,e['n'])-e['t']
   num+=np.interp(offset,grid,signal);den+=np.interp(offset,grid,prec)
   den[abs(offset)>2.*d]=np.nan
  z=num/np.sqrt(den);lw=.5*z*z+log_ndtr(z)-.5*np.log(den)
  lw[~np.isfinite(lw)]=-np.inf
  return lw,z,den
 return events,q,evaluate
def draw_local(data,u,key):
 seed=int(hashlib.sha256(('further'+key).encode()).hexdigest()[:8],16)
 rng=np.random.default_rng(seed);dim=5 if u['k']else 2
 events,fit,evaluate=precompute(data,u)
 history=[];components=[]
 for it,pow2 in enumerate((15,15,16)):
  num=2**pow2
  v=qmc.Sobol(d=dim+1,scramble=True,seed=seed+it).random_base2(pow2)
  fallback=2.*v[:,1:]-1.
  if it==0:
   coords=fallback
   qval=np.ones(num)/(2.**dim)
  else:
   # 25 percent uniform support over the entire original bounded box.
   # A central ellipse adapts to the weighted cloud, plus several local ellipses.
   coords=fallback.copy();b=.25
   normal=ndtri(np.clip(v[:,1:],1.e-12,1.-1.e-12))
   for weight,mu,L in components:
    use=(v[:,0]>=b)&(v[:,0]<b+weight)
    coords[use]=normal[use]@L.T+mu;b+=weight
   assert abs(b-1)<1.e-7
   qval=np.full(num,.25/(2.**dim))
   for weight,mu,L in components:
    dev=(coords-mu)@np.linalg.inv(L.T)
    qval+=weight*np.exp(-.5*(dev**2).sum(axis=1))/((2.*np.pi)**(.5*dim)*np.prod(np.diag(L)))
  points,ok=standardized(coords,u)
  x=coords[ok];p=points[ok]
  lw,z,den=evaluate(p);w=lw-np.log(qval[ok]);w=np.exp(w-logsumexp(w))
  ess=float(1./(w@w))
  history.append(dict(total=num,supported=int(ok.sum()),ess=ess,largest=float(max(w)),P=float(w@p[:,0]),E=float(w@p[:,1])))
  if it==2:break
  avg=w@x
  cov=np.einsum('ni,n,nj->ij',x-avg,w,x-avg,optimize=True)+np.eye(dim)*.0025
  top=np.argsort(-w)
  modes=[]
  for j in top:
   if all(np.linalg.norm(x[j]-c)>.33 for c in modes):modes.append(x[j])
   if len(modes)==4 or w[j]<w[top[0]]*1.e-3:break
  components=[(.43,avg,np.linalg.cholesky(cov*1.55))]
  for center in modes:
   sub=w*np.exp(-np.sum((x-center)**2,axis=1)/(.36**2*2.))
   sub/=sub.sum();c=sub@x
   L=np.einsum('ni,n,nj->ij',x-c,sub,x-c,optimize=True)+np.eye(dim)*.0016
   components.append((.32/len(modes),c,np.linalg.cholesky(L*1.5)))
 choice=rng.choice(len(p),2048,p=w);q=z[choice];offset=ndtr(-q)
 depth=(q+ndtri(np.minimum(.99999999999,offset+rng.random(len(q))*(1.-offset))))/np.sqrt(den[choice])
 sample=np.column_stack([p[choice],depth]);assert np.isfinite(sample).all()and np.min(depth)>0.
 report=dict(history=history,depth=quantile(depth),P=quantile(sample[:,0]),E=quantile(sample[:,1]),amplitude=quantile(np.hypot(sample[:,2],sample[:,3])),depth_fit=fit['mean'],raw=fit['nominal'],err=fit['uncertainty'])
 return sample,report,events
def main(root=BASE):
 clock=load(root/'local_clocks.json');obj={v['key']:v for v in clock['clocks']if v['previous_gate']=='True'}
 status=json.loads(gzip.decompress((root/'diagnostic.json.gz').read_bytes()))
 eligible={w['key']for w in status['results']if w['review']}
 assert eligible<=set(obj)
 obj={k:x for k,x in obj.items()if k in eligible}
 data={};rows0=[];matrix=[];table=allocation()[0]
 for index,(label,record)in enumerate(sorted(obj.items())):
  k=int(label.split('_')[0]);r=table[k];u=record['clock']
  if not k in data:data[k]=prepare(k,root/'derived')
  draws,posterior,events=draw_local(data[k],u,label)
  matrix.append(draws);estimate0=estimate(r,u,draws,events,label)
  original=record['simulation']
  assert [(x['q'],x['n'],x['center'],x['eligible'])for x in original['slots']]==[(x['q'],x['n'],x['center'],x['eligible'])for x in estimate0['slots']]
  rows0.append(dict(id=index,key=label,KIC=k,clock=u,local=posterior,estimate=estimate0))
  print('adaptive',label,round(posterior['history'][-1]['ess']),round(estimate0.get('fixed',[0.,0.,0.])[2],2),round(estimate0.get('power',0.),3),flush=True)
 assert len(rows0)==len(eligible)
 z=np.asarray(matrix,dtype='<f8').reshape(len(eligible),2048,6)
 (root/'adaptive_draws.f64').write_bytes(z.tobytes())
 (root/'adaptive.json').write_text(json.dumps(dict(columns=COLUMNS,shape=z.shape,clocks=rows0,disclosure='Three-stage local importance proposal retaining 25% exploration. Forecast only, conditional on chosen period and duration and local prior, constant nominal D window; no H access or mass inference.'),indent=1,allow_nan=False)+'\n')
if __name__=='__main__':main(Path(sys.argv[1])if len(sys.argv)>1 else BASE)
