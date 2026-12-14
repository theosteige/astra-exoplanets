"""Sensitivity study using a reference calendar and synthetic Gaussian data.
No reserve exposures. The quantities condition on the proposed signal being real.
"""
from joint_clock import *
from scipy.stats import norm
M=64
N=512
def hypotheses(r,model_count=M):
 center=[r[x]for x in ['period','epoch','dur','ing']]
 u=np.array(r['draws'])
 indices=np.floor((np.arange(model_count-1)+.5)*len(u)/(model_count-1)).astype(int)
 return np.vstack([center,u[indices,:4]])
def clock(st,sec,rng):
 lo,hi=dates()[sec];dt=(600. if sec<=55 else 200.)/86400.
 t=np.arange(lo+.38,hi-.35,dt)
 # Assume a gap in each perigee portion, and random flags elsewhere.
 k=max(2,round((hi-lo)/(13.6 if sec<=55 else 6.85)))
 phase=(t-lo)/(hi-lo)*k+rng.uniform(-.055,.055)
 ok=abs(phase-np.round(phase))>.058
 ok&=rng.random(len(t))>.09
 return t[ok],dt
def template_array(t,dt,r,det,truth,sig):
 nm=len(det);nt=len(truth);G=np.zeros((nm,nm));X=np.zeros((nt,nm));N=np.zeros(nm);clip=np.zeros(nm)
 p,e,h=r['period'],r['epoch'],r['dur'];ng=6.8*h/24.
 for cycle in range(math.ceil((t[0]-e-ng)/p),math.floor((t[-1]-e+ng)/p)+1):
  center=e+cycle*p;a,b=np.searchsorted(t,[center-ng,center+ng]);x=t[a:b]
  if len(x)<6:continue
  C=det[:,1]+cycle*det[:,0];H=det[:,2]
  offset=(x[None,:]-C[:,None])*24.;ok=np.abs(offset)<3.45*H[:,None]
  basis=shape(offset,dt*24.,H[:,None],det[:,3,None])*ok
  den=ok.sum(axis=1);ni=np.maximum(den,1.)
  xt=(offset-(offset*ok).sum(axis=1)[:,None]/ni[:,None])*ok
  v=np.maximum(np.sum(xt**2,axis=1),1.e-12)
  amp=basis.sum(axis=1)
  score=basis-(amp/ni)[:,None]*ok-(np.sum(xt*basis,axis=1)/v)[:,None]*xt
  valid=(den>=9)&(amp>=.47*H/(24.*dt))&((ok&(offset<-.6*H[:,None])).sum(axis=1)>=2)&((ok&(offset>.6*H[:,None])).sum(axis=1)>=2)
  score[~valid]=0.;score/=sig
  fc=truth[:,1]+cycle*truth[:,0]
  fy=shape((x[None,:]-fc[:,None])*24.,dt*24.,truth[:,2,None],truth[:,3,None])*truth[:,4,None]/sig
  G+=score@score.T;X+=fy@score.T;N+=valid
 return G,X,N
def power(r,tag):
 idx=r['rank'];rng=np.random.default_rng(idx+47033+tag*1000)
 det=hypotheses(r);u=np.array(r['draws'])
 truth=u[(np.arange(N)*len(u)//N+tag)%len(u)]
 sectors=[int(v['sec'])for v in table(D/'roles.csv.gz')if v['role']=='reserve'and int(v['rank'])==idx]
 st=permitted()[1][idx-1]
 scores=[];scatters=[];weights=[];nterms=[]
 for sec in sectors:
  t,dt=clock(st,sec,rng)
  G,X,n=template_array(t,dt,r,det,truth,1.e-6*r['noise1h_fast_ppm']/np.sqrt(24.*dt))
  chol=np.linalg.cholesky(G+np.eye(M)*max(1.e-15,np.max(np.diag(G))*1.e-10))
  scatters.append(rng.normal(size=(N,M))@chol.T);scores.append(X);weights.append(np.diag(G));nterms.append(n)
 W=np.array(weights);B=W.sum(axis=0)
 nn=np.sum(nterms,axis=0);ns=np.count_nonzero(W,axis=0)
 ok=(nn>=3)&(ns>=3)&(B>0.)
 def ratio(x,w):
  return np.divide(x,np.sqrt(np.maximum(w,1.e-18)),out=np.zeros_like(x),where=w>1.e-12)
 def measure(fac):
  y=np.array(scatters)+np.array(scores)*fac
  z=ratio(y.sum(axis=0),B)
  j=np.argmax(np.where(ok,z,-np.inf),axis=1);i=np.arange(N)
  zmax=z[i,j]
  sec=y[:,i,j];w=W[:,j]
  loo=np.min(ratio(sec.sum(axis=0)-sec,B[j]-w),axis=0)
  passed=(zmax>=5.1)&(loo>=3.4)&((sec>0).sum(axis=0)>=3)&(z.mean(axis=1)>=3.)
  return dict(relative=fac,point=np.median(z[:,0]),peak=np.quantile(zmax,[.1,.5,.9]).tolist(),pass_frac=np.mean(passed&ok[j]))
 return dict(rank=idx,index=r['index'],tic=r['tic'],calendar=tag,coverage_median=float(np.median(nn)),nevents=int(nn[0]),nsec=int(ns[0]),nvalid=int(ok.sum()),ntrials=N,model_count=M,cases=[measure(x)for x in [0.,.6,.8,1.,1.15]])
if __name__=='__main__':
 result=[]
 for r in loadgz(D/'posterior.json.gz'):
  if r['sign']==-1:continue
  for tag in [0,1]:
   y=power(r,tag)
   print(y['rank'],y['index'],tag,y['nevents'],y['nsec'],[(round(v['point'],1),round(v['peak'][1],1),round(v['pass_frac'],3))for v in y['cases']],flush=True)
   result.append(y)
 savegz(D/'conditional.json.gz',result)
