"""Joint finite-clock test, measured on all authorized visits in a single statistic."""
from freeze import *
import numpy as np,ctypes as ct,subprocess
from scipy.stats import norm
F=D/'forecast8';W=256;N=256;B=4095
def lib():
 so=F/'trial.so';src=F/'trial.c'
 if not so.exists()or so.stat().st_mtime<src.stat().st_mtime:
  subprocess.run(['cc','-O3','-ffp-contract=off','-shared','-fPIC',str(src),'-lm','-o',str(so)],check=True)
 library=ct.CDLL(str(so));P=ct.c_void_p;I=ct.c_int;Q=ct.c_double
 library.calendar.argtypes=[P,P,I,Q,Q,P,I,I,Q,P]
 library.calendar.restype=None
 return library
K=lib()
def robust(a):
 return 1.4826022*np.median(abs(a-np.median(a)))
def light(t,flux,dt):
 t=np.asarray(t,'d');flux=np.asarray(flux,'d')
 assert len(t)>=48 and np.isfinite(t).all() and np.all(np.diff(t)>0.) and np.isfinite(flux).all()
 mu=float(np.median(flux));assert mu>0
 y=(1.-flux/mu)*1.e6
 single=np.diff(y)[np.diff(t)<dt*1.3]
 assert len(single)>24
 sigma=float(robust(single)/np.sqrt(2.));assert sigma>0. and np.isfinite(sigma)
 # Median-centered, symmetric outlier bound. Do not choose by ephemeris.
 center=np.median(y);y=np.clip(y,center-10*sigma,center+10*sigma)
 return (t,y,dt,sigma),dict(median=mu,rows=len(t),samples_clipped=int(np.sum(abs(y-center)>=10*sigma)),sigma=sigma,hour_ppm=float(sigma*np.sqrt(dt*24.)))
def pixel(data,method):
 t=data['time'];fl=data['flux'];dt=float(data['dt']);x,y=float(data['x']),float(data['y'])
 assert fl.shape==(len(t),9,9) and 1.9<=x<=6.1 and 1.9<=y<=6.1
 ok=(data['quality']==0)&np.isfinite(t)&np.isfinite(fl).all(axis=(1,2))
 t=t[ok];fl=fl[ok].astype('d');i,j=np.indices((9,9));u=j-x;v=i-y
 r2=u*u+v*v
 if method=='gaussian':
  g=np.exp(-.5*r2/.78**2)
  A=np.array([g,np.ones_like(g),u,v]).reshape(4,-1).T
  w=np.linalg.pinv(A)[0].reshape((9,9))
  flux=np.einsum('ijk,jk->i',fl,w)
 elif method=='aperture':
  w=np.exp(-.5*r2/.85**2)*(r2<=2.6**2)
  flux=np.einsum('ijk,jk->i',fl,w)-np.median(fl[:,r2>=3.6**2],axis=1)*w.sum()
 else:raise ValueError(method)
 return light(t,flux,dt)
def templates(data,models,sg,phases=W):
 t,y,dt,sigma=data
 assert np.isfinite(t).all() and np.isfinite(y).all()and np.all(np.diff(t)>0.)and sigma>0 and len(t)==len(y)>20
 a,b,d=[np.ascontiguousarray(x,'d')for x in (t,y,models)]
 assert d.shape==(len(d),3)and np.all(d>0.)
 o=np.empty((len(d),phases,6),dtype='d')
 K.calendar(a.ctypes.data,b.ctypes.data,len(a),dt,sigma,d.ctypes.data,len(d),phases,sg,o.ctypes.data)
 assert np.all(np.isfinite(o)) and np.all(o[:,:,1]>=0.)
 return o
def safe(A,B):
 return np.divide(A,np.sqrt(np.maximum(0.,B)),out=np.zeros_like(A),where=B>1.e-20)
def evaluate(phot,models,sg,nsec=3,nevent=8,seed=197642547):
 assert len(models)==N and sg in (-1,1)
 secteurs=sorted(phot);scale=[];pill=[]
 for sec in secteurs:
  x=templates(phot[sec],models,sg)
  mask=x[:,1:,1]>0;u=safe(x[:,1:,0],x[:,1:,1])[mask]
  beta=max(1.,float(robust(u)))if len(u)>=25 else 1.
  x[:,:,[0,1,3,4]]/=beta*beta
  pill.append(x);scale.append(beta)
 joint=np.stack(pill);rng=np.random.default_rng(seed);a=np.zeros((B+1,N));b=a.copy();nn=a.copy();ss=a.copy()
 for u in joint:
  # Hold each trial's cross-hypothesis correlations fixed within a visit.
  idx=np.r_[0,rng.integers(W,size=B)]
  a+=u[:,idx,0].T;b+=u[:,idx,1].T
  nn+=u[:,idx,2].T;ss+=(u[:,idx,2]>0).T
 valid=(nn>=nevent)&(ss>=nsec);z=safe(a,b)
 assert valid[0].any(),'no covered model'
 maxima=np.where(valid,z,-np.inf).max(axis=1)
 opposite=np.where(valid,-z,-np.inf).max(axis=1)
 best=int(np.argmax(np.where(valid[0],z[0],-np.inf)));p=float(maxima[0])
 pool=np.isfinite(maxima[1:]);assert pool.sum()>=4000
 tail=float((1+np.sum(maxima[1:][pool]>=p))/(1+pool.sum()))
 comparison=joint[:,best,0];A,V=a[0,best],b[0,best]
 sector=safe(comparison[:,0],comparison[:,1]);leave=safe(A-comparison[:,0],V-comparison[:,1])
 drop=safe(A-comparison[:,3],V-comparison[:,4])
 passed=p>=5.8 and leave.min()>=4. and drop.min()>=4.3 and (sector>0).sum()>=3 and tail<=.002 and p>opposite[0]
 return dict(score=p,first_gate=bool(passed),index=best,model=list(map(float,models[best])),A=float(A),V=float(V),ppm=float(A/V),sigma=float(1./np.sqrt(V)),events=int(nn[0,best]),sectors=int(ss[0,best]),positive_sectors=int(sum(sector>0)),opposite_max=float(opposite[0]),null_p=tail,null_n=int(pool.sum()),null_max=float(np.max(maxima[1:])),gaussian_256_bound=float(min(1.,256*norm.sf(p))),drop_sector_min=float(leave.min()),drop_largest_by_sector_min=float(drop.min()),calendar=[dict(sec=s,scale=scale[j],z=float(sector[j]),events=int(comparison[j,2]),strongest_mid=float(comparison[j,5]))for j,s in enumerate(secteurs)],raw_zero_shift_z=z[0].tolist())
def families():
 ground=load(F/'posterior.json')
 ids=np.floor((np.arange(N)+.5)*1024/N).astype(int)
 return [np.array(ground[i]['draws'])[ids]for i in (0,2)]
def paired(phot,models,ix,sign=1):
 total=np.zeros(2);sec_z=[];scales=[]
 for s in sorted(phot):
  x=templates(phot[s],models[ix:ix+1],sign)[0]
  mask=x[1:,1]>0;v=safe(x[1:,0],x[1:,1])[mask]
  beta=max(1.,float(robust(v)))if len(v)>=25 else 1.;scales.append(beta)
  av=x[0,:2]/beta**2;total+=av;sec_z.append(float(av[0]/np.sqrt(av[1]))if av[1]>0 else 0.)
 a,b=total;assert b>0
 return dict(z=float(a/np.sqrt(b)),ppm=float(a/b),sigma=float(1./np.sqrt(b)),sector_z=sec_z,scales=scales)
