"""Externally registered grid test. Inputs from the held-out role only or named controls."""
from freeze import *
import ctypes as ct,subprocess,math
import numpy as np
from functools import lru_cache
T=D/'trial';W=256;N=64;B=8191
@lru_cache(maxsize=1)
def lib():
 p=T/'filter.c';f=T/'filter.so'
 if not f.exists()or f.stat().st_mtime<p.stat().st_mtime:
  subprocess.run(['cc','-O3','-ffp-contract=off','-shared','-fPIC',str(p),'-lm','-o',str(f)],check=True)
 c=ct.CDLL(str(f));P=ct.c_void_p;I=ct.c_int;Q=ct.c_double
 c.recur.argtypes=[P,P,I,Q,Q,P,I,I,Q,P];c.recur.restype=None
 return c
def mad(x):
 return 1.482602218505602*np.median(abs(x-np.median(x)))
def normalize(t,flux,dt):
 t=np.asarray(t,'d');flux=np.asarray(flux,'d')
 assert len(t)>=100 and np.all(np.isfinite(t))and np.all(np.diff(t)>0.)and np.isfinite(flux).all()
 mu=float(np.median(flux));assert mu>0.
 y=(1.-flux/mu)*1.e6
 z=np.diff(y)[np.diff(t)<dt*1.3];assert len(z)>=40
 sigma=float(mad(z)/np.sqrt(2.));assert sigma>0. and np.isfinite(sigma)
 c=np.median(y);y0=np.clip(y,c-6*sigma,c+6*sigma)
 return (t,y0,float(dt),sigma),dict(center=mu,rows=len(t),clipped=int(np.sum(y!=y0)),sigma=sigma,hour_ppm=float(sigma*np.sqrt(dt*24.)))
def cut(data):
 fl=data['flux'];t=data['time'];x,y=float(data['x']),float(data['y']);dt=data['dt']
 assert fl.shape==(len(t),9,9)and 1.9<=x<=6.1 and 1.9<=y<=6.1
 ok=(data['quality']==0)&np.isfinite(t)&np.isfinite(fl).all(axis=(1,2))
 fl=fl[ok].astype('d');t=t[ok];i,j=np.indices((9,9));u=j-x;v=i-y
 r2=u*u+v*v
 profile=np.exp(-.5*r2/.78**2)
 # Solve for amplitude and local sky plane for every cadence.
 A=np.array([profile,np.ones_like(profile),u,v]).reshape(4,-1).T
 weights=np.linalg.pinv(A)[0].reshape(9,9)
 gaussian=np.einsum('ijk,jk->i',fl,weights)
 w=np.exp(-.5*r2/.88**2)*(r2<=2.6**2)
 aperture=np.einsum('ijk,jk->i',fl,w)-np.median(fl[:,r2>=3.6**2],axis=1)*w.sum()
 return np.rec.fromarrays([t.astype('<f8'),gaussian.astype('<f4'),aperture.astype('<f4')],names='time,g,a')
def trial_models(r):
 u=np.array(r['draws']);assert u.shape==(1024,5)
 take=np.floor((np.arange(N-1)+.5)*len(u)/(N-1)).astype(int)
 return np.vstack([[r[x]for x in ['period','epoch','dur','ing']],u[take,:4]])
def templates(visit,models,sg):
 t,y,dt,sigma=visit
 assert np.isfinite(t).all()and np.isfinite(y).all()and np.all(np.diff(t)>0.)and sigma>0 and len(t)==len(y)>30
 a,b,c=[np.ascontiguousarray(x,dtype=np.float64)for x in (t,y,models)]
 assert c.shape==(len(models),4)and np.all(c>0.)and np.all(c[:,3]<.5)
 o=np.empty((len(c),W,6),dtype=np.float64)
 lib().recur(a.ctypes.data,b.ctypes.data,len(a),dt,sigma,c.ctypes.data,len(c),W,sg,o.ctypes.data)
 assert np.all(np.isfinite(o))and np.all(o[:,:,1]>=0.)
 return o
def safe(a,b):
 return np.divide(a,np.sqrt(np.maximum(1.e-20,b)),out=np.zeros_like(a),where=b>1.e-20)
def gather(visits,models,sg):
 stack=[];scale=[]
 for sec in sorted(visits):
  x=templates(visits[sec],models,sg)
  mask=x[:,1:,1]>0;u=safe(x[:,1:,0],x[:,1:,1])[mask]
  beta=max(1.,float(mad(u)))if len(u)>=25 else 1.
  x[:,:,[0,1,3,4]]/=beta*beta
  stack.append(x);scale.append(beta)
 return np.stack(stack),scale
def combined(primary,models,sg,seed):
 assert len(models)==N and sg in (1,-1)
 if len(primary)<3:return dict(first_gate=False,invalid='fewer than three extracted sectors')
 joint,scale=gather(primary,models,sg)
 a=np.zeros((B+1,N));b=a.copy();nn=a.copy();ss=a.copy()
 rng=np.random.default_rng(seed)
 for u in joint:
  idx=np.r_[0,rng.integers(W,size=B)]
  a+=u[:,idx,0].T;b+=u[:,idx,1].T;nn+=u[:,idx,2].T;ss+=(u[:,idx,2]>0).T
 ok=(nn>=3)&(ss>=3)
 if not ok[0].any():return dict(first_gate=False,invalid='fewer than three timing windows in separate sectors',max_sectors=int(ss[0].max()),max_events=int(nn[0].max()))
 z=safe(a,b)
 mx=np.where(ok,z,-np.inf).max(axis=1);neg=np.where(ok,-z,-np.inf).max(axis=1)
 j=int(np.argmax(np.where(ok[0],z[0],-np.inf)));peak=float(mx[0]);anchor=float(z[0,0]);avg=float(np.mean(z[0]))
 eligible=np.isfinite(mx[1:]);m=int(eligible.sum())
 one_tail=float((1+(mx[1:][eligible]>=peak).sum())/(m+1))
 two_tail=float((1+(np.maximum(mx,neg)[1:][eligible]>=peak).sum())/(m+1))
 co=joint[:,j,0];A,V=a[0,j],b[0,j]
 sectors=safe(co[:,0],co[:,1]);loo=safe(A-co[:,0],V-co[:,1]);drop=safe(A-co[:,3],V-co[:,4])
 pass0=(peak>=5.1 and avg>=3. and one_tail<=.0015 and m>=2048 and loo.min()>=3.4 and drop.min()>=3.4 and np.sum(sectors>0)>=3 and peak>neg[0])
 return dict(first_gate=bool(pass0),score=peak,anchor=anchor,posterior_average=avg,index=j,fit=models[j].tolist(),ppm=float(A/V),error=float(1./np.sqrt(V)),events=int(nn[0,j]),sectors=int(ss[0,j]),positive=int(np.sum(sectors>0)),negative_peak=float(neg[0]),loo=float(loo.min()),single_event_drop=float(drop.min()),one_tail=one_tail,two_tail=two_tail,n_null=m,max_null=float(np.max(mx[1:][eligible]))if m else None,normal_64_bound=float(min(1.,N*.5*math.erfc(peak/np.sqrt(2.)))),per_sector=[dict(sec=int(sec),scale=scale[i],z=float(sectors[i]),events=int(co[i,2]),largest_time=float(co[i,5]),loo=float(loo[i])) for i,sec in enumerate(sorted(primary))],scores=z[0].tolist(),covered=ok[0].tolist())
def auxiliary(secondary,models,sg,res):
 if 'index'not in res or len(secondary)<3:return dict(pass_gate=False,reason='insufficient coverage')
 j=res['index'];u,scale=gather(secondary,models[j:j+1],sg)
 x=u[:,0,0];a,b,nev=x[:,:3].sum(axis=0)
 if b<=0:return dict(pass_gate=False,reason='no useful support')
 z=float(a/np.sqrt(b))
 return dict(z=z,ppm=float(a/b),events=int(nev),scale=scale,pass_gate=bool(z>=3. and (x[:,1]>0).sum()>=3))
def measure(primary,secondary,models,sg,seed):
 r=combined(primary,models,sg,seed);q=auxiliary(secondary,models,sg,r)
 return dict(main=r,second=q,pass_gate=bool(r['first_gate']and q['pass_gate']))
