"""Campaign 6 scene and pointing model for the EPIC 212563850 transit search."""
from optics_single import *
from functools import lru_cache
from types import SimpleNamespace
from scipy.spatial import cKDTree,Delaunay
from scipy.ndimage import map_coordinates
from scipy.optimize import least_squares
from optics_timing import save
from joint import shape,mad,phase,win,diagnostics,CAD
PIN='863214ec487cb267f1eef7be32d9fea657a9cbe34ccc9d0943077b81ed5c3e28'
clock=json.loads(PLAN.read_bytes())['clock']
T0,D0=float(clock['time']),float(clock['duration'])
INNER=(2389.751,14.311,1.96008/24)
@lru_cache()
def frame():
 d,h,ap,q=pixels(PIN)
 xy=np.array([x['xy']for x in q['positions']])
 y,x=np.indices(ap.shape)
 use=(ap>0)&(np.minimum(np.hypot(x-xy[0,0],y-xy[0,1]),np.hypot(x-xy[1,0],y-xy[1,1]))<3.5)
 grid=np.column_stack([x[use],y[use]]).astype(float)
 pos=np.column_stack([d['POS_CORR1'],d['POS_CORR2']]).astype(float)
 time=d['TIME'].astype(float);flags=d['QUALITY'].astype(int);flux=d['FLUX'][:,use].astype(float);err=d['FLUX_ERR'][:,use].astype(float)
 keep=(flags&1130799)==0
 keep&=np.isfinite(time)&np.isfinite(flux).all(axis=1)&np.isfinite(err).all(axis=1)&np.isfinite(pos).all(axis=1)&(np.abs(pos)<3.).all(axis=1)
 mat=3600.*np.diag([h['CDELT1'],h['CDELT2']])@np.array([[h['PC1_1'],h['PC1_2']],[h['PC2_1'],h['PC2_2']]])
 origin=np.array([h['CRVAL1P'],h['CRVAL2P']])
 return SimpleNamespace(t=time[keep],cad=d['CADENCENO'][keep].astype(int),g=grid,x=pos[keep],f=flux[keep],err=err[keep],q=flags[keep],xy=xy,origin=origin,sky=mat,mask=(ap[use]&2)>0,meta=q)
@lru_cache()
def field():
 a=frame();m=a.meta
 name=f"kplr{m['module']:02d}.{m['output']}_2011265_prf.fits"
 url='https://archive.stsci.edu/missions/kepler/fpc/prf/'+name
 path=Path('instrument')/name;b=get(path,url)
 assert b.startswith(b'SIMPLE')
 with fits.open(io.BytesIO(b),memmap=False)as h:
  coords=np.array([[u.header['CRVAL1P'],u.header['CRVAL2P']]for u in h[1:6]])
  stack=np.array([u.data.astype(float)for u in h[1:6]])
  scale=h[1].header['CDELT1P'];assert abs(scale-.02)<1.e-6
 det=a.origin+a.xy[0]
 tri=Delaunay(coords);s=tri.find_simplex([det])[0];assert s>=0
 u=tri.transform[s,:2]@(det-tri.transform[s,2]);weights=np.r_[u,1.-sum(u)]
 idx=tri.simplices[s];raw=np.einsum('i,ijk->jk',weights,stack[idx]);raw=np.nan_to_num(raw)
 raw/=raw.sum()*scale**2
 meta=dict(url=url,sha256=sha(b),size=len(b),det=det.tolist(),idx=idx.tolist(),weights=weights.tolist())
 f=F/'prf.json'
 if f.is_file():assert json.loads(f.read_bytes())['sha256']==meta['sha256']
 else:write(f,(json.dumps(meta,indent=2)+'\n').encode())
 return raw

def image(xy):
 a=frame();z=field()
 indx=(a.g-np.asarray(xy)[...,None,:])*50.+(z.shape[0]-1.)*.5
 return map_coordinates(z,np.moveaxis(indx[...,::-1],-1,0),order=1,mode='constant',prefilter=False)
if __name__=='__main__':
 a=frame();print(a.t.shape,a.g.shape,a.xy,a.origin,np.median(a.x,axis=0),a.sky,flush=True)
 print(field().shape)

def local_model(n=72,scale=.085,span=18.,degree=3,withhold=None):
 a=frame();m=np.median(a.x,axis=0)
 # The first coordinate is approximately along spacecraft roll.
 uv=(a.x-m)@np.linalg.eigh(np.cov(a.x.T))[1][:,::-1]
 p=np.column_stack([a.t/span,uv/scale])
 fit=(abs(phase(a.t,INNER[1],INNER[0]))>.125)&(abs(a.t-T0)>.28)
 if withhold is not None:
  for center in withhold:fit&=abs(a.t-center)>.28
 j=np.flatnonzero(fit);tree=cKDTree(p[j]);model=np.empty_like(a.f);leverage=np.zeros(len(p))
 for k in range(0,len(p),64):
  ix=np.arange(k,min(k+64,len(p)))
  d,h=tree.query(p[ix],k=n+48,workers=1);h=j[h]
  d[abs(a.t[h]-a.t[ix,None])<=.28]=np.inf
  order=np.argsort(d,axis=1)[:,:n];h=np.take_along_axis(h,order,axis=1);d=np.take_along_axis(d,order,axis=1);assert np.isfinite(d).all()
  dt,u,v=np.moveaxis(p[h]-p[ix,None,:],2,0)
  basis=[np.ones_like(u),dt,u,v,u*u,u*v,v*v]
  pri=[1.e-9,1.e-3,.0001,.0001,.005,.005,.005]
  if degree>=3:basis.extend([u**3,dt*u]);pri.extend([.01,.01])
  if degree>=4:basis.extend([u**4,v*u*u,dt*v]);pri.extend([.02,.01,.01])
  X=np.stack(basis,axis=2)
  w0=np.exp(-1.5*(d/d[:,-1,None])**2);w=w0
  flux=a.f[h]
  summed=flux[:,:,a.mask].sum(axis=-1);mu=np.median(summed,axis=1);res=summed-mu[:,None]
  for _ in range(4):
   B=(w[:,:,None]*X).swapaxes(1,2)
   A=B@X+np.diag(pri)
   pred=np.linalg.solve(A,(B@res[:,:,None]))
   noise=res-(X@pred)[:,:,0]
   sd=np.maximum(.8,np.median(abs(noise),axis=1)*1.4826)
   w=w0/(1.+(noise/(3.5*sd[:,None]))**4)
  inv=np.linalg.inv(A);co=(inv[:,0,None,:]@B)[:,0,:]
  model[ix]=(co[:,None,:]@flux)[:,0,:]
  leverage[ix]=np.sum(co**2,axis=1)
 return model,leverage

def project(center,duration,model,degree=1,bound=3.,strict=False,ingress=.13):
 a=frame();dt=a.t-center
 keep=(abs(dt)<max(.22,bound*duration))
 if strict:keep&=a.q==0
 if abs(center-T0)>.3:keep&=abs(a.t-T0)>.18
 if abs(phase(center,INNER[1],INNER[0]))>.16:keep&=abs(phase(a.t,INNER[1],INNER[0]))>.11
 h=shape(dt[keep],duration,ingress);X=np.vander(dt[keep],degree+1,increasing=True)
 if h.sum()*CAD/duration<.46 or min(sum(dt[keep]<-.55*duration),sum(dt[keep]>.55*duration))<4:return
 w=h-X@np.linalg.lstsq(X,h,rcond=None)[0];w/=w@h
 resid=a.f-model
 z=-w@resid[keep];base=(w*h)@model[keep]
 return SimpleNamespace(center=center,D=duration,loss=z,base=base,w=w,h=h,idx=np.flatnonzero(keep),pos=(w*h)@a.x[keep])

def calibrate(v):
 a=frame();p0=a.xy[0]+v.pos;diff=a.xy[1]-a.xy[0]
 def residual(z):
  c=z[:2];loss=z[2]*image(c)+z[3]*image(c+diff)+z[4]
  return (loss-v.base)/np.sqrt(np.maximum(40.,v.base))
 start=np.r_[p0,73500.,14000.,0.]
 scale=[.1,.1,1.e4,2.e3,5.]
 u=least_squares(residual,start,x_scale=scale,max_nfev=100)
 v.xy=np.stack([u.x[:2],u.x[:2]+diff]);v.flux=u.x[2:4];v.sky=u.x[4]
 v.prf=image(v.xy)
 return np.linalg.norm(u.fun),u.x

def initial():
 a=frame();m,l=local_model()
 print('observed',a.t[0],a.t[-1],np.max(l[abs(a.t-T0)<.12]))
 for t,d in [(T0,D0)]+[(INNER[0]+j*INNER[1],INNER[2])for j in range(6)]:
  v=project(t,d,m)
  if v is None:continue
  err,z=calibrate(v)
  print('t',round(t,4),'xy',np.round(z[:2],3),'flux',np.round(z[2:4]),'fit',round(err,3))
  for subset in (a.mask,np.ones(len(a.g),bool)):
   f=v.loss[subset];print('loss',round(f.sum(),2),'depth',round(1.e6*f.sum()/v.base[subset].sum()),'center',np.round(f@a.g[subset]/f.sum(),2))
  print('fit',np.round(np.linalg.lstsq(np.column_stack((v.prf.T,np.ones(len(v.loss)))),v.loss,rcond=None)[0],2))
  if t==T0:
   for i in np.argsort(-v.base)[:12]:print(*map(int,a.g[i]),round(v.base[i]),round(v.loss[i],1),np.round(v.prf[:,i],3))
