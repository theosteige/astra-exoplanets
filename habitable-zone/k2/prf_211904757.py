"""Localize the K2 difference signal relative to the out-of-event target image.

Use the official Kepler PRFs as a spatial-interpolation model. All precision
estimates condition on the chosen detrending, covariance and transit clock.
"""
from difference_211904757 import *
from scipy.optimize import minimize
from scipy.spatial import Delaunay
from scipy.ndimage import map_coordinates
@lru_cache()
def field(c):
 f=prf(c);a=frame(c)
 with fits.open(f,memmap=False)as h:
  coords=np.array([[u.header['CRVAL1P'],u.header['CRVAL2P']]for u in h[1:6]])
  images=np.array([u.data.astype(float)for u in h[1:6]])
  scale=h[1].header['CDELT1P'];assert abs(scale-.02)<1.e-6
 tri=Delaunay(coords);s=tri.find_simplex([a.det])[0];assert s>=0
 b=tri.transform[s,:2]@(a.det-tri.transform[s,2]);weights=np.r_[b,1.-sum(b)]
 coeff=tri.simplices[s];data=np.einsum('i,ijk->jk',weights,images[coeff])
 data=np.nan_to_num(data)
 data/=data.sum()*scale**2
 source=json.loads(f.with_suffix('.fits.json').read_bytes())
 return data,dict(camp=c,detx=a.det[0],dety=a.det[1],weights=' '.join(f'{i+1}:{w:.8f}'for i,w in zip(coeff,weights)),
                  url=source['url'],sha256=source['sha256'])
def image(c,position):
 a=frame(c);data,_=field(c)
 coords=(a.grid-np.asarray(position)[...,None,:])*50.+(data.shape[0]-1.)*.5
 points=np.moveaxis(coords[...,::-1],-1,0)
 return map_coordinates(data,points,order=1,mode='constant',prefilter=False)
def calibrate(z):
 a=z.cam;start=a.ref+z.meanpos;ref=z.ref/z.tot
 def res(pos):
  y=image(a.c,pos)
  return (y/y.sum()-ref)/np.sqrt(np.maximum(ref,.004))
 opt=least_squares(res,start,bounds=(start-1.,start+1.),max_nfev=200)
 center=opt.x
 z.ind=np.linalg.inv(a.mat);z.loc=center
 f=image(a.c,center);z.norm=f.sum()
 z.relerr=float(np.linalg.norm(f/z.norm-ref)/np.linalg.norm(ref))
 z.start=start
 return dict(camp=a.c,cycle=z.j,refx=start[0],refy=start[1],fitx=center[0],fity=center[1],
             mismatch=z.relerr,empirical_windows=len(z.bank))
def precision(z,shrinkage=0.):
 C=(1.-shrinkage)*z.C+shrinkage*np.diag(np.diag(z.C))
 w=np.linalg.inv(C)
 # Project a spatially uniform sky residual at every event.
 u=w.sum(0);return w-np.outer(u,u)/u.sum()
def prediction(z,sky):
 offset=np.asarray(sky)@z.ind.T
 return image(z.cam.c,z.loc+offset)*z.tot/z.norm
def local(blocks,shrinkage=0.,nboot=2048):
 rng=np.random.default_rng(211904757)
 normal=np.zeros((3,3));vector=np.zeros(3);noise=np.zeros((nboot,3))
 per=[]
 for z in blocks:
  w=precision(z,shrinkage)
  p=prediction(z,np.array([[.10,0.],[-.10,0.],[0.,.10],[0.,-.10]]))
  # The local derivative is official PRF-based. The reference is empirical.
  X=np.column_stack([z.ref,(p[0]-p[1])/.20,(p[2]-p[3])/.20])
  q=X.T@w
  normal+=q@X;vector+=q@z.delta
  which=rng.integers(0,len(z.bank),size=nboot)
  noise+=z.bank[which]@q.T
  per.append(dict(camp=z.cam.c,cycle=z.j,estimate_ppm=1.e6*(q@z.delta)[0]/(q@X)[0,0],
                  error_ppm=1.e6/(q@X)[0,0]**.5,empirical_ppm=1.e6*mad(z.bank@q[0])/(q@X)[0,0]))
 inv=np.linalg.inv(normal);coeff=inv@vector
 base=vector[0]/normal[0,0];se=1./np.sqrt(normal[0,0])
 theta=coeff[1:]/coeff[0]
 jac=np.column_stack((-theta,np.eye(2)))/coeff[0]
 cov=jac@inv@jac.T
 # A centered injected signal provides an empirical coordinate noise scale.
 draw=noise@inv.T
 dx=draw[:,1:]/(base+draw[:,0])[:,None]
 quota=np.percentile(np.linalg.norm(dx,axis=1),95)
 spread=mad(noise[:,0]/normal[0,0])
 return dict(shrink=shrinkage,depth=base*1.e6,err=se*1.e6,z=base/se,empirical_err=spread*1.e6,
   east=theta[0],north=theta[1],r=np.linalg.norm(theta),sigma_east=np.sqrt(cov[0,0]),sigma_north=np.sqrt(cov[1,1]),
   correlation=cov[0,1]/np.sqrt(cov[0,0]*cov[1,1]),r95_axis=2.44775*np.sqrt(np.linalg.eigvalsh(cov).max()),
   empirical_r95=quota,delta_chisq=(vector@inv@vector-vector[0]**2/normal[0,0])),per
def nonlinear(blocks,shrinkage=.0):
 # Wide, unanchored official PRF grid, profiling the nonnegative common depth.
 pp=[precision(z,shrinkage)for z in blocks]
 def score(sky):
  A=B=0.
  for z,w in zip(blocks,pp):
   m=prediction(z,sky)
   B=B+m@(w@z.delta)
   A=A+np.einsum('...j,...j->...',m,m@w)
  return np.maximum(0.,B)**2/np.maximum(A,1.e-14)
 axis=np.arange(-12.,12.01,.5)
 xy=np.stack(np.meshgrid(axis,axis),axis=-1).reshape((-1,2))
 v=score(xy);peak=xy[np.argmax(v)]
 ans=minimize(lambda p:-score(p),peak,method='Nelder-Mead',options=dict(initial_simplex=np.vstack([peak,peak+[.1,0],peak+[0,.1]])))
 axis2=np.arange(-3.,3.01,.10)
 xy2=np.stack(np.meshgrid(axis2,axis2),axis=-1).reshape((-1,2))
 v2=score(xy2);xy=np.vstack((xy,xy2));v=np.r_[v,v2]
 x,y=ans.x;delta=-ans.fun-v;dist=np.linalg.norm(xy,axis=1)
 f=lambda q:float(np.min(delta[dist>=q]))
 return dict(shrink=shrinkage,east=x,north=y,r=np.hypot(x,y),z=np.sqrt(-ans.fun),target_delta=-ans.fun-score([0.,0.]),
             r95_max=max(dist[delta<=5.991],default=np.nan),outside_1as=f(1.),outside_2as=f(2.),outside_4as=f(4.),outside_8as=f(8.)),xy,delta
def run():
 blocks=collect()
 ref=[calibrate(z)for z in blocks]
 save(BASE/'prf_templates.csv',ref)
 save(BASE/'prf_sources.csv',[field(c)[1]for c in CYCLES])
 print('reference mismatches',[round(d['mismatch'],3)for d in ref],flush=True)
 rows=[];grid=[];allgrids={}
 for camp in [0,5,16,18]:
  w=[z for z in blocks if not camp or z.cam.c==camp]
  for sh in [0.,.15]:
   a,per=local(w,sh);rows.append(dict(camp=camp,**a))
   b,xy,d=nonlinear(w,sh);grid.append(dict(camp=camp,**b))
   print('camp',camp,'shrink',sh,'local',np.round([a[k]for k in ['depth','err','empirical_err','east','north','r95_axis','empirical_r95','delta_chisq']],3),
     'grid',np.round([b[k]for k in ['east','north','r95_max','target_delta','outside_4as']],3),flush=True)
   if camp==0 and sh==0.:save(BASE/'prf_events.csv',per)
   allgrids[f'dchi_{camp}_{int(sh*100)}']=d
 save(BASE/'prf_local.csv',rows);save(BASE/'prf_wide.csv',grid)
 p=BASE/'offset_grid.csv.gz';out=io.StringIO()
 np.savetxt(out,np.column_stack([xy]+list(allgrids.values())),delimiter=',',fmt='%.6f',
  header='east_arcsec,north_arcsec,'+','.join(allgrids),comments='')
 if p.exists():
  old=np.loadtxt(p,delimiter=',',skiprows=1)
  assert np.allclose(old,np.column_stack([xy]+list(allgrids.values())),rtol=1.e-5,atol=1.e-4)
 else:write(p,gzip.compress(out.getvalue().encode(),mtime=0))
if __name__=='__main__':run()
