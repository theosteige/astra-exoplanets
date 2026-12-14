"""C6-only pixel and motion model for the single EPIC 212621588 event."""
from functools import lru_cache
from types import SimpleNamespace
from astropy.io import fits
from astropy.wcs import WCS,FITSFixedWarning
from astropy.time import Time
from scipy.spatial import cKDTree,Delaunay
from scipy.ndimage import map_coordinates
from scipy.optimize import least_squares
import numpy as np
import json,io,gzip,warnings
from pathlib import Path
from single588_plan import OUT,E,C,DOC,sha,stamp,sample,address,pin
from acquire import A,session,write
from rank_k2 import stellar
from joint import shape,CAD,mad,win,diagnostics
from prep import get
from depth_stress import save
HASH='a9769d6d1ac2023f4b4711898c1b8c844dd95ebeecc5ada0feccd8e89981e243'
clock=json.loads(DOC.read_bytes())['clock']
T0,D0=clock['time'],clock['duration']
F=OUT
@lru_cache()
def frame():
 m=json.loads(DOC.read_bytes())
 if sha(DOC.read_bytes())!=HASH or m['url']!=address(E,6,'tpf')or sample()[E].train!=(6,)or sample()[E].test!=(17,):raise ValueError('invalid pixel assignment')
 for f,h in m['files'].items():assert sha(Path(f).read_bytes())==h
 path=A/'isolated'/f'{E}_c06_tpf.fits.gz';receipt=path.with_suffix('.gz.json')
 if not receipt.exists():
  with session().get(m['url'],stream=True,timeout=(12,60))as z:
   z.raise_for_status();b=z.raw.read(22000001)
  if not b.startswith(b'\x1f\x8b')or len(b)>22000000:raise ValueError('stamp payload')
  write(path,b)
  write(receipt,(json.dumps(dict(url=m['url'],sha256=sha(b),size=len(b),utc=stamp(),lock=HASH))+'\n').encode())
 q=json.loads(receipt.read_bytes())
 if q['sha256']!=sha(path.read_bytes())or q['url']!=m['url']or q['lock']!=HASH:raise ValueError('different source')
 with fits.open(path,memmap=False)as f:
  a,b,h=f[0].header,f[1].header,f[2].header
  assert int(a['KEPLERID'])==E and int(a['CAMPAIGN'])==6 and b['TIMESYS']=='TDB'and b['BJDREFI']==2454833
  d=f[1].data.copy();ap=f[2].data.copy()
  year=Time(np.nanmedian(d['TIME'])+2454833.,format='jd',scale='tdb').jyear
  with warnings.catch_warnings():
   warnings.simplefilter('ignore',FITSFixedWarning);w=WCS(h,naxis=2)
  st=stellar()[E];ra,dec,pra,pdec=map(float,[st[k]for k in ['ra','dec','pmRA','pmDEC']])
  coord=(ra+pra*(year-2000.)/(3.6e6*np.cos(np.deg2rad(dec))),dec+pdec*(year-2000.)/3.6e6)
  xy=w.all_world2pix([coord],0)[0]
  q.update(epoch=float(year),sky=coord,xy=xy.tolist(),module=int(a['MODULE']),output=int(a['OUTPUT']),channel=int(a['CHANNEL']))
  target=F/'pixel_input.json'
  if not target.is_file():write(target,(json.dumps(q,indent=2)+'\n').encode())
  else:assert json.loads(target.read_bytes())['sha256']==q['sha256']
 y,x=np.indices(ap.shape)
 use=(ap>0)&(np.hypot(x-xy[0],y-xy[1])<4.1)
 grid=np.column_stack([x[use],y[use]]).astype(float)
 pos=np.column_stack([d['POS_CORR1'],d['POS_CORR2']]).astype(float)
 t=d['TIME'].astype(float);flags=d['QUALITY'].astype(int);flux=d['FLUX'][:,use].astype(float);err=d['FLUX_ERR'][:,use].astype(float)
 keep=((flags&1130799)==0)&np.isfinite(t)&np.isfinite(flux).all(axis=1)&np.isfinite(err).all(axis=1)&np.isfinite(pos).all(axis=1)&(np.abs(pos)<3.).all(axis=1)
 mat=3600.*np.diag([h['CDELT1'],h['CDELT2']])@np.array([[h['PC1_1'],h['PC1_2']],[h['PC2_1'],h['PC2_2']]])
 origin=np.array([h['CRVAL1P'],h['CRVAL2P']])
 return SimpleNamespace(t=t[keep],cad=d['CADENCENO'][keep].astype(int),g=grid,x=pos[keep],f=flux[keep],err=err[keep],q=flags[keep],xy=xy[None,:],origin=origin,sky=mat,mask=(ap[use]&2)>0,meta=q,all=d,use=use,accepted=keep)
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
def local_model(n=72,scale=.085,span=18.,degree=3,withhold=None):
 a=frame();m=np.median(a.x,axis=0)
 # The first coordinate is approximately along spacecraft roll.
 uv=(a.x-m)@np.linalg.eigh(np.cov(a.x.T))[1][:,::-1]
 p=np.column_stack([a.t/span,uv/scale])
 fit=abs(a.t-T0)>.28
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

def project(center,duration,model,degree=1,bound=3.,strict=False,ingress=.13,omit=None):
 a=frame();dt=a.t-center
 keep=(abs(dt)<max(.22,bound*duration))
 if strict:keep&=a.q==0
 if abs(center-T0)>.3:keep&=abs(a.t-T0)>.18
 if omit is not None:keep[omit]=False
 h=shape(dt[keep],duration,ingress);X=np.vander(dt[keep],degree+1,increasing=True)
 if h.sum()*CAD/duration<.46 or min(sum(dt[keep]<-.55*duration),sum(dt[keep]>.55*duration))<4:return
 w=h-X@np.linalg.lstsq(X,h,rcond=None)[0];w/=w@h
 resid=a.f-model
 z=-w@resid[keep];base=(w*h)@model[keep]
 return SimpleNamespace(center=center,D=duration,loss=z,base=base,w=w,h=h,idx=np.flatnonzero(keep),pos=(w*h)@a.x[keep])

