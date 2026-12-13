"""Motion- and rotation-conditioned K2 difference images for EPIC 212609826.

These are diagnostics of the discovery data. The pointing coordinates come from
the archive, never from the instantaneous target photocentre.
"""
from ephemeris_k2 import *
from stellar_stress import design
from fetch_prf import prf
from scipy.ndimage import map_coordinates
from scipy.optimize import least_squares,minimize
# The first diagnostic in the parent directory exposed one finite but absurd
# C6 position correction (approximately minus the full detector coordinate).
# The corrected analysis is kept separate, including the same off-phase probes.
RADS=[1.67,2.35,3.35]
BASE=BASE/'camera'
@lru_cache()
def frame(c):
 v,h,ap,head,meta=pixels(c)
 xx,yy=np.meshgrid(np.arange(ap.shape[1]),np.arange(ap.shape[0]))
 cen=np.array([h['CRPIX1']-1.,h['CRPIX2']-1.])
 rad=np.hypot(xx-cen[0],yy-cen[1]);include=(ap>0)&(rad<3.6)
 grid=np.column_stack((xx[include],yy[include]));r=rad[include]
 m=(v['QUALITY'].astype(int)&1130799)==0
 for name in ['TIME','POS_CORR1','POS_CORR2']:m&=np.isfinite(v[name])
 m&=(abs(v['POS_CORR1'])<3.)&(abs(v['POS_CORR2'])<3.)
 m&=np.isfinite(v['FLUX'][:,include]).all(axis=1)&np.isfinite(v['FLUX_ERR'][:,include]).all(axis=1)
 F=v['FLUX'][m][:,include].astype(float)
 err=v['FLUX_ERR'][m][:,include].astype(float)
 pos=np.column_stack([v['POS_CORR1'][m],v['POS_CORR2'][m]]).astype(float)
 t=v['TIME'][m].astype(float)
 mat=3600.*np.diag([h['CDELT1'],h['CDELT2']])@np.array([[h['PC1_1'],h['PC1_2']],[h['PC2_1'],h['PC2_2']]])
 det=np.array([h['CRVAL1P'],h['CRVAL2P']])+cen
 support={'pipeline':(ap[include]&2)>0,**{str(d):r<d for d in RADS}}
 return SimpleNamespace(c=c,t=t,grid=grid,ref=cen,det=det,F=F,err=err,x=pos,ap=support,r=r,nos=v['CADENCENO'][m],mat=mat)
def regression(a,center,prot,ephem,radius=5.5,nharm=5):
 select=abs(a.t-center)<radius
 x=a.t[select];F=a.F[select];E=a.err[select]
 safe=(abs(phase(x,ephem[1],ephem[0]))>.17)&(abs(x-center)>.17)
 dx=a.x[select]-np.median(a.x[select][safe],axis=0)
 rot=np.linalg.eigh(dx[safe].T@dx[safe])[1]
 uv=dx@rot;uv=uv/np.maximum(.001,np.std(uv[safe],axis=0))
 u,b=uv.T
 p=design(x,center,prot,nharm)
 # Low-order exposure-position and orientation terms. Include cross terms
 # with the strongest stellar harmonics for flux-dependent aperture loss.
 coeff=np.column_stack([p,u,b,b*b,b**3,b**4,u*b,u*u,(x-center)*b,b[:,None]*p[:,2:4],b[:,None]*p[:,2+nharm:4+nharm]])
 old=safe&(abs(b)<4.5)&(abs(u)<5.)
 kernel=(1.-((x-center)/radius)**2)**2
 weight=kernel*old;alpha=weight.copy()
 key=a.ap['2.35'];sigma=np.sqrt((E[:,key]**2).sum(axis=1))
 for step in range(6):
  r=coeff.T*alpha;N=r@coeff
  Q=np.linalg.solve(N+1.e-7*np.eye(len(N)),r)
  M=coeff@(Q@F);R=F-M
  err=R[:,key].sum(1)
  sky=mad(err[old]);sx=max(1.e-5,sky)
  fn=np.maximum(1.e-6,np.median(abs(R[old]-np.median(R[old],axis=0)),axis=0)*1.4826)
  pchip=np.sqrt(np.mean(np.minimum((R/fn)**2,70.),axis=1))
  wt=1./(1.+(err/(3.7*sx))**4)/(1.+(pchip/2.9)**4)
  alpha=weight*wt
 hat=np.sum(coeff*Q.T,axis=1)
 press=R/np.maximum(.5,1.-hat)[:,None]
 # Weighted out-of-window residual covariance, including bias from pointing,
 # with a small positive diagonal noise regularizer.
 w=alpha/alpha.sum()
 cov=press.T@(w[:,None]*press)
 cov+=np.diag(.075*np.median(E[old]**2,axis=0)) + np.eye(F.shape[1])*1e-7
 pool=old&(wt>.46)&(kernel>.02)
 leverage=np.einsum('ij,ij->i',coeff,coeff@np.linalg.inv(N+1.e-7*np.eye(len(N))))
 return SimpleNamespace(t=x,flux=F,model=M,res=R,pool=pool,press=press,cov=cov,sig=sx,leverage=leverage,
  norm_sigma=np.median(sigma),pos=a.x[select],cadence=a.nos[select],weight=alpha,uv=uv,apres=err)
def window(a,v,c,ephem,degree=1,clip=3.5):
 x=v.t-c
 keep=abs(x)<.16
 if clip:keep&=(v.apres<clip*v.sig)
 h=shape(x[keep],ephem[2],ephem[3])
 q=h.copy()
 if degree>=0:
  b=np.vander(x[keep]/.16,degree+1,increasing=True)
  q-=b@np.linalg.lstsq(b,h,rcond=None)[0]
 if h.sum()<.35 or q@h<.09:raise ValueError('inadequate support')
 w=q/(q@h)
 deficit=-w@v.res[keep]
 ref=(w*h)@v.model[keep]
 total=ref.sum()
 C=v.cov*(w@w)
 # Preserve the temporal ordering of residuals in the reference bank. Do not
 # reuse the withheld candidate window in empirical error checks.
 loc=v.cadence.astype(int)
 dt=loc[keep]-loc[np.argmin(abs(x))]
 if len(np.unique(loc))<len(loc):raise ValueError('cadence alias')
 idx=np.searchsorted(loc,dt[None,:]+loc[:,None]);idx=np.minimum(idx,len(loc)-1)
 use=(loc[idx]==dt[None,:]+loc[:,None])&v.pool[idx]
 valid=use.all(axis=1)
 bank=-np.einsum('ijm,j->im',v.press[idx[valid]],w)
 # A sparse window can have few gap-free analogues. Retain that count.
 noise=[]
 for key,ap in a.ap.items():
  mass=ref[ap].sum();d=deficit[ap].sum();sigma=np.sqrt(ap@C@ap)
  robust=mad(bank[:,ap].sum(1))if len(bank)>3 else -1.
  noise.append(dict(aperture=key,npix=int(ap.sum()),ref_flux=mass,delta=d,err_flux=sigma,depth=d/mass*1.e6,err=sigma/mass*1.e6,
                    z=d/sigma,empirical=robust/mass*1.e6,n_empirical=len(bank)))
 meanpos=(w*h)@v.pos[keep]
 return SimpleNamespace(cam=a,tc=c,ref=ref,tot=total,delta=deficit,C=C,bank=bank,noise=noise,meanpos=meanpos,
  cw=w,tag=v.cadence[keep],h=h,rel=x[keep],coverage=h.sum()*CAD/ephem[2])
def collect(degree=1,radius=5.5,clip=3.5,nharm=5):
 mid=np.median(drawtable(),axis=0)
 blocks=[]
 for c,js in CYCLES.items():
  a=frame(c)
  t,y,v=lc(c,'PDC');p=rotperiod(t,y,mid)
  for j in js:
   center=mid[0]+mid[1]*j
   k=regression(a,center,p,mid,radius,nharm)
   z=window(a,k,center,mid,degree,clip);z.j=int(j);blocks.append(z)
 return blocks
def export(blocks):
 rows=[];maps=[];inputs=[]
 for z in blocks:
  c=z.cam.c
  rows.extend(dict(camp=c,cycle=z.j,center=z.tc,coverage=z.coverage,**u)for u in z.noise)
  for cadence,w,f,t in zip(z.tag,z.cw,z.h,z.rel):
   inputs.append(dict(camp=c,cycle=z.j,cadence=cadence,delta_hr=t*24.,shape=f,weight=w))
  for i,(x,y)in enumerate(z.cam.grid):
   maps.append(dict(camp=c,cycle=z.j,x=x,y=y,reference=z.ref[i],deficit=z.delta[i],error=np.sqrt(z.C[i,i])))
 save(BASE/'raw_apertures.csv',rows);save(BASE/'pixel_differences.csv',maps);save(BASE/'pixel_weights.csv',inputs)
 summary=[]
 for name in ['pipeline','1.67','2.35','3.35']:
  for c in [0,6,17]:
   sel=[v for v in rows if v['aperture']==name and (not c or v['camp']==c)]
   u=weighted(sel);summary.append(dict(camp=c,aperture=name,**u))
   print(name,c,'z',round(u['z'],2),'depth',round(u['depth']),'err',round(u['err']),'LOO',round(u['drop'],2),
         'events',[round(x['z'],1)for x in sel],flush=True)
 save(BASE/'raw_summary.csv',summary)
if __name__=='__main__':export(collect())
