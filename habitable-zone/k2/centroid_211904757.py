"""Aperture-centroid check using other stars on the very same exposures.

The primary scene localization uses difference images. This independent
diagnostic asks how much of the measured astrometric shift also appears on
other stars in the same K2 detector channel. Inputs from any comparison star
are never taken from the target aperture. Fits exclude the event itself.
"""
from detector_211904757 import *
from scipy.linalg import block_diag
from collections import defaultdict
import warnings

def reg_design(x,t,center,degree=4):
 # Center and scale to reduce cancellation in polynomial terms.
 h=(x-np.median(x,axis=0))/np.maximum(np.std(x,axis=0),.001)
 return np.column_stack([np.ones(len(x)),t-center,h,h[:,0]*h[:,1]]+[h**k for k in range(2,degree+1)])
def detrend(X,f,safe):
 keep=safe&np.isfinite(f).all(axis=1)
 res=np.full_like(f,np.nan)
 if keep.sum()<max(120,.65*sum(safe)):return res
 # Place no outlier threshold on the in-event positions.
 b=np.linalg.lstsq(X[keep],f[keep],rcond=None)[0]
 return 1000.*(f-X@b)
def influence(z,key,depth):
 # Derivative of the centroid response to a 1-arcsec offset in either
 # direction for a loss of depth ppm. The loss is evaluated for the
 # actual sequence of positions, including its cadence weights.
 a=z.cam;ap=a.ap[key];g=a.grid[ap]
 idx=np.searchsorted(a.nos,z.tag)
 p=z.loc+a.x[idx]-z.meanpos
 sky=np.array([[.1,0.],[-.1,0.],[0.,.1],[0.,-.1]])
 model=image(a.c,p)
 F=model[:,ap];cen=F@g/F.sum(1)[:,None]
 G=image(a.c,p[:,None,:]+(sky@z.ind.T)[None,:,:])[:,:,ap]
 out=F[:,None,:]-depth*1.e-6*z.h[:,None,None]*G
 xy=out@g/out.sum(2)[:,:,None]
 shift=np.einsum('i,ijk->jk',1000.*z.cw,xy-cen[:,None,:])
 return np.column_stack([shift[0]-shift[1],shift[2]-shift[3]])/.2
def bank(z,key,degree=4):
 a=z.cam;cam=a.c
 lo,C,ids=controls(cam);use=abs(a.t-z.tc)<5.5
 t=a.t[use];cads=a.nos[use];x=a.x[use]
 arm=abs(t-z.tc)>.17
 X=reg_design(x,t,z.tc,degree)
 ap=a.ap[key];F=a.F[use][:,ap];r=F@a.grid[ap]/F.sum(1)[:,None]
 stars=C[:,2:4,cads-lo].transpose(0,2,1)
 target=detrend(X,r,arm)
 ctrl=np.array([detrend(X,y,arm)for y in stars])
 offsets=z.tag-z.tag[np.argmin(abs(z.rel))]
 shift=cads[:,None]+offsets[None,:]
 j=np.minimum(np.searchsorted(cads,shift),len(cads)-1)
 ok=(cads[j]==shift).all(1)
 good=arm[j].all(1)&ok
 k=np.searchsorted(cads,z.tag)[None,:]
 assert np.array_equal(cads[k[0]],z.tag)
 loc=np.concatenate((k,j[good]))
 measure=np.einsum('i,kid->kd',z.cw,target[loc])
 obs=np.einsum('i,lkid->lkd',z.cw,ctrl[:,loc])
 assert np.sum(np.isfinite(obs[:,0,0]))>=16
 valid=np.sum(np.isfinite(obs[:,:,0]),axis=0)>=16
 assert valid[0]and sum(valid)>20
 return measure[valid],obs[:,valid],np.array(ids),np.r_[0,cads[good]-z.tag[np.argmin(abs(z.rel))]][valid]
def estimate(z,key,degree=4):
 t,u,ids,shift=bank(z,key,degree)
 jac=influence(z,key,1000.)
 groups={'raw':None,'median':np.ones(len(u),bool),'half_A':np.arange(len(u))%2==0,'half_B':np.arange(len(u))%2==1}
 results=[];samples=[]
 for label,m in groups.items():
  if m is None:ref=np.zeros_like(t)
  else:
   with warnings.catch_warnings():
    warnings.simplefilter('ignore',RuntimeWarning)
    ref=np.nanmedian(u[m],axis=0)
  offsets=t-ref
  ok=np.isfinite(offsets).all(1);assert ok[0]
  off=offsets[1:][ok[1:]]
  med=np.median(off,axis=0);sig=np.array([mad(y)for y in off.T])
  # Use a covariance floor and a bounded reference sample to keep flares
  # from dominating the weights. Keep every finite offset for the ranks.
  raw=np.clip(off-med,-4.*sig,4.*sig)
  cov=np.cov(raw.T);cov=.90*cov+.10*np.diag(np.diag(cov))+np.eye(2)*.04**2
  val=offsets[0]-med
  inv=np.linalg.inv(cov);maha=val@inv@val
  scores=np.einsum('ij,ij->i',(off-med)@inv,off-med)
  rank=(1.+sum(scores>=maha))/(1.+len(off))
  record=dict(camp=z.cam.c,cycle=z.j,aperture=key,degree=degree,model=label,n_comparison=int(np.isfinite(u[m,0,0]).sum())if m is not None else 0,n_shift=len(off),
    target_x=t[0,0],target_y=t[0,1],reference_x=ref[0,0],reference_y=ref[0,1],offmed_x=med[0],offmed_y=med[1],
    residual_x=val[0],residual_y=val[1],noise_x=np.sqrt(cov[0,0]),noise_y=np.sqrt(cov[1,1]),
    dx_dE=jac[0,0],dx_dN=jac[0,1],dy_dE=jac[1,0],dy_dN=jac[1,1],dchi2=maha,rank=rank)
  results.append((record,jac,inv,val,off-med))
  if key=='pipeline'and degree==4 and label=='median':
   for e,r in zip(ids,u[:,0,:]):
    if np.all(np.isfinite(r)):samples.append(dict(camp=z.cam.c,cycle=z.j,epic=e,residual_x=r[0],residual_y=r[1]))
 return results,samples
def combine(group,seed):
 rng=np.random.default_rng(seed)
 A=np.zeros((2,2));b=np.zeros(2);null=np.zeros((4096,2))
 for r,J,inv,obs,off in group:
  H=J.T@inv;A+=H@J;b+=H@obs
  null+=off[rng.integers(0,len(off),size=len(null))]@H.T
 V=np.linalg.inv(A);theta=V@b;ref=null@V.T
 dchi=b@theta;reference=np.einsum('ij,ij->i',null,ref)
 p=(1.+sum(reference>=dchi))/(1.+len(null))
 return dict(n=len(group),east=theta[0],north=theta[1],r=np.linalg.norm(theta),se_e=np.sqrt(V[0,0]),se_n=np.sqrt(V[1,1]),
  cov_en=V[0,1],emp_r95=np.percentile(np.linalg.norm(ref,axis=1),95),dchi=dchi,boot_rank=p)
def run():
 blocks=collect()
 for z in blocks:calibrate(z)
 rows=[];samples=[];summary=[];omit=[]
 for k,degree in [('pipeline',4),('pipeline',3),('pipeline',2),('1.67',4),('2.35',4)]:
  grid=defaultdict(list)
  for z in blocks:
   group,ref=estimate(z,k,degree);samples+=ref
   for s in group:
    r=s[0];rows.append(r);grid[r['model']].append(s)
    if r['model']=='median'and k=='pipeline'and degree==4:
     print('event',r['cycle'],np.round([r[key]for key in 'target_x reference_x target_y reference_y residual_x noise_x rank'.split()],3),flush=True)
  for label,allrows in grid.items():
   for c in [0]+list(CYCLES):
    group=[s for s in allrows if not c or s[0]['camp']==c]
    v=combine(group,E+c)
    row=dict(aperture=k,degree=degree,model=label,camp=c,**v)
    summary.append(row)
    if degree==4 and k=='pipeline':
     if c in (0,16):print(label,c,np.round([row[key]for key in 'east north se_e se_n emp_r95 dchi boot_rank'.split()],3),flush=True)
     if label=='median':
      for j in range(len(group)):
       sub=group[:j]+group[j+1:]
       omit.append(dict(camp=c,omit=group[j][0]['cycle'],**combine(sub,E+c+j+1)))
 for file,arr in [('events',rows),('comparison',samples),('estimates',summary),('omit',omit)]:
  save(DEST/('centroid_'+file+'.csv'),arr)
if __name__=='__main__':run()
