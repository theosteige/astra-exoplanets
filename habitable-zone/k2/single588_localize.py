"""Source localization by covariance-weighted difference images and injections."""
from single588_pixels import *
from scipy.stats import rankdata
def bank(m,d,degree=1,bound=3.5,strict=False,step=.105):
 a=frame();windows=[]
 for u in np.arange(a.t[0]+.55,a.t[-1]-.55,step):
  if abs(u-T0)<.85:continue
  v=project(u,d,m,degree=degree,bound=bound,strict=strict)
  if v is not None:windows.append(v)
 return windows
def covariance(windows,shrink=.15):
 X=np.stack([v.loss for v in windows]);z=X-np.median(X,axis=0);sd=1.4826*np.median(abs(z),axis=0)
 u=np.minimum(np.maximum(z,-6.*sd),6.*sd)
 cov=u.T@u/len(u)
 return (1.-shrink)*cov+shrink*np.diag(np.diag(cov))+np.eye(X.shape[1])*1.e-8

def scene(v,m):
 a=frame();t=v.w*v.h;dx=a.x[v.idx]-v.pos
 def at(x):return t@image(x+dx)
 def res(p):return (v.base-at(p[:2])*p[2]-p[3])/np.sqrt(np.maximum(40.,v.base))
 u=least_squares(res,np.r_[a.xy[0]+v.pos,v.base.sum(),0.],x_scale=[.15,.15,2.e3,2.],max_nfev=60)
 v.xy=u.x[:2];v.star=u.x[2];v.sky=u.x[3];v.prf=at(v.xy)
 v.emp= v.base-v.sky
 v.grad=np.stack([(at(v.xy+h)-at(v.xy-h))/.04 for h in (.02*np.eye(2))])
 v.track=dx
 v.err=float(np.linalg.norm(u.fun)/np.sqrt(len(v.base)))
 v.wcs=float(np.linalg.norm(v.xy-a.xy[0]-v.pos))
def stats(v,m,cov,emp=False,loss=None):
 a=frame()
 if not hasattr(v,'grad'):scene(v,m)
 g=v.loss if loss is None else loss
 B=np.linalg.inv(cov);u=B.sum(axis=0);W=B-np.outer(u,u)/u.sum()
 X=np.vstack([v.emp/v.star if emp else v.prf,v.grad]);t=X[0]
 sig=1./np.sqrt(t@W@t)
 dep=sig**2*t@W@g
 resid=g-dep*t
 G=np.linalg.inv(X@W@X.T);a0=G@X@W@g
 shift=a.sky@a0[1:]/a0[0]
 # The centroid of a faint source is nonlinear in the fitted depth.
 # Formal errors are only linearized indications. Use injected losses too.
 H=np.column_stack((-a0[1:]/a0[0],np.eye(2)))/a0[0]
 errors=np.sqrt(np.diag(a.sky@H@G@H.T@a.sky.T))
 return dict(center=v.center,response='empirical'if emp else'prf',east=shift[0],north=shift[1],separation=np.linalg.norm(shift),
   east_formal=errors[0],north_formal=errors[1],depth=1.e6*dep/v.star,depth_err=1.e6*sig/v.star,z=dep/sig,
   depth_mission=1.e6*g[a.mask].sum()/v.base[a.mask].sum(),depth_all=1.e6*g.sum()/v.base.sum(),residual_chi=resid@W@resid/(len(g)-2),
   wcs_offset_pix=v.wcs,scene_error=v.err,prf_flux=v.star,support=v.h.sum()*CAD/v.D)
def noisebank(m,lv,windows,cov,mid):
 a=frame();rows=[]
 for v in windows:
  t=mid.prf;U=np.linalg.inv(cov);u=U.sum(axis=0);W=U-np.outer(u,u)/u.sum()
  z=t@W@v.loss/np.sqrt(t@W@t)
  rows.append(dict(center=v.center,dx=v.pos[0],dy=v.pos[1],dist=np.linalg.norm(v.pos-mid.pos),z_nominal=z,
    depth_mission=1.e6*v.loss[a.mask].sum()/v.base[a.mask].sum(),depth_all=1.e6*v.loss.sum()/v.base.sum(),max_leverage=max(lv[v.idx][v.h>.1])))
 save(F/'quiet.csv',rows)
 x=np.array([r['z_nominal']for r in rows]);y=np.array([r['dist']for r in rows])
 print('Quiet windows',len(rows),'largest signed',round(x.max(),2),round(x.min(),2),'same phase',sum(y<.05),'max same phase',round(np.max(x[y<.05],initial=0.),2),flush=True)
def injected(m,lv,cov,mid):
 a=frame()
 # Use one time per interval independent of local depth. Include the
 # nominal event as a zero-injection comparison, never as a calibration time.
 raw=np.linspace(a.t[0]+.9,a.t[-1]-.9,104)
 grid=raw[abs(raw-T0)>.85]
 rows=[]
 for k in range(6):
  ctr=grid[k::6];mock,l=local_model(withhold=ctr)
  for tc in ctr:
   q=project(tc,D0,mock,bound=3.5,strict=True)
   if q is None:continue
   scene(q,mock)
   h=q.w*q.h
   for kind,pixel in [('quiet',np.zeros_like(q.base)),('star',q.emp),('inverted',-q.emp),
     ('off_x',q.star*(h@image(q.xy+q.track+[.62,0.]))),('off_y',q.star*(h@image(q.xy+q.track+[0.,.62])))]:
    for emp in (False,True):
     # Empirical injection uses the target pixel template estimated at
     # actual pointings, with the full synthetic event excluded from training.
     x=stats(q,mock,cov,emp,loss=q.loss+.00265*pixel)
     rows.append(dict(kind=kind,max_leverage=np.max(l[q.idx][q.h>.1]),dpos=np.linalg.norm(q.pos-mid.pos),**x))
 save(F/'injections.csv',rows)
 for kind in ('star','inverted','off_x','off_y'):
  it=[r for r in rows if r['kind']==kind and r['response']=='prf']
  a0=np.array([[r['east'],r['north'],r['separation'],r['depth']]for r in it])
  print(kind,len(it),'median and 95th',np.quantile(a0,[.5,.95],axis=0).round(3),flush=True)
def run():
 a=frame();m,l=local_model()
 v=project(T0,D0,m,bound=3.5,strict=True);w=bank(m,D0,bound=3.5,strict=True)
 cov=covariance(w);nom=[stats(v,m,cov,emp)for emp in (False,True)]
 print('Nominal',nom[0],flush=True)
 save(F/'nominal.csv',nom)
 pixels=[]
 for i,(x,y)in enumerate(a.g):
  pixels.append(dict(x=x,y=y,aperture=a.mask[i],flux=v.base[i],observed_loss=v.loss[i],std=np.sqrt(cov[i,i]),
   predicted_loss=.00265*v.star*v.prf[i],observed_template_loss=.00265*v.emp[i]))
 save(F/'scene.csv',pixels)
 noisebank(m,l,w,cov,v)
 injected(m,l,cov,v)
 stress=[];drops=[]
 for n,scale,span,order in [(72,.085,18.,3),(48,.06,10.,2),(96,.14,24.,3),(120,.10,14.,4)]:
  model,leverage=local_model(n,scale,span,order)
  for degree,bound,strict in [(1,3.5,True),(2,2.85,False),(2,4.,True),(1,4.8,False)]:
   u=project(T0,D0,model,degree,bound,strict)
   ws=bank(model,D0,degree,bound,strict,step=.18)
   for beta in (.05,.15,.50,1.):
    C0=covariance(ws,beta)
    for empirical in (True,False):
     stress.append(dict(neighbors=n,scale=scale,span=span,order=order,degree=degree,bound=bound,strict=strict,shrink=beta,nquiet=len(ws),**stats(u,model,C0,empirical)))
   if degree==1 and bound==3.5:
    for j in v.idx[v.h>.05]:
     z=project(T0,D0,model,degree,bound,strict,omit=j)
     if z is not None:drops.append(dict(omit_cadence=a.cad[j],neighbors=n,**stats(z,model,covariance(ws))))
 save(F/'stress.csv',stress);save(F/'drop.csv',drops)
 print('stress',len(stress),len(drops),flush=True)
if __name__=='__main__':run()
