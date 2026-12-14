"""Test the source of the C6 signal with quiet, inverted and injected controls."""
from optics_prf import *
from scipy.optimize import minimize

def bank(m,d,degree=1,bound=3.,strict=False,step=.105):
 a=frame();windows=[]
 for u in np.arange(a.t[0]+.40,a.t[-1]-.40,step):
  if abs(u-T0)<1.0 or abs(phase(u,INNER[1],INNER[0]))<.33:continue
  v=project(u,d,m,degree=degree,bound=bound,strict=strict)
  if v is not None:windows.append(v)
 return windows

def covariance(windows,shrink=.15):
 X=np.stack([v.loss for v in windows])
 z=X-np.median(X,axis=0);sd=1.4826*np.median(abs(z),axis=0)
 u=np.minimum(np.maximum(z,-6.*sd),6.*sd)
 cov=u.T@u/len(u)
 return (1.-shrink)*cov+shrink*np.diag(np.diag(cov))+np.eye(X.shape[1])*1.e-8

def scene(v,m):
 a=frame();norm,pos=calibrate(v)
 # Use the actual pointing trajectory, including any variation during the event.
 x=a.x[v.idx]-v.pos
 p=image(v.xy[None,:,:]+x[:,None,:])
 h=v.w*v.h
 ref=p*v.flux[None,:,None]
 share=ref/np.maximum(ref.sum(axis=1)[:,None,:],.01)
 empirical=share*np.maximum(0.,m[v.idx]-v.sky)[:,None,:]
 total=empirical.sum(axis=2)
 temp=empirical/np.maximum(1.,total[:,:,None])
 v.true=np.einsum('i,ijk->jk',h,temp)
 v.official=np.einsum('i,ijk->jk',h,p)
 v.ap_flux=np.asarray([np.sum(v.true[k,a.mask])*v.flux[k]for k in range(2)])
 v.track=x

def stats(v,m,cov,loss=None,free=True,empirical=False):
 if not hasattr(v,'official'):scene(v,m)
 a=frame();P=v.true if empirical else v.official
 g=v.loss if loss is None else loss
 Q=np.linalg.inv(cov);u=Q.sum(axis=0);W=Q-np.outer(u,u)/u.sum()
 R=P@W@P.T;C=np.linalg.inv(R);D=C@P@W@g;z=(P@W@g)/np.sqrt(np.diag(R))
 var=1.e6*np.sqrt(np.diag(C))/v.flux;dep=1.e6*D/v.flux
 key=dict(center=v.center,depth_primary=dep[0],depth_secondary=dep[1],err_primary=var[0],err_secondary=var[1],
   z_primary=z[0],z_secondary=z[1],dchi2=max(z[0],0.)**2-max(z[1],0.)**2,
   depth_mission=1.e6*g[a.mask].sum()/v.base[a.mask].sum(),depth_all=1.e6*g.sum()/v.base.sum(),
   dilution=v.base[a.mask].sum()/v.ap_flux[0])
 if free:
  # Linearized center with two PRF gradients measured at the current pointing.
  if not hasattr(v,'deriv'):
   b=np.vstack((.02*np.eye(2),-.02*np.eye(2)))
   p=image(v.xy[0]+v.track[:,None,:]+b[None,:,:])
   v.deriv=np.einsum('i,ijk->jk',v.h*v.w,(p[:,:2]-p[:,2:])/.04)
  H=np.vstack([P[0],v.deriv])
  G=np.linalg.inv(H@W@H.T)
  d=G@H@W@g;shift=a.sky@d[1:]/d[0]
  key.update(east=shift[0],north=shift[1],sep=np.linalg.norm(shift))
 return key

def run():
 a=frame();model,lv=local_model()
 v=project(T0,D0,model);b=bank(model,D0);C=covariance(b)
 answer=stats(v,model,C);print('Single',answer,flush=True)
 rows=[];quiet=[];tests=[];inner=[]
 # Condition on a motion fit that excludes the event. The control regressions
 # exclude disjoint synthetic event intervals, keeping those values out of training.
 grid=np.linspace(a.t[0]+1.,a.t[-1]-1.,68)
 grid=grid[(abs(phase(grid,INNER[1],INNER[0]))>.55)&(abs(grid-T0)>1.)]
 for j in range(5):
  centers=grid[j::5];mock,leverage=local_model(withhold=centers)
  for center in centers:
   q=project(center,D0,mock)
   if not q:continue
   hi=max(leverage[q.idx][q.h>.1])
   scene(q,mock)
   for kind,i in [('quiet',-1),('primary',0),('secondary',1),('primary_bright',2),('secondary_bright',3)]:
    # Equal total lost flux for both sources. This tests the observed event scale,
    # including a diluted eclipse on the companion.
    change=0. if i<0 else (1 if i<2 else -1)*v.flux[0]*.001*q.true[i%2]
    g=q.loss+change
    z=stats(q,mock,C,loss=g)
    rows.append(dict(kind=kind,max_leverage=hi,**z))
  print('batch',j,len(rows),flush=True)
 save(F/'injections.csv',rows)
 for q in b:
  z=stats(q,model,C,free=False)
  quiet.append(dict(max_leverage=np.max(lv[q.idx][q.h>.1]),**z))
 save(F/'quiet.csv',quiet)
 for n,scale,span,order in [(72,.085,18.,3),(48,.060,10.,2),(96,.140,24.,3),(120,.10,14.,4)]:
  m,lev=local_model(n,scale,span,order)
  for degree,bound,strict in [(1,3.,False),(2,2.85,False),(1,4.,False),(1,3.,True)]:
   v0=project(T0,D0,m,degree,bound,strict)
   w=bank(m,D0,degree,bound,strict,step=.17)
   for shrink in [.05,.15,.50,1.]:
    cov=covariance(w,shrink)
    for empirical in [True,False]:
     z=stats(v0,m,cov,empirical=empirical)
     tests.append(dict(neighbors=n,scale=scale,span=span,order=order,degree=degree,bound=bound,strict=strict,shrink=shrink,empirical=empirical,nquiet=len(w),**z))
  cov=covariance(bank(m,INNER[2]))
  for k in range(6):
   q=project(INNER[0]+k*INNER[1],INNER[2],m)
   if q is None:continue
   ref=stats(q,m,cov)
   inner.append(dict(order=order,n=n,cycle=k,max_leverage=max(lev[q.idx][q.h>.1]),**ref))
 save(F/'stress.csv',tests);save(F/'inner.csv',inner)
 save(F/'nominal.csv',[answer])
 print('Nquiet',len(quiet),flush=True)
 for tag in ['quiet','primary','secondary','primary_bright','secondary_bright']:
  vals=[q for q in rows if q['kind']==tag]
  print(tag,len(vals),'median(zA,zB)',np.round([np.median([x[k]for x in vals])for k in ('z_primary','z_secondary')],2),'A win',sum(abs(x['z_primary'])>abs(x['z_secondary'])for x in vals),flush=True)
if __name__=='__main__':run()
