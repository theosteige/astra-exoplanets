"""Fixed-clock forecast comparison. No I/O and no period optimization."""
from filtering import LC,shape,mad,mask,residual
from scipy.ndimage import median_filter
import numpy as np
from collections import defaultdict
from family import center
QTRIALS=8192
def quarter(z,t,s,p):
 if len(t)<100:return None
 if min(np.median(p),np.median(s))<=0.:return None
 crowd=np.clip(z['CROWDSAP']or 1.,.15,1.)
 y=np.vstack([1.e6*(1.-p/np.median(p)),1.e6*(1.-s/np.median(s))/crowd]).T
 delta=np.diff(y,axis=0)[np.diff(t)<1.07*LC]
 if len(delta)<80:return None
 sd=np.maximum(3.,[mad(z)/2**.5 for z in delta.T])
 med=median_filter(y,size=(3,1),mode='nearest')
 return z['q'],t,med+np.clip(y-med,-6.5*sd,6.5*sd),sd
def template(pred,n,integrated=True):
 p,e,d=pred['nominal'];x=np.linspace(-3.,3.,601)
 if not integrated:return x,shape(x*d,d)
 sm=np.asarray(pred['sample']);t=np.array([center(pred,n,v)for v in pred['sample']])-center(pred,n)
 b=np.zeros(len(x))
 for w in np.unique(sm[:,2]):
  delta=t[sm[:,2]==w]
  u=shape(x*d,w)
  b+=np.interp(x[None,:]-delta[:,None]/d,x,u,left=0.,right=0.).sum(axis=0)
 # A 30-minute Gaussian timing smoothing for the trial and 2 minutes for the anchor.
 from scipy.ndimage import gaussian_filter1d
 sigma=pred['jitter_minutes']/1440./d/(x[1]-x[0])
 return x,gaussian_filter1d(b/len(t),sigma,mode='constant')
def offsets(pred,trials=QTRIALS):
 p,e,d=pred['nominal']
 f=((np.arange(trials)+.5)/trials-.5)*p
 # Omit the central event and its trend-fitting region, and keep the secondary separate.
 return np.r_[0.,p*.5,f[abs(f)>5.5*d]]
def extract(t,y,centers,d,pattern,width,degree):
 # Bound memory per trial for large interpolated phase grids.
 if len(centers)>1750:
  values=[]
  for start in range(0,len(centers),1750):
   part=extract(t,y,centers[start:start+1750],d,pattern,width,degree)
   if part is None:continue
   values.append((part[0]+start,*part[1:]))
  if not values:return None
  return tuple(np.concatenate(v)for v in zip(*values))
 # Fit the fixed signal simultaneously with a local polynomial. Return the
 # projected numerator and information before local variance correction.
 j=np.searchsorted(t,centers-d*width)
 indices=j[:,None]+np.arange(int(np.ceil(2*d*width/(LC*.992)))+5)
 ix=np.minimum(indices,len(t)-1)
 x=(t[ix]-centers[:,None])/d
 ok=(indices<len(t))&(abs(x)<width)
 c=ok.sum(axis=1)
 X=np.where(ok,x,0.)
 mesh,H=pattern
 b=np.interp(X,mesh,H,left=0.,right=0.)*ok
 norm=np.trapezoid(H,mesh)*d/LC
 valid=(c>=max(9.,.6*(2*d*width)/LC))&(np.sum(X<-.65,axis=1)>=2)&(np.sum(X>.65,axis=1)>=2)&(b.sum(axis=1)>.52*norm)
 ids=np.flatnonzero(valid)
 if len(ids)==0:return None
 x=X[ids];f=y[ix[ids]];b=b[ids];q=ok[ids];c=c[ids]
 A=np.stack([x**i*q for i in range(degree+1)],axis=-1)
 data=np.concatenate([b[:,:,None],f],axis=-1)*q[:,:,None]
 At=np.swapaxes(A,1,2);G=At@A
 # Strict guard for numerical singularity. Normal sky sampling easily passes.
 det=np.linalg.det(G)
 if not np.isfinite(det).all()or np.any(det<=0):raise ValueError('degenerate baseline')
 res=data-A@np.linalg.solve(G,At@data)
 h=res[:,:,0];I=(h*h).sum(axis=1)
 N=(res[:,:,1:]*h[:,:,None]).sum(axis=1)
 error=res[:,:,1:]-h[:,:,None]*N[:,None,:]/np.maximum(I[:,None,None],1.e-12)
 sd=np.sqrt((error*error).sum(axis=1)/(c[:,None]-degree-2.))
 good=(I>.23)&(I>.14*norm)&np.all(np.isfinite(sd),axis=1)
 if not good.any():return None
 return ids[good],N[good],I[good],sd[good],c[good]
def phasebank(pred,quarters,integrated=True,width=3.15,degree=2,trials=QTRIALS):
 p,e,d=pred['nominal'];shift=offsets(pred,trials)
 width=max(width,6.3*LC/d)
 N=np.zeros((len(shift),2));I=np.zeros_like(N)
 count=np.zeros(len(shift),int);groups=np.zeros_like(count)
 main=[];scale_log=[];lookup={}
 for q,t,y,sd in quarters:
  pieces=[]
  lo=int(np.floor((t[0]-e)/p-.6));hi=int(np.ceil((t[-1]-e)/p+.6))
  for n in range(lo,hi+1):
   centers=center(pred,n)+shift
   sel=np.flatnonzero((centers>t[0])&(centers<t[-1]))
   if len(sel)==0:continue
   if n not in lookup:lookup[n]=template(pred,n,integrated)
   got=extract(t,y,centers[sel],d,lookup[n],width,degree)
   if got is None:continue
   ids,num,info,scatter,npt=got
   pieces.append((sel[ids],np.full(len(ids),n),num,info,scatter,npt))
  if not pieces:continue
  j,ns,num,info,scatter,npt=[np.concatenate(x)for x in zip(*pieces)]
  ref=j>=2
  if ref.sum()<120:continue
  typical=np.maximum(.8*sd,np.median(scatter[ref],axis=0))
  inflation=np.maximum(1.,scatter/(1.25*typical))
  zraw=num/np.sqrt(info[:,None])/inflation
  sigma=np.maximum(.75*sd,[mad(r)for r in zraw[ref].T])
  iv=1./(inflation*sigma)**2
  s=num*iv;w=info[:,None]*iv
  np.add.at(I,j,w);np.add.at(N,j,s)
  np.add.at(count,j,1);groups[np.unique(j)]+=1
  scale_log.append(dict(q=q,reference=int(sum(ref)),photometric=sd.tolist(),scale=sigma.tolist()))
  for ix in np.flatnonzero(j==0):
   main.append(dict(q=q,n=int(ns[ix]),time=center(pred,int(ns[ix])),samples=int(npt[ix]),numerator=s[ix].tolist(),information=w[ix].tolist(),local_noise=scatter[ix].tolist(),depth=(s[ix]/w[ix]).tolist(),signal=(s[ix]/np.sqrt(w[ix])).tolist()))
 return dict(N=N,I=I,count=count,groups=groups,events=main,noise=scale_log)
def summarize(bank,col=0,min_n=2,min_q=1):
 s=bank['N'][:,col];w=bank['I'][:,col]
 n,g=bank['count'],bank['groups']
 z=s/np.sqrt(np.maximum(w,1.e-30))
 use=(n>=min_n)&(g>=min_q)&(w>0);use[:2]=False
 null=z[use]
 out=dict(n=int(n[0]),quarters=int(g[0]),phase_draws=len(null),covered=bool(n[0]>=min_n and g[0]>=min_q and len(null)>=1150))
 if w[0]<=0:return out
 out.update(z=float(z[0]),depth=float(s[0]/w[0]),error=float(1./np.sqrt(w[0])),secondary_n=int(n[1]),secondary_z=float(z[1])if n[1]>=2 else None,signed_z=float(-z[0]))
 if len(null):
  out.update(p_phase=float((1+sum(null>=z[0]))/(1+len(null))),p_bright=float((1+sum(null<=-z[0]))/(1+len(null))),phase_median=float(np.median(null)),phase_mad=mad(null),percentiles=np.percentile(null,[.1,1.,5.,95.,99.,99.9]).tolist())
 ev=bank['events']
 def group(items):
  sm=sum(x['numerator'][col]for x in items);wt=sum(x['information'][col]for x in items)
  return dict(count=len(items),depth=float(sm/wt),error=float(1/np.sqrt(wt)),z=float(sm/np.sqrt(wt)))if wt>0 else dict(count=0)
 out['remove_event']=[group([y for y in ev if x['n']!=y['n']])for x in ev]
 out['remove_quarter']=[dict(q=q,**group([y for y in ev if q!=y['q']]))for q in sorted({x['q']for x in ev})]
 out['odd']=group([v for v in ev if v['n']%2]);out['even']=group([v for v in ev if not v['n']%2])
 a,b=out['odd'],out['even'];out['oddeven']=float((a['depth']-b['depth'])/np.hypot(a['error'],b['error']))if min(a['count'],b['count'])>=2 else None
 out['positive']=sum(x['numerator'][col]>0. for x in ev)
 return out
def selected(obj,curves):
 known=mask(obj['KIC'],obj['skip'])
 for z,t,s,p in curves:
  good=np.ones(len(t),bool)
  for p0,ep,halfwidth in known:good&=abs(residual(t,p0,ep))>halfwidth
  yield z,t[good],s[good],p[good]
def score(obj,curves,trials=QTRIALS,*,artificial=False):
 if not artificial:curves=selected(obj,curves)
 pred=obj['prediction'];minimum=obj['minimum']
 nmin,qmin=minimum['n'],minimum['q']
 clean=[quarter(*v)for v in curves];clean=[v for v in clean if v is not None]
 main=phasebank(pred,clean,trials=trials)
 def local(bank,col=0):return summarize(bank,col,nmin,qmin)
 a=local(main);b=local(main,1)
 point=local(phasebank(pred,clean,False,trials=trials))
 broad=local(phasebank(pred,clean,width=4.6,trials=trials))
 line=local(phasebank(pred,clean,width=3.15,degree=1,trials=trials))
 tests={};result=dict(primary=a,sap=b,point=point,broad=broad,line=line,events=main['events'],noise=main['noise'])
 if not a['covered']:
  result['status']='insufficient coverage'
  return result
 difference=abs(a['depth']-pred['mean'][3])/np.hypot(a['error'],pred['sd'][3])
 tests['integrated']=a['z']>=4.2
 # The default comparison is a diagnostic. The final tests use the same stricter thresholds on every clock.
 tests['phase']=a['p_phase']<=.002 and a['p_bright']<=.002
 tests['sap']=b['covered']and b.get('z',0.)>=2.5
 tests['point']=point['covered']and point.get('z',0.)>=3.
 tests['broad']=broad['covered']and broad.get('z',0.)>=2.5
 tests['line']=line['covered']and line.get('z',0.)>=1.5
 tests['depth']=bool(difference<=3.)
 tests['omission']=all(v.get('z',0.)>=1.8 for v in a['remove_event'])
 tests['quarter']=qmin==1 or all(v.get('z',0.)>=1.2 for v in a['remove_quarter'])
 tests['polarity']=a['positive']*2>=a['n']
 tests['parity']=a['oddeven']is None or abs(a['oddeven'])<3.5
 tests['secondary']=a['secondary_z']is None or abs(a['secondary_z'])<3.5
 result.update(depth_tension=float(difference),tests=tests,status='recovered for follow-up'if all(tests.values())else'not recovered')
 return result
