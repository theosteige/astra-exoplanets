"""Posterior predictive comparison under a fixed working covariance. No timing search on verification data."""
from family import center,D
import math,json
import numpy as np
from scipy.special import logsumexp,ndtr,ndtri
from filtering import mask,residual,shape,LC,mad
import verify_score as v
def fixed_noise():
 from discovery import loaded
 from phase560 import case
 k,_,u=case()
 table={}
 for m,t,s,p in loaded(k):
  keep=np.ones(len(t),bool)
  for P,E,h in mask(k):keep&=np.abs(residual(t,P,E))>2*h
  keep&=np.abs(residual(t,u['P'],u['E']))>2*u['d']
  q,t,y,sd=v.quarter(m,t[keep],s[keep],p[keep])
  table[q]=sd.tolist()
 rates={str(q):dict(medians=np.median(np.array([x for key,x in table.items()if key%4==q]),axis=0).tolist(),quarters=[key for key in table if key%4==q])for q in range(4)}
 noise=dict(quarter_sd=table,by_roll=rates,inflation=1.25)
 (D/'noise560.json').write_text(json.dumps(noise,indent=1)+'\n')
 for q in range(4): print('D predicted noise',q,rates[str(q)])
def predict(obj,curves,depth_count=21,jitter_count=7):
 """Review both signs, conditioning on sampled times and fixed per-roll scale. Depth is common to all events."""
 pred=obj['prediction'];p,e,d=pred['nominal'];samples=np.asarray(pred['sample'])
 cond=np.asarray(pred['depth_conditional']);u,tau=cond.T
 assert np.all(tau>0.)and len(cond)==len(samples)
 probs=(np.arange(depth_count)+.5)/depth_count
 # Positive-depth truncated normal with per-draw D location and width.
 cdf=ndtr(-u[:,None]/tau[:,None])
 depth=u[:,None]+tau[:,None]*ndtri(np.clip(cdf+(1.-cdf)*probs[None,:],1.e-12,1.-1.e-12))
 assert np.all(np.isfinite(depth))and np.all(depth>=0.)
 dz,jw=np.polynomial.hermite.hermgauss(jitter_count)
 delta=np.sqrt(2.)*dz*pred['jitter_minutes']/1440.;jw/=np.sum(jw)
 if obj['KIC']:noise=json.loads((D/'noise560.json').read_text())
 bank=[];ev=[]
 for m,t,s,P in v.selected(obj,curves):
  if len(t)<100 or min(np.median(s),np.median(P))<=0:continue
  q=m['q'];crowd=np.clip(m.get('CROWDSAP')or 1.,.15,1.)
  y=np.column_stack([1.e6*(1.-P/np.median(P)),1.e6*(1.-s/np.median(s))/crowd])
  scale=np.asarray(noise['by_roll'][str(q%4)]['medians'])*noise['inflation'] if obj['KIC']else np.array([310.,310.])
  for n in range(math.floor((t[0]-e)/p)-1,math.ceil((t[-1]-e)/p)+2):
   at=center(pred,n);subset=abs(t-at)<4.8*d
   if sum(subset)<max(12,.55*9.6*d/LC):continue
   x=(t[subset]-at)/d
   if min(sum(x<-.8),sum(x>.8))<3 or sum(abs(x)<.65)<2:continue
   Q=np.linalg.qr(np.column_stack([np.ones_like(x),x,x*x]),mode='reduced')[0]
   val=y[subset];val=val-Q@(Q.T@val)
   dt=np.array([center(pred,n,j)-at for j in samples])
   # Shared clock draws retain their correlations across all events. Additional timing jitter is independent.
   shape2=np.zeros((len(samples),jitter_count,len(x)))
   arg=d*x[None,None,:]-dt[:,None,None]-delta[None,:,None]
   grid=np.linspace(-2.2*d,2.2*d,2201)
   for dur in np.unique(samples[:,2]):
    w=samples[:,2]==dur
    shape2[w]=np.interp(arg[w],grid,shape(grid,dur),left=0.,right=0.)
   h=shape2-(shape2@Q)@Q.T
   J=np.sum(h*h,axis=-1)
   L=(h@val)
   A=depth[:,:,None]
   # axes are [sign, channel, clock, common depth]. Marginalize individual jitter inside each event.
   pieces=[]
   for sign in (1.,-1.):
    chunk=[]
    for col in range(2):
     kernel=(A*(sign*L[:,None,:,col]-.5*A*J[:,None,:]))/scale[col]**2
     chunk.append(logsumexp(kernel+np.log(jw)[None,None,:],axis=-1))
    pieces.append(chunk)
   bank.append(np.asarray(pieces))
   ev.append(dict(q=int(q),n=int(n),points=len(x),noise=scale.tolist()))
 if not bank:return dict(events=ev,count=0,covered=False)
 def integrate(arr):
  return logsumexp(arr,axis=(-2,-1))-math.log(len(samples)*depth_count)
 total=np.sum(np.array(bank),axis=0);ratio=integrate(total)
 drop=np.array([integrate(total-y)for y in bank])
 result=dict(events=ev,count=len(ev),covered=len(ev)>=3 and len({z['q']for z in ev})>=2,clock_samples=len(samples),depth_bins=depth_count,jitter_bins=jitter_count)
 for ix,k in enumerate(('dimming','brightening')):
  result[k]=dict(PDC=float(ratio[ix,0]),SAP=float(ratio[ix,1]),PDC_min_drop=float(np.min(drop[:,ix,0])),PDC_max_drop=float(np.max(drop[:,ix,0])))
 return result
if __name__=='__main__':fixed_noise()
