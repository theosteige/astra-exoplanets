"""Discovery diagnostics only. Neither p-values nor inferred planetary posteriors."""
from detect import *
import math,gzip
def estimate_at(x,y,h,sd,degree=2):
 # Project all models against the same baseline. Reject isolated out-of-transit points.
 X=np.column_stack([x**i for i in range(degree+1)])
 ok=np.ones(len(x),bool)
 for iteration in range(2):
  beta=np.linalg.lstsq(X[ok],h[ok],rcond=None)[0]
  hx=h-X@beta
  info=hx[ok]@hx[ok]
  if info<.26 or not np.isfinite(info):return None
  depth=hx[ok]@y[ok]/info
  resid=y-depth*h
  resid-=X@np.linalg.lstsq(X[ok],resid[ok],rcond=None)[0]
  sig=max(sd*.90,mad(resid[ok]))
  if iteration==0:ok=(abs(resid)<4.9*sig)|(h>.01)
 err=sig/np.sqrt(info)
 return float(depth),float(err)
def observations(data,cand,wide=2.6,degree=2):
 p,e,d,sg=[cand[j]for j in ('P','E','d','sign')]
 result=[]
 for meta,t,y,s,err,a,b,u,v in data:
  sd=max(3.,mad(np.diff(s)[np.diff(t)<1.1*LC])/np.sqrt(2.))
  for n in range(int(np.ceil((t[0]-e)/p)),int(np.floor((t[-1]-e)/p))+1):
   center=e+n*p
   lo,hi=np.searchsorted(t,[center-wide*d,center+wide*d]);x=(t[lo:hi]-center)/d
   if len(x)<max(9,.6*(2*wide*d)/LC) or np.sum(x<-.65)<2 or np.sum(x>.65)<2:continue
   h=shape(x*d,d)
   if np.sum(h)<.48*d/LC:continue
   fit=estimate_at(x,sg*y[lo:hi],h,err,degree);alt=estimate_at(x,sg*s[lo:hi],h,sd,degree)
   if fit is None or alt is None:continue
   result.append(dict(q=meta['q'],n=n,t=center,depth=fit[0],error=fit[1],sap=alt[0],se=alt[1],signal=fit[0]/fit[1],cover=float(np.sum(h)*LC/d)))
 return result
def measure(events):
 if len(events)<3:return dict(events=len(events))
 q,n,y,err,s,se=np.array([[v[j]for v in events]for j in ['q','n','depth','error','sap','se']])
 w=1./err**2
 def agg(v,w,idx=None):
  if idx is not None:v,w=v[idx],w[idx]
  if w.sum()<=0:return 0.,1.e12,0.
  s=np.sum(v*w);return float(s/w.sum()),float(w.sum()**-.5),float(s/np.sqrt(w.sum()))
 depth,du,z=agg(y,w)
 sd,ser,sz=agg(s,1./se**2)
 odd,odde,_=agg(y,w,n%2==1);even,evene,_=agg(y,w,n%2==0)
 sig=(odd-even)/np.hypot(odde,evene)
 pos=(y>0).sum()
 den=y*w
 j=np.argmax(den)
 other=np.sqrt(np.maximum(w.sum()-w,1.e-18));loo=(den.sum()-den)/other
 groups=np.unique(q)
 leaveq=[float(agg(y,w,q!=g)[2])for g in groups]
 chi=float(np.sum(w*(y-depth)**2)/max(len(y)-1,1))
 return dict(events=len(events),quarters=len(groups),positive=int(pos),mean=depth,uncertainty=du,nominal=z,sap=sd,sap_unc=ser,sap_z=sz,oddeven=float(sig),odd=odd,even=even,max_share=float(den[j]/max(du**-1,den.sum())),loo=float(min(loo)),loq=min(leaveq),neff=float(w.sum()**2/(w@w)),chi=chi,safe_z=z/max(1.,chi**.5),median=float(np.median(y)),largest=float(max(np.abs(y)/err)))
def candidates(r,s,limit=24):
 for sign in ['dip','bright']:
  for i,u in enumerate(s[sign][:limit]):
   if i>=3 and u['rank']<5.65:break
   yield i+1,u
def analyze(v,s,data,prior):
 rows=[]
 for j,u in candidates(v,s):
  q=measure(observations(data,u))
  radius=109.076*float(v['R'])*np.sqrt(max(q.get('mean',0.),0.)*1e-6)
  a=float(v['venus']or v['pmin']);b=float(v['mars']or v['pmax'])
  alias=next((p for p in prior if any(abs(u['P']/(p*k)-1)<.001 for k in [1/5,1/4,1/3,.5,2/3,1,1.5,2,3,4,5])),None)
  rows.append(dict(KIC=s['KIC'],index=s['index'],category=v['category'],choice=j,rank=u['rank'],sign=u['sign'],P=u['P'],E=u['E'],hours=24*u['d'],z=u['z'],leave_z=u['loo'],raw=u['raw'],depth=u['depth'],rawerr=u['error'],expected=u['n'],rp=float(radius),outer_ratio=u['P']/b,inner_ratio=u['P']/a,in_band=a<=u['P']<=b,tce=alias,**q))
 return rows
def run_all(source,dest,start,end,disk=None):
 r,_=allocation();rows=[];prior=load(BASE/'local.json')['dr25']['tce'];s0=time.monotonic()
 for k,v in r.items():
  if not start<=int(v['index'])<=end:continue
  scan=source/f'{k}.json'
  if not scan.exists():continue
  s=load(scan);assert s['allocation']==H
  data=prepare(k,disk)
  rows+=analyze(v,s,data,prior.get(str(k),[]))
  if int(v['index'])%20==0:print(v['index'],len(rows),round(time.monotonic()-s0,1),flush=True)
 if not rows:raise ValueError('no discovery results')
 fields=list(dict.fromkeys(n for v in rows for n in v))
 import io
 raw=io.StringIO();f=csv.DictWriter(raw,fieldnames=fields);f.writeheader();f.writerows(rows)
 dest.write_bytes(gzip.compress(raw.getvalue().encode(),mtime=0))
 print('Recorded',len(rows),digest(dest),flush=True)
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--source',type=Path,default=BASE/'scan');p.add_argument('--out',type=Path,default=BASE/'evidence.csv.gz')
 p.add_argument('--start',type=int,default=1);p.add_argument('--end',type=int,default=220);p.add_argument('--disk',type=Path)
 a=p.parse_args();run_all(a.source,a.out,a.start,a.end,a.disk)
