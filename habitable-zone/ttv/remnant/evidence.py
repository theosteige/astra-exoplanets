"""Discovery diagnostics only. Neither p-values nor inferred planetary posteriors."""
from filtering import *
from engine import times,centers
from discovery import allocation,H,load,atomic
from design import rows
import json,sys,io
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
def observations(data,cand,wide=3.2,degree=2,sparse=False):
 p,e,d,sg=[cand[j]for j in ('P','E','d','sign')]
 result=[]
 for meta,t,y,s,err,a,b,u,v in data:
  sd=max(3.,mad(np.diff(s)[np.diff(t)<1.1*LC])/np.sqrt(2.))
  for n in range(int(np.floor((t[0]-e)/p))-1,int(np.ceil((t[-1]-e)/p))+2):
   center=float(times(cand,n));wide=max(wide,6.2*LC/d)
   lo,hi=np.searchsorted(t,[center-wide*d,center+wide*d]);x=(t[lo:hi]-center)/d
   if len(x)<max(9,(.28 if sparse else .60)*(2*wide*d)/LC) or np.sum(x<-.65)<2 or np.sum(x>.65)<2:continue
   h=shape(x*d,d)
   if np.sum(h)<(.21 if sparse else .48)*d/LC:continue
   fit=estimate_at(x,sg*y[lo:hi],h,err,degree);alt=estimate_at(x,sg*s[lo:hi],h,sd,degree)
   if fit is None or alt is None:continue
   result.append(dict(q=meta['q'],n=n,t=center,depth=fit[0],error=fit[1],sap=alt[0],se=alt[1],signal=fit[0]/fit[1],cover=float(np.sum(h)*LC/d)))
 return result
def measure(events):
 if len(events)<2:return dict(events=len(events))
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
def safe(data,u):
 ev=observations(data,u);q=measure(ev)
 if len(ev)>=2:
  seasons=sorted(set(h['q']%4 for h in ev));q['seasons']=len(seasons)
  def group(ignore):
   ok=[h for h in ev if h['q']%4!=ignore]
   if not ok:return 0.
   return sum(h['depth']/h['error']**2 for h in ok)/math.sqrt(sum(h['error']**-2 for h in ok))
  q['loseason']=min(group(j)for j in seasons)
  q['best_q']=max(ev,key=lambda h:h['signal'])['q']
 return ev,q
def evaluate(data,k,r,u):
 ev,q=safe(data,u)
 intervals={int(v['q']):[float(v['start']),float(v['end'])]for v in rows(BASE/'calendar.csv')}
 projected=[]
 for x in r['test'].split():
  a,b=intervals[int(x)]
  for t in centers(u,a,b):
   if all(abs(residual(t,per,ep))>win+.35*u['d']for per,ep,win in mask(k)):projected.append((x,t))
 q['predicted_n']=len(projected);q['predicted_q']=len({x for x,t in projected})
 q['predicted_z']=float(q.get('nominal',0.))*math.sqrt(len(projected)/max(1,len(ev)))
 q['full_band']=float(r['all_lo'])<=u['P']<=float(r['all_hi'])
 P=u['P'];R=float(r['R']);M=float(r['M']);L=float(r['L'])
 transit_h=1.816*R*(P/M)**(1./3.);a=(M*(P/365.256)**2)**(1/3.)
 radius=109.076*R*float(r['Rscale'])*np.sqrt(max(q.get('mean',0.),0.)*1e-6)
 alerts=[]
 for per,epoch,win in mask(k):
  ratio=P/per
  for n in range(1,9):
   for m in [1,2,3,4]:
    if abs(ratio*m/n-1.)<max(.0012,1.5*max(win,u['d'])/1450.):alerts.append(per);break
 margin=min([abs(residual(t['t'],per,ep))/win for t in ev for per,ep,win in mask(k)]+[999.])
 return dict(**q,Rp=radius,S=L/a**2,dur_ratio=24.*u['d']/transit_h,amp_h=24.*math.hypot(u['A'],u['B']),margin=margin,alias=' '.join(map(str,sorted(set(alerts)))))
def run(root,dest):
 out=[];controls=[]
 for k,r in allocation()[0].items():
  p=root/'scan'/f'{k}.json'
  if not p.exists():continue
  s=load(p);assert s['KIC']==k and s['allocation']==H and load(root/'derived'/f'{k}.json')['array_sha256']==s['arrays']
  data=prepare(k,root/'derived',unmask=r['control']or False)
  if r['control']:
   m=s['truth'];ev,q=safe(data,m);_,b=safe(data,dict(m,sign=-1))
   controls.append(dict(KIC=k,label=r['control'],nominal=q,mirror=b,results={key:v for key,v in s.items()if key.startswith('rank_')}))
   continue
  for group in ['linear_dip','linear_bright','offset_dip','offset_bright','smooth_dip','smooth_bright']:
   for i,u in enumerate(s[group]):
    metric=evaluate(data,k,r,u)
    out.append(dict(KIC=k,group=group,idx=i,**{f'search_{c}'if c=='events'else c:v for c,v in u.items()},**metric))
 print('rows',len(out),'science',len(set(k['KIC']for k in out)),'controls',len(controls))
 fields=list(dict.fromkeys(n for v in out for n in v));mem=io.StringIO();wr=csv.DictWriter(mem,fieldnames=fields);wr.writeheader();wr.writerows(out)
 (root/(dest+'.csv.gz')).write_bytes(gzip.compress(mem.getvalue().encode(),mtime=0))
 (root/(dest+'_controls.json')).write_text(json.dumps(controls,allow_nan=False,indent=1)+'\n')
if __name__=='__main__':run(Path(sys.argv[1])if len(sys.argv)>1 else BASE,sys.argv[2] if len(sys.argv)>2 else 'evidence')
