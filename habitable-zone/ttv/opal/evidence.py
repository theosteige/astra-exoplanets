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
def observations(data,cand,wide=3.2,degree=2):
 p,e,d,sg=[cand[j]for j in ('P','E','d','sign')]
 result=[]
 for meta,t,y,s,err,a,b,u,v in data:
  sd=max(3.,mad(np.diff(s)[np.diff(t)<1.1*LC])/np.sqrt(2.))
  for n in range(int(np.ceil((t[0]-e)/p)),int(np.floor((t[-1]-e)/p))+1):
   center=e+n*p;wide=max(wide,6.2*LC/d)
   lo,hi=np.searchsorted(t,[center-wide*d,center+wide*d]);x=(t[lo:hi]-center)/d
   if len(x)<max(9,.6*(2*wide*d)/LC) or np.sum(x<-.65)<2 or np.sum(x>.65)<2:continue
   h=shape(x*d,d)
   if np.sum(h)<.48*d/LC:continue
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
from design import rows
import os,io,statistics
from discovery import loaded
def matched(v,u,span,report):
 # Aliases and known-clock proximity, including coincidences with large period uncertainty
 candidates=[]
 for w in report:
  p,t0,d=[float(w['tce_'+key])for key in ('period','time0bk','duration')];d/=24.
  for h in [1/8,1/7,1/6,1/5,1/4,1/3,.5,2/3,3/4,1.,4/3,1.5,2,3,4,5,6,7,8]:
   if abs(u['P']/p/h-1.)>=max(.0012,1.5*max(d,u['d'])/span):continue
   candidates.append((p,h,float(abs(residual(u['E'],min(u['P'],p),t0))*24)))
 if not candidates:return {}
 p,h,dt=min(candidates,key=lambda r:r[2])
 return dict(tce=p,harmonic=h,tce_delta_h=dt)
def evaluate(data,k,r,s,prior):
 for tag in ['dip','bright']:
  for j,u in enumerate(s[tag]):
   if j>=24 and u['rank']<4.84:continue
   ev=observations(data,u)
   q=measure(ev)
   if len(ev)>=2:
    seasons=sorted(set(h['q']%4 for h in ev));q['seasons']=len(seasons)
    def grouped(ignore):
     ok=[h for h in ev if h['q']%4!=ignore]
     if not ok:return 0.
     return sum(h['depth']/h['error']**2 for h in ok)/math.sqrt(sum(h['error']**-2 for h in ok))
    q['loseason']=min(grouped(y)for y in seasons)
    q['best_q']=max(ev,key=lambda h:h['signal'])['q']
   intervals={int(y['q']):[float(y['start']),float(y['end'])]for y in rows(BASE/'calendar.csv')}
   projected=[]
   for x in r['test'].split():
    a,b=intervals[int(x)]
    for n in range(math.ceil((a-u['E'])/u['P']),1+math.floor((b-u['E'])/u['P'])):
     t=n*u['P']+u['E']
     if all(abs(residual(t,per,ep))>win+.35*u['d']for per,ep,win in mask(k)):projected.append((x,n))
   q['predicted_n']=len(projected);q['predicted_q']=len({x for x,n in projected})
   q['predicted_z']=float(q.get('nominal',0.))*math.sqrt(len(projected)/max(1,len(ev)))
   q['full_band']=float(r['inmax'])<=u['P']<=float(r['outmin'])
   P=u['P'];p0=float(r['P']);po=float(r['End']);R=float(r['R']);M=float(r['M']);L=float(r['L'])
   transit_h=1.8149*R*(P/M)**(1./3.);a=(M*(P/365.256)**2)**(1/3.)
   radius=109.076*R*np.sqrt(max(q.get('mean',0.),0.)*1e-6)
   prior_info=matched(r,u,s['span'],prior)
   yield dict(KIC=k,index=int(r['index']),choice=j+1,sign=u['sign'],P=P,E=u['E'],hours=u['d']*24.,rp=radius,dur_rt=u['d']*24./transit_h,inner=P/p0,outer=P/po,in_zone=p0<=P<=po,irr=L/a**2,rank=u['rank'],z=u['z'],leave_z=u['loo'],expected=u['n'],fast_depth=u['depth'],**prior_info,**q)
def allrows(root,dest='evidence.csv.gz',upto=40):
 rv=allocation()[0]
 alerts=rows(BASE/'tce.csv')
 out=[];seen=[]
 for k,v in rv.items():
  if int(v['index'])>upto:continue
  p=root/f'scan/{k}.json'
  if not p.exists():continue
  s=load(p);r=load(root/f'derived/{k}.json')
  assert s['KIC']==k and s['allocation']==H and r['array_sha256']==s['arrays']
  data=prepare(k,root/'derived')
  prior=[z for z in alerts if int(z['kepid'])==k]
  out.extend(evaluate(data,k,v,s,prior));seen.append(k)
 if not out:raise RuntimeError('No science rows')
 fields=list(dict.fromkeys(n for v in out for n in v))
 buf=io.StringIO();wr=csv.DictWriter(buf,fieldnames=fields);wr.writeheader();wr.writerows(out)
 (root/dest).write_bytes(gzip.compress(buf.getvalue().encode(),mtime=0))
 print('Evidence',len(seen),len(out),digest(root/dest))
 return out
def tier(q):
 # Signs here refer to the polarity of a matched template, not an assumed astrophysical cause.
 n=q.get('events',0);k=int(q['KIC'])
 if not q['in_zone'] or not .3<=q['dur_rt']<=1.55 or n<2 or not 0.<q['rp']<=2.8:return ''
 if k!=10273058 and q['quarters']<2:return ''
 if k!=5615394 and q.get('predicted_n',0)<2:return ''
 if abs(q['oddeven'])>3.5 or q['median']<=0 or q['sap_z']<3.:return ''
 if n==2:return 'pair'if q['loo']>=4. and q['nominal']>=6. and q['sap_z']>=4. else ''
 if q['nominal']>=5.5 and q['loo']>=3.2 and q['sap_z']>=3.3:return 'main'
 if q['nominal']>=4.8 and q['loo']>=2.55:return 'weak'
 return ''
def criterion(q):
 return .37*q['rank']+.24*min(q['safe_z'],q['sap_z'])+.27*q['loo']+.12*q['loq']
def report(out):
 for sign in [1,-1]:
  print('sign',sign,'strong ranks',[(threshold,len(set(q['KIC']for q in out if q['sign']==sign and q['rank']>=threshold and q['in_zone'])))for threshold in (5.,5.5,6.,6.5,7.)])
  keep=[q for q in out if q['sign']==sign and tier(q)]
  print('survivors',Counter(tier(q)for q in keep))
  fmt=lambda r:' '.join(str(round(float(r[q]),3))for q in 'index KIC choice P hours rp dur_rt rank z nominal sap_z loo loq oddeven chi events'.split())
  print('tier index KIC choice P hours rp dur_rt rank z nominal sap_z loo loq oddeven chi events')
  for r in sorted(keep,key=criterion,reverse=True)[:12]:print(tier(r),fmt(r))
if __name__=='__main__':report(allrows(Path(os.environ.get('OPAL_ROOT',str(BASE))),*sys.argv[1:2]))
