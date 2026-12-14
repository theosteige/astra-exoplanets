"""Exploratory fixed discovery checks. No reserve arrays. No change to the original gate."""
from evidence import *
from astropy.timeseries import LombScargle
from scipy.ndimage import median_filter
from freeze import verify,digest
def discovery(k):
 assert verify()==H
 v=load(BASE/f'scan/{k}.json');z=load(BASE/f'derived/{k}.json')
 assert v['allocation']==H==z['allocation'] and v['arrays']==z['array_sha256']
 assert z['product']==digest(BASE/f'derived/{k}.npz')
 records={int(x['quarter']):x['seen_sha']for x in rows(BASE/'roles.csv.gz')if int(x['KIC'])==k and x['role']=='train'}
 assert {a['q']:a['sha256']for a in z['sources']}==records
 assert not any(x['seen_sha']for x in rows(BASE/'roles.csv.gz')if int(x['KIC'])==k and x['role']!='train')
 data=prepare(k,BASE/'derived');assert all(m[0]['q'] in records for m in data)
 return v,data
def activity(rows0,u,inner):
 out=[];summary={}
 for channel in [2,3]:
  tab=[]
  for m,t,*values in rows0:
   y=values[channel-2];x=(t-t.mean())/np.ptp(t)
   dev=y-np.polyval(np.polyfit(x,y,2),x)
   ok=abs(dev-np.median(dev))<4.5*mad(dev)
   codes=np.floor(8*t).astype(int);codes0,idx=np.unique(codes[ok],return_inverse=True)
   w=np.bincount(idx);tab.extend(zip(np.bincount(idx,weights=t[ok])/w,np.bincount(idx,weights=dev[ok])/w))
  x,y=np.asarray(tab).T
  ls=LombScargle(x,y)
  f=np.arange(1./310.,1./.36,1./(10.*np.ptp(x)))
  s=ls.power(f,method='fast');ord0=np.argsort(-s)
  peaks=[];px=[]
  for j in ord0:
   if not peaks or min(abs(f[j]-v)for v in px)>3./np.ptp(x):
    px.append(float(f[j]));peaks.append(dict(period=1./f[j],power=s[j],amplitude=float(np.hypot(*ls.model_parameters(f[j])[-2:]))))
    if len(peaks)>=12:break
  queries=[]
  p=u['P'];f0=1./p;fin=1./inner;fm=abs(fin-round(fin/f0)*f0)
  for a in sorted(set([f0,fin,abs(fin-f0),fin+f0,f0+fm,f0-fm,f0+1./372.53,f0-1./372.53]+[j*f0 for j in (2.,3.,.5,4.,5.,6.,7.)])):
   queries.append(dict(period=1./a,power=float(ls.power(a)),amplitude=float(np.hypot(*ls.model_parameters(a)[-2:])),peak_power_within_one_bin=float(max(s[abs(f-a)<1./np.ptp(x)],default=0.))))
  summary['PDC'if channel==2 else'SAP']=dict(bin_days=.125,smooth='quadratic per quarter',points=len(x),peaks=peaks,queries=queries)
  print('Rotation peaks',channel,*[(round(v['period'],4),round(float(v['power']),5))for v in peaks[:5]],flush=True)
 return summary
def investigate(k,gr,idx):
 v,data=discovery(k);u=v[gr][idx];p,e,d=map(u.get,['P','E','d'])
 ev,fit=safe(data,u);known=mask(k)
 def cycles(n):
  # Strictly additional windows, no overlap with the input event band.
  if p/n<=8.*d:return dict(summary=measure([]),centers=[])
  sets=[observations(data,dict(u,E=e+j*p/n))for j in range(1,n)]
  all0=[i for t in sets for i in t]
  assert all(abs(residual(i['t'],p,e))>7.*d for i in all0)
  return dict(summary=measure(all0),centers=all0)
 def shift(frac):return safe(data,dict(u,E=e+d*frac))[1]
 def duration(frac):return safe(data,dict(u,d=d*frac))[1]
 def stress(hours):
  use=[]
  for meta,t,y,s,err,*other in data:
   z=y-median_filter(y,53,mode='nearest')
   h=np.where(np.diff(t)>1.8*LC)[0]
   a=np.sort(np.r_[t[abs(z)>4.9*err],t[h],t[h+1],t[0],t[-1]])
   j=np.searchsorted(a,t)
   ok=(t-a[np.maximum(0,j-1)]>hours/24.)&(a[np.minimum(len(a)-1,j)]-t>hours/24.)
   if ok.sum()>90 and np.sum(np.diff(t[ok])<1.1*LC)>30:use.append((meta,t[ok],y[ok],s[ok],err,*other))
  return safe(use,u)[1]
 def gaps(multiple):
  # One omitted datum is frequent. Compare event proximity to the within-quarter baseline.
  values=[]; tracks=[]
  for meta,t,y,s,err,*other in data:
   events=[a for a in ev if a['q']==meta['q']]
   if not events:continue
   h=np.where(np.diff(t)>multiple*LC)[0];a=np.sort(np.r_[t[h],t[h+1],t[0],t[-1]])
   def distances(tt):
    j=np.searchsorted(a,tt)
    return np.minimum(tt-a[np.maximum(0,j-1)],a[np.minimum(len(a)-1,j)]-tt)
   dd=distances(t)
   good=dd>1.02*LC
   if good.sum()>90 and np.sum(np.diff(t[good])<1.1*LC)>30:tracks.append((meta,t[good],y[good],s[good],err,*other))
   for item in events:
    values.append(dict(n=item['n'],q=meta['q'],fraction_inside=float(np.mean(dd<d/2.)),nearest_h=float(24.*distances(item['t'])),gap_count=len(h)))
  kept=observations(tracks,u)
  return dict(rows=values,baseline=sum(x['fraction_inside']for x in values),inside=sum(x['nearest_h']<12.*d for x in values),no_flanks=measure(kept),center_12h=measure([x for x in ev if any(y['n']==x['n']and y['nearest_h']>12. for y in values)]))
 def parity(i):return measure([q for q in ev if q['n']%2==i])
 for n in ev:
  n['near_known_hours']=[float(24*residual(n['t'],pb,eb))for pb,eb,w in known]
 diag=dict(KIC=k,group=gr,idx=idx,original=u,events=ev,fit=fit,
  rotation=activity(data,u,known[0][0]),parity=[parity(i)for i in range(2)],
  extra={str(i):cycles(i)for i in range(2,9)},
  off={str(q):shift(q)for q in [-2.,-1.5,-1.,-.75,-.5,-.25,0.,.25,.5,.75,1.,1.5,2.]},
  width={str(q):duration(q)for q in [.50,.70,.85,1.,1.15,1.45,1.8]},
  gaps={str(q):gaps(q)for q in [1.8,2.8,4.8]},
  edge={str(q):stress(q)for q in [4,8,12,18,24]})
 for key in ['extra','off','width','edge']:
  print(k,key,[(q,t.get('summary',t)['events'],round(t.get('summary',t).get('nominal',0.),2))for q,t in diag[key].items()])
 return diag

if __name__=='__main__':
 details=[investigate(int(t['KIC']),t['group'],int(t['idx']))for t in rows(BASE/'evidence_stress.csv')]
 assert len(details)==6
 (BASE/'diagnostic.json').write_text(json.dumps(details,indent=1,allow_nan=False)+'\n')
