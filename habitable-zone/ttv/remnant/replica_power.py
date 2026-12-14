"""Approximate conditional power without reading any new exposures.
Use whole-quarter translations of D and the D trial timings. Enforce paired aperture support.
"""
from replica_sim import *
from design import save
def exercise(tr,tar,events,diag,pdc,sap,strict,draws,N,levels,seed,rng):
 key=tar['key'];k=tar['KIC'];sg=tar['clock']['sign'];d=tar['clock']['d'];i=tar['id']
 use=[v for v in events if v.i==i]
 width=sorted(set(m['clock']['d']for m in tr))
 unique=sorted(set(v.q for v in use));valid=len(unique)>=2
 paired_needs=2
 slots=np.asarray([v.n for v in use]);ww=np.asarray([v.weight for v in use]);ws=np.asarray([v.sap_w for v in use]);wh=np.asarray([v.strict_w for v in use])
 shifted=np.zeros((N,len(use)));salt=np.zeros_like(shifted);hard=np.zeros_like(shifted);rot={}
 for j,ev in enumerate(use):
  q=ev.q;wnd=set(m['clock']['d']for m in tr for x in m['slots']if x['eligible']and x['q']==q)
  tbl=pdc[q];start=tbl['start'];a,b=CAL[q]
  pts=np.flatnonzero(np.logical_and.reduce([tbl['grid'][w][1]>0. for w in wnd]))+start
  pts=pts[(pts*STEP>a)&(pts*STEP<b)]
  bins=np.floor((pts*STEP-a)/12.).astype(int);pts=pts[np.bincount(bins)[bins]>=120]
  assert len(pts)==len(ev.ring)and sap[q]['start']==start
  if q not in rot:rot[q]=rng.integers(0,len(pts),size=N)
  jj=(ev.idx+rot[q])%len(pts)
  shifted[:,j]=sg*ev.ring[jj];salt[:,j]=sg*sap[q]['grid'][d][0][pts[jj]-start]
  if ev.strict_w>0:
   i0=pts[jj]-strict[q]['start'];hv=strict[q]['grid'][d][0];mask0=(i0>=0)&(i0<len(hv))
   hard[mask0,j]=sg*hv[i0[mask0]]
 de,dp,z=draws[i].T
 eps=.50*rng.normal(size=(len(de),len(use)))/24.
 chosen=rng.integers(0,len(de),size=N);lrs=[];scenarios={};means=[]
 def groups(X):return np.column_stack([X[:,[q==t.q for t in use]].sum(axis=1)for q in unique])if unique else np.zeros((N,1))
 norm=lambda w:max(1.e-12,np.linalg.norm(w))
 for name,scale,jit in [('nominal',1.,0.),('stress',.75/1.25,1.)]:
  mu=np.interp(de[:,None]+dp[:,None]*slots[None,:]+jit*eps,*autocorr(d),left=0.,right=0.)*z[:,None]*scale
  signal=mu*ww[None,:]
  logl=shifted@signal.T-.5*np.sum(signal**2,axis=1)[None,:]
  lrs.append(logsumexp(logl,axis=1)-math.log(len(de)))
  pred=signal@ww/norm(ww)
  P=shifted+signal[chosen]; S=salt+mu[chosen]*ws[None,:];J=hard+mu[chosen]*wh[None,:]
  p=groups(P*ww[None,:]);s=groups(S*ws[None,:]);tot=p.sum(axis=1);Z=tot/norm(ww)
  alt=(S@ws)/norm(ws);strict_score=(J@wh)/norm(wh)
  covers=len(set(v.q for v in use if v.strict_w>0.))>=2
  ok=(p.max(axis=1)<.75*tot)&(alt>=3.)&valid&(strict_score>=2.5)&covers&(((p>0.)&(s>0.)).sum(axis=1)>=paired_needs)
  if len(use)==2:ok&=(Z>5.3)&(P.min(axis=1)>3.)
  recovered=ok&(Z>=levels[(seed-1)%3])
  scenarios[name]=dict(z50=float(np.median(pred)),positive=float(np.mean(recovered)),conservative=float(np.mean(ok&(Z>=levels.max()))),lpd_weak=float(np.mean(lrs[-1]<-math.log(10.))))
  means.append(float(np.median(pred)))
 enough=bool(valid and means[0]>=3.)
 rejects=enough&(np.maximum(lrs[0],lrs[1])<-math.log(10.))
 return dict(key=key,k=k,replay=seed,n=len(use),valid=int(valid),enough=int(enough),reject=float(np.mean(rejects)),**{a+'_'+b:t for a,y in scenarios.items()for b,t in y.items()})
def run():
 plan=load(BASE/'trial_index.json');draws=np.fromfile(BASE/'trial_draws.f64',dtype='<f8').reshape(FAMILY,512,3)
 previous=json.loads(gzip.decompress((BASE/'replica_rotated.json.gz').read_bytes()))
 levels=np.asarray([max(CRIT,max(v['both']['quantiles'][4]for v in a['result']['null'].values()))for a in previous])
 print('Planning limits',levels.tolist(),flush=True)
 out=[];N=2048
 rng=np.random.default_rng(30334639)
 for seed in range(1,17):
  analog=make(plan,True,0,seed)
  for k in sorted(set(v['KIC']for v in plan if v['key'] in HIGHLIGHT)):
   tr=[v for v in plan if v['KIC']==k]
   events,diag=evaluate_target(k,analog[k],tr)
   width=sorted(set(m['clock']['d']for m in tr))
   sap=groupmap(ready(k,analog[k],aperture='sap'),width)
   pdc=groupmap(ready(k,analog[k]),width)
   strict=groupmap(ready(k,analog[k],strict=True),width)
   for tar in (v for v in tr if v['key']in HIGHLIGHT):
    out.append(exercise(tr,tar,events,diag,pdc,sap,strict,draws,N,levels,seed,rng))
 for key in sorted(HIGHLIGHT):
  z=[x for x in out if x['key']==key]
  print(key,'averages',[(j,round(float(np.mean([item[j]for item in z])),4))for j in list(z[0])[3:]],flush=True)
 assert len(out)==96
 save(BASE/'replica_power.csv',out)
if __name__=='__main__':run()
