"""Conditional forecasts on synthetic shifts of prior D. Continuous nominal signals approximate injected z at a single frozen clock."""
from replica_sim import *
from design import save
def run():
 plan=load(BASE/'trial_index.json');draws=np.fromfile(BASE/'trial_draws.f64',dtype='<f8').reshape(FAMILY,512,3)
 previous=json.loads(gzip.decompress((BASE/'replica_rotated.json.gz').read_bytes()))
 levels=np.asarray([max(CRIT,max(v['both']['quantiles'][4]for v in a['result']['null'].values()))for a in previous])
 print('Planning limits',levels.tolist(),flush=True)
 out=[];N=2048
 rng=np.random.default_rng(303393)
 for seed in range(1,17):
  analog=make(plan,True,0,seed)
  for k in [10454632,9872283]:
   tr=[v for v in plan if v['KIC']==k];tar=next(v for v in tr if v['key']in HIGHLIGHT);sg=tar['clock']['sign'];i=tar['id'];d=tar['clock']['d']
   events,diag=evaluate_target(k,analog[k],tr);use=[v for v in events if v.i==i];valid=len(set(v.q for v in use))>=2 and diag['pass_control']
   # One clock per quarter for these two cases.
   assert len(set(v.q for v in use))==len(use)
   width=sorted(set(m['clock']['d']for m in tr))
   sap=groupmap(ready(k,analog[k],aperture='sap'),width)
   pdc=groupmap(ready(k,analog[k]),width)
   slots=np.asarray([v.n for v in use]);ww=np.asarray([v.weight for v in use]);ws=np.asarray([v.sap_w for v in use])
   shifted=np.zeros((N,len(use)));salt=np.zeros_like(shifted)
   for j,ev in enumerate(use):
    q=ev.q;wnd=set(m['clock']['d']for m in tr for x in m['slots']if x['eligible']and x['q']==q)
    tbl=pdc[q];start=tbl['start'];a,b=CAL[q]
    pts=np.flatnonzero(np.logical_and.reduce([tbl['grid'][w][1]>0. for w in wnd]))+start
    pts=pts[(pts*STEP>a)&(pts*STEP<b)]
    bins=np.floor((pts*STEP-a)/12.).astype(int);pts=pts[np.bincount(bins)[bins]>=120]
    assert len(pts)==len(ev.ring)and sap[q]['start']==start
    jj=rng.integers(0,len(pts),size=N)
    shifted[:,j]=sg*ev.ring[jj]
    salt[:,j]=sg*sap[q]['grid'][d][0][pts[jj]-start]
   de,dp,z=draws[i].T
   eps=rng.normal(size=(len(de),len(use)))/24.
   chosen=rng.integers(0,len(de),size=N)
   lrs=[];scenarios={};means=[]
   for name,scale,jit in [('nominal',1.,0.),('stress',.75/1.25,1.)]:
    mu=np.interp(de[:,None]+dp[:,None]*slots[None,:]+jit*eps,*autocorr(d),left=0.,right=0.)*z[:,None]*scale
    signal=mu*ww[None,:]
    logl=shifted@signal.T-.5*np.sum(signal**2,axis=1)[None,:]
    lrs.append(logsumexp(logl,axis=1)-math.log(len(de)))
    normw=max(1.e-12,np.linalg.norm(ww));norms=max(1.e-12,np.linalg.norm(ws))
    pred=signal@ww/normw
    contrib=(shifted+signal[chosen])*ww[None,:];tot=contrib.sum(axis=1)
    alt=((salt+mu[chosen]*ws[None,:])@ws)/norms
    ok=(np.max(contrib,axis=1,initial=0.)<.75*tot)&(alt>=3.)&valid
    recovered=ok&(tot/normw>=levels[(seed-1)%3])
    scenarios[name]=dict(z50=float(np.median(pred)),positive=float(np.mean(recovered)),conservative=float(np.mean(ok&(tot/normw>=levels.max()))),lpd_weak=float(np.mean(lrs[-1]<-math.log(10.))))
    means.append(float(np.median(pred)))
   enough=bool(valid and means[0]>=3.)
   rejects=enough&(np.maximum(lrs[0],lrs[1])<-math.log(10.))
   out.append(dict(k=k,replay=seed,n=len(use),valid=int(valid),enough=int(enough),reject=float(np.mean(rejects)),**{a+'_'+b:t for a,y in scenarios.items()for b,t in y.items()}))
 for k in sorted(set(x['k']for x in out)):
  z=[x for x in out if x['k']==k]
  print(k,'averages over pseudocalendars',[(j,round(float(np.mean([item[j]for item in z])),4))for j in list(z[0])[2:]],flush=True)
 save(BASE/'replica_power.csv',out)
if __name__=='__main__':run()
