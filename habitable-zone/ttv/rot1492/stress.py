"""Retrospective only. Equal-cadence profile coefficients on shared D points in the two apertures."""
from activity import *
from diagnostic import shape
def matched(t,y,s,centers):
 # Local polynomial coefficient, no clipping, same time support and weights for PDC/SAP.
 # A common depth present in SAP and PDC thus cancels in their difference.
 outputs=[]
 h=.5*d+LC
 for val in centers:
  lo,hi=np.searchsorted(t,[val-3.2*d,val+3.2*d])
  x=(t[lo:hi]-val)/d
  if len(x)<.60*6.4*d/LC or np.sum(x<-.65)<2 or np.sum(x>.65)<2:continue
  g=shape(x*d,d)
  if np.sum(g)<.48*d/LC:continue
  f=np.stack([x**i for i in range(3)],axis=1)
  tmp=g-f@np.linalg.lstsq(f,g,rcond=None)[0];info=tmp@tmp
  if info<.26:continue
  tmp/=info
  a,b=tmp@y[lo:hi],tmp@s[lo:hi]
  outputs.append([val,a,b,a-b])
 return np.asarray(outputs)
def process():
 js=[];per=[];rng=np.random.default_rng(51279121)
 for period in [14.34642,14.13335,2*p/17,7.01814,p/17]:
  eq=models(period,2)
  a=observations(data,dict(u,P=period))
  out=[x for x in a if abs(residual(x['t'],p,e))>7*d]
  shift=[x for x in out if x['n']%2]
  eq.update(extras=measure(out),odd_cycles=measure(shift))
  per.append(eq)
  print(round(period,5),'phase R',round(eq['pdc']['mean_phase_length'],3),'faint',eq['pdc']['on_faint_half'],'after',round(eq['corrected']['nominal'],3),round(eq['corrected']['sap_z'],3),'extras',len(out),round(eq['extras']['nominal'],3),round(eq['extras']['sap_z'],3))
 trials=65536
 samples=np.zeros((3,7,trials));scores=[];assert len(E)==7
 for m,t,y,s,err,*_ in data:
  if m['q'] not in E:continue
  q=m['q'];obs=E[q]
  A=matched(t,y,s,[obs['t']])[0]
  # Move by whole cadences within that single quarter, dropping all overlap with originals.
  tt=obs['t']+np.arange(np.floor((t[0]-obs['t'])/LC),np.ceil((t[-1]-obs['t'])/LC)+1)*LC
  eligible=tt[abs(residual(tt,p,e))>7*d]
  pool=matched(t,y,s,eligible)
  sd=mad(pool[:,1]);ds=mad(pool[:,3])
  close=np.argsort(abs(pool[:,1]-A[1]))[:max(65,int(.04*len(pool)))]
  extreme=np.argsort(-pool[:,1])[:max(65,int(.04*len(pool)))]
  for i,k in enumerate([np.arange(len(pool)),close,extreme]):
   samples[i,len(scores)]=rng.choice(pool[k,3],trials)
  scores.append(float(A[3]))
  rec=dict(q=q,profile=A.tolist(),pool=len(pool),pdc_scatter=sd,excess_scatter=ds,percentile=float(np.mean(A[3]>pool[:,3])),
        pdc_excess_corr=float(np.corrcoef(pool[:,1],pool[:,3])[0,1]),pdc_percentile=float(np.mean(A[1]>pool[:,1])),
        match_low=float(min(pool[close,1])),match_high=float(max(pool[close,1])),match_size=len(close),
        match_percentile=float(np.mean(A[3]>pool[close,3])),match_median=float(np.median(pool[close,3])))
  js.append(rec)
  print('Q',q, 'PDC SAP diff',*[int(round(x))for x in A[1:]],'pool noise',round(ds),'rank',round(rec['percentile'],3),'conditional',round(rec['match_percentile'],3),'PDC range',round(rec['match_low']),round(rec['match_high']))
 results={}
 for name,x in zip(['unconditioned','nearest_PDC','upper_PDC'],samples):
  row=dict(median_ppm=float(np.median(x.mean(0))),positive_fraction=float(np.mean(x>0)),
      all_positive_fraction=float(np.mean(np.all(x>0,axis=0))),at_least_mean=float((1+np.sum(x.mean(0)>=np.mean(scores)))/(1+trials)),
      median_interval_ppm=[float(v)for v in np.quantile(x.mean(0),[.025,.975])])
  results[name]=row
  print(name,row)
 state=dict(allocation=H,inputs=inputs(),model=per,apertures=js,mean=float(np.mean(scores)),all_positive=bool(np.all(np.array(scores)>0.)),draws=trials,control=results)
 (BASE0/'stress.json').write_text(json.dumps(state,indent=1,allow_nan=False)+'\n')
if __name__=='__main__':process()
