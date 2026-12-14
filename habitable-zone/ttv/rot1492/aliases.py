"""Explore activity-phase clustering. Use D phase translations, not fresh evidence."""
from activity import *
periods=[17.12,p/7,inner,14.34642,14.13335,2*p/17,7.01814,p/17]
def scan():
 # Keep timing differences fixed when changing absolute phase.
 count=round(p/LC);delta=p*np.arange(count)/count
 table=np.zeros((len(data),count),bool);wave=np.zeros((2,len(periods),len(data)),complex)
 for i,(m,t,y,s,*_) in enumerate(data):
  x=(t-t.mean())/np.ptp(t);good=abs(residual(t,p,e))>1.5*d
  event=e+round((t.mean()-e)/p)*p
  for j,period in enumerate(periods):
   ph=2*np.pi*(t-event)/period
   cyc=np.stack([g(h*ph)for h in [1,2]for g in [np.cos,np.sin]],axis=1)
   X=np.c_[np.ones(len(x)),x,x**2,cyc]
   for k,stream in enumerate([y,s]):
    beta,_=robust(X[good],stream[good])
    # phase of the local fundamental at this event. Changes in reference moment each
    # multiply by the same factor apart from the whole-cycle correction near a gap.
    wave[k,j,i]=complex(beta[3],-beta[4])/np.hypot(*beta[3:5])
  base=round((t.mean()-event)*count/p)
  phase=np.arange(base-count//2,base+(count+1)//2,dtype=int)
  cand=event+phase*p/count
  ix=(cand>=t[0])&(cand<=t[-1]);cand=cand[ix];phase=phase[ix]
  lo=np.searchsorted(t,cand-3.2*d);hi=np.searchsorted(t,cand+3.2*d)
  obs=(hi-lo>=.6*6.4*d/LC)&(np.searchsorted(t,cand-.65*d)-lo>=2)&(hi-np.searchsorted(t,cand+.65*d)>=2)
  for n,loc in zip(phase[obs],cand[obs]):
   a,b=np.searchsorted(t,[loc-3.2*d,loc+3.2*d])
   if np.sum(shape(t[a:b]-loc,d))<.48*d/LC:continue
   table[i,n%count]=True
   if 7*d<abs(n*p/count)<p-7*d:assert abs(residual(loc,p,e))>7*d-1.e-9
  assert all(np.diff(t)>0)
 # In this sample the quarter span is below P, but the event reference may wrap by ±P.
 # Recompute carrier phase for each actual quarter center, relative to same event.
 T=table.sum(0)
 assert [data[i][0]['q']for i in range(len(data))if table[i,0]]==sorted(E)
 n0=T[0]
 simulated=(T==n0)&(np.minimum(delta,p-delta)>7*d)
 R=np.zeros((2,len(periods),count))
 for j,period in enumerate(periods):
  phase_diff=np.zeros(table.shape)
  for i,(m,t,*_) in enumerate(data):
   ref=e+round((t.mean()-e)/p)*p
   phase_diff[i,:]=residual(ref+delta,p,t.mean())+t.mean()-ref
  idx=np.exp(2j*np.pi*phase_diff/period)*table
  R[:,j,:]=abs(wave[:,j,:]@idx)/np.maximum(1,T)
 scores=[]
 matches=[models(period,2)for period in periods]
 for k,key in enumerate(['pdc','sap']):
  for j,P in enumerate(periods):
   score=R[k,j,0]
   assert abs(score-matches[j][key]['mean_phase_length'])<1e-7
   scores.append(dict(stream=key,P=P,R=score,null_equal=float(np.mean(R[k,j,simulated]>=score-1e-8)),null_any=float(np.mean(R.max(axis=(0,1))[simulated]>=score-1e-8))))
 sets=np.column_stack([np.where(table[i],np.rint((phase_diff[i]-delta)/p).astype(int),99)for i in range(len(table))])
 patterns,counts=np.unique(sets[simulated],axis=0,return_counts=True)
 a=dict(inputs=inputs(),allocation=H,phase_cells=count,matched=int(simulated.sum()),periods=periods,scores=scores,distinct=len(counts),maximum=int(counts.max()),neff=float(counts.sum()**2/np.sum(counts**2)))
 print(count,a['matched'],[(r['stream'],round(r['P'],5),round(r['R'],3),round(r['null_equal'],3),round(r['null_any'],3))for r in scores if r['P']<9])
 (BASE0/'aliases.json').write_text(json.dumps(a,allow_nan=False,indent=1)+'\n')
if __name__=='__main__':
 from diagnostic import shape
 scan()
