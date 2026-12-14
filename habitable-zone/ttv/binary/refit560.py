"""Discovery-only amplitude profile, fixed nuisance masks and translated epochs. No new acquisition."""
from phase560 import *
def scores(shift,u,epoch,period,cycles,i0,z,w):
 p=period[:,None]
 x=(p*u['k']/u['inner']-u['j'])*cycles[None,:]*2.*np.pi
 t0=(u['E']+cycles[None,:]*p+shift*(u['A']*np.sin(x)+u['B']*np.cos(x)))/STEP-i0
 # Half-up rounding as in the published C scan
 def at(E):
  j=np.floor(t0[:,None,:]+(E[None,:,None]/STEP)+.5).astype(int)
  jj=np.clip(j,0,len(z)-1);hit=(j==jj)
  precision=w[jj]*hit;contrib=np.clip(z[jj],-8.5,8.5)*precision
  num=np.sum(contrib,axis=-1);den=np.sum(precision**2,axis=-1)
  pick=np.argmax(contrib,axis=-1)
  best=np.max(contrib,axis=-1)
  wmax=np.take_along_axis(precision,pick[:,:,None],axis=-1)[:,:,0]
  raw=num/np.sqrt(np.maximum(den,1.e-30))
  drop=(num-best)/np.sqrt(np.maximum(den-wmax*wmax,1.e-30))
  return .78*raw+.22*drop,raw
 return np.concatenate([np.asarray(at(E))for E in np.array_split(epoch,max(1,len(epoch)//40))],axis=-1)
def run():
 k,r,u=case()
 data=prepare(k,BASE/'derived')
 offsets=np.arange(-48,49)/96.
 periods=u['P']+np.arange(-60,61)/3072.
 cycles=np.arange(-26,28);out=[];null=[]
 for hours in [2.25,2.75,3.11,3.85,4.40,5.2]:
  a0,z,w=maps(data,hours/24.)
  for frac in [0.,.125,.25,.50,.75,1.,1.25,-1.]:
   v,q=scores(frac,u,offsets,periods,cycles,a0,z,w)
   a,b=np.unravel_index(np.argmax(v),v.shape)
   model=dict(u,P=float(periods[a]),E=float(offsets[b]+u['E']),d=hours/24.,A=frac*u['A'],B=frac*u['B'])
   events,s=safe(data,model)
   out.append(dict(hours=hours,scale=frac,P=model['P'],E=model['E'],grid_rank=v[a,b],grid_z=q[a,b],fixed_rank=v[60,48],fixed_z=q[60,48],**s))
  # Approximate ranks only. Post-selection phase rolls are highly correlated and cannot establish a survey FAP.
  phases=np.arange(-.5*u['P'],.5*u['P'],STEP)
  a,b=scores(1.,u,phases,np.array([u['P']]),cycles,a0,z,w)
  q=(abs(phases)>.4)
  null.append(dict(duration=hours,cells=int(q.sum()),max_other=float(np.max(b[0,q])),min_other=float(np.min(b[0,q])),std=float(np.std(b[0,q])),median=float(np.median(b[0,q])),p2_5=float(np.quantile(b[0,q],.025)),p97_5=float(np.quantile(b[0,q],.975))))
 for frac in [0.,.125,.25,.5,.75,1.,1.25,-1.]:
  v=max((x for x in out if x['scale']==frac),key=lambda x:x['grid_rank'])
  print('Amplitude fraction',frac,*[round(v[s],5)for s in ['P','E','hours','grid_rank','grid_z','nominal','sap_z','safe_z','loo']])
 save(BASE/'refit560.csv',out);save(BASE/'refit560_rolls.csv',null)
if __name__=='__main__':run()
