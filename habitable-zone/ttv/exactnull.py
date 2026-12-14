"""Enumerate model-dependent sign nulls on 15 Kepler-436 b timings."""
from eccentric import *
def sign_null(s,h,block):
 y=s.W@s.y
 bnd=10*h.strength
 def score(Y):
  z=h.R@Y
  amp=np.minimum(bnd[:,None],np.maximum(z,0.))
  return (amp*(2*z-amp)).max(axis=0),z.max(axis=0)
 orig=[float(z[0])for z in score(y[:,None])]
 g=s.zz[0].k.astype(int)//block
 _,group=np.unique(g,return_inverse=True)
 count=2**(int(group.max())+1)
 summ=np.zeros(2,dtype=int)
 for i in range(0,count,64):
  idx=np.arange(i,min(i+64,count));sign=2*((idx[None,:]>>group[:,None])&1).astype(float)-1.
  Y=y[:,None]*sign
  for j,trial in enumerate(score(Y)):summ[j]+=np.sum(trial>=orig[j]-1e-8)
 return dict(block=int(block),draws=count,exceeds=summ.tolist(),p=(summ/count).tolist(),observed=orig)
def run():
 d,m,a=data();w=m[m.num.eq(2529)];q=d[d.KOI.isin(w.KOI)]
 s=scope(clocks(q,w),w);assert len(s.zz)==1 and s.zz[0].n==15
 low=w.P_in.iloc[0];high=w.P_out.iloc[0];results={}
 for kind,h in [('circular',gridtest(s,low,high)),('eccentric',span(s,low,high))]:
  results[kind]=[sign_null(s,h,n)for n in (1,2,3,4)]
  print(kind,results[kind],flush=True)
 save('exactnull.json',results)
if __name__=='__main__':run()
