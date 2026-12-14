"""Model-only verification-power study. No later observed timings are read."""
from challenge import *
from copy import deepcopy
from scipy.linalg import cholesky
def projection(s):
 out=deepcopy(s)
 for o in out.zz:
  seq=np.arange(0,500)
  cn=np.polyval(o.ref,seq)
  o.k=seq[(cn>=1090)&(cn<=1525)]
  o.tobs=o.expected=o.t0+o.k*o.p
  o.noise=np.full(len(o.k),np.median(o.noise))
 return out
def numeric(s,x,obj):
 dz=np.array([.02,.02,.02,.02,.00002,.000002,.001,.000002,.000002])[:len(x)]
 return np.column_stack([(obj(s,x+t)-obj(s,x-t))/(2*h)for t,h in zip(np.diag(dz),dz)])
def forecast(s,t,row):
 x=np.array(row['xo'])
 J=numeric(s,x,evaluate)
 v=np.linalg.pinv(J.T@J)
 fn=lambda t,x:-np.concatenate(integrate(t,x,depth=50,stop=1532.))
 a=fn(t,x);B=numeric(t,x,fn)
 cov=B@v@B.T
 return a,cov,np.sqrt(np.diag(v))
def screen():
 g=load('challenge.json'); ans=[]
 for mode in ['base','all','clean']:
  s=prepare(mode);t=projection(s)
  N=np.concatenate([o.noise for o in t.zz])
  keys=[ns(name=(str(r['init']) if r['init'] else 'null'),row=r)for r in g if r['mode']==mode]
  print(mode,'expected epoch counts',[len(o.k)for o in t.zz],'typical errors',[round(float(o.noise[0]),2)for o in t.zz],flush=True)
  alt={k.name:forecast(s,t,k.row)for k in keys}
  # Separation optimistic with no missing future observations, using median
  # training errors and either zero or locally Gaussian forecast uncertainty.
  for k in keys:
   name=k.name;a,ca,err=alt[name];relt=null=alt['null'][0]
   rel=a-relt; head=t.zz[0].noise.size
   sep={}
   for m,(b,cb,_)in alt.items():
    z=a-b;sep[m]=[float(np.linalg.norm(z)),float(np.sqrt(z@np.linalg.solve(np.eye(len(z))+ca+cb,z)))]
   if name=='null':continue
   print(name,'predicted outer shifts',np.round((rel*N)[head:],1),'separations',[(m,np.round(sep[m],2).tolist())for m in ['null','91.165','101.016','34.2']if m in sep])
   ans.append(dict(mode=mode,name=name,P=k.row['P'],noise_min=N.tolist(),expected_indices=[o.k.tolist()for o in t.zz],shift_min=(rel*N).tolist(),param_err=err.tolist(),forecast_sd_min=(np.sqrt(np.diag(ca))*N).tolist(),separation=sep))
 save('model_power.json',ans)
if __name__=='__main__':screen()
