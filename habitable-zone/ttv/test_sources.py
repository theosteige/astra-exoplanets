"""Additional controls from discovery-only transit times, before event verification."""
from forward296 import *
def line_case(s,epochs):
 mu=[];cov=[]
 for j in (3,4):
  o=s.clocks[j]
  A=np.column_stack([np.ones(o.n),o.k-o.k.mean()])
  w=1/o.noise
  C=np.linalg.inv((A*w[:,None]).T@(A*w[:,None]))
  b=C@(A.T@(o.tobs*w**2))
  f=np.array([[1.,k-o.k.mean()]for a,k,t,e in epochs if a==j]);t=np.array([t for a,k,t,e in epochs if a==j])
  mu.extend((f@b-t)*1440.);cov.append(f@C@f.T)
 return dict(shift=np.array(mu).tolist(),cov=block_diag(*cov).tolist())
def run():
 cases=[];seed=next(v['x'][4:]for v in load('minority.json')if v['num']==1422 and v['mode']=='base'and v['P']>52)
 for mode in ['base','quality','clean','delete11']:
  s=System(mode);ep=tref(s)
  item=dict(mode=mode,linear=line_case(s,ep))
  r=s.fit(seed,n=210);item['fit55']=r
  print(mode,r['converged'],r['P'],r['mass'],r['nfev'],r['dif23_46'],flush=True)
  if r['converged']:
   item['s55']=projection_model(s,np.array(r['x']),ep)
  cases.append(item);save('test_sources.json',cases)
if __name__=='__main__':run()
