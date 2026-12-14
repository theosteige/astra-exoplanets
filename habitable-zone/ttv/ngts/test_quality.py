"""Synthetic quality self-tests with no archive observations."""
import correct as c
def run():
 assert c.reg.check(c.D)==13670596
 p=c.table(c.D/'association/checks.csv');good=[];blocked=[]
 for r in c.records().values():
  st=c.table_rows()[r['key']];g=next(x for x in p if x['SOURCE_ID']==r['key'])
  q=c.np.repeat([f for f,k in r['flags']],[k for f,k in r['flags']]);f=c.np.full(len(q),float(g['FLUX_MEAN']));e=c.np.ones(len(q));n=int(c.np.sum((q&15)==0)-int(g['NPTS']));assert n>=0
  if n:f[c.np.flatnonzero(q==0)[:n]]=c.np.nan
  try:
   out=c.quality(st,r,dict(f=f,e=e,q=q));assert out['ratio']==1.
   good.append(r['index'])
  except AssertionError:blocked.append(r['index'])
  for d in [dict(f=f*1.025,e=e,q=q),dict(f=f,e=e,q=q^1)]:
   try:c.quality(st,r,d)
   except AssertionError:continue
   raise ValueError('accepted a deliberately altered population')
 assert len(good)==73 and blocked==[56]
 print('Synthetic pass',len(good),'metadata blocked',blocked,'tamper cases rejected',len(p)*2)
if __name__=='__main__':run()
