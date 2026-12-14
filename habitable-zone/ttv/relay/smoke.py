"""A purely synthetic dry run of both preprocessing regimes, independent of any observed values."""
from pathlib import Path
import sys,types,numpy as np
import usp
def run():
 rng=np.random.default_rng(228547)
 t=np.arange(133.,164.,usp.LC)
 y=rng.normal(0.,220.,len(t))+usp.profile(t)*150.+290.*np.sin(2.*np.pi*t/8.)
 curves=[(dict(q=1,CROWDSAP=.97),t,1.e4*(1.-.97e-6*y),1.e4*(1.-1.e-6*y))]
 fake=types.ModuleType('discovery');fake.loaded=lambda k,disk:iter(curves)
 fake.BASE=Path(__file__).resolve().parent;fake.allocation=fake.load=fake.atomic=fake.digest=fake.utc=fake.H=None
 assert 'discovery'not in sys.modules
 sys.modules['discovery']=fake
 from checkpoint import hardfit,wide_data,scale
 from contrast import cover
 from filtering import prepare
 from evidence import observations,measure
 from design import read
 k=usp.STAR
 model=next(s for s in read(fake.BASE/'injection_plan.json')['plans']if int(s['KIC'])==k)
 model=dict(model,P=6.1,E=135.,A=0.,B=0.,j=0,k=0,b=.4,a=12.2,rr=.045,d=.151)
 for pol in [1,-1]:
  w=dict(model,sign=pol)
  narrow=dict(w,d=.046,a=36.)
  missing=hardfit(wide_data(k,fake.BASE,(narrow,pol)),k,narrow)
  print('Short synthetic with sparse strict windows',pol,missing['events'])
  data=prepare(k,None,(model,pol))
  hard=wide_data(k,fake.BASE,(model,pol))
  view=cover(data,w)
  assert len(hard)==len(data)==1 and .27<len(hard[0][1])/len(data[0][1])<.58
  assert hardfit(hard,k,w)['events']>=2
  sol=measure(observations(data,w));print('Signed synthetic',pol,sol['events'],sol['nominal'],view['fraction'],hardfit(hard,k,w)['nominal'])
  assert sol['nominal']>5.
  for config in usp.CORNERS:
   alternate=prepare(k,None,(model,pol),config=config)
   assert len(alternate)==1
  for i in range(12):
   rotated=prepare(k,None,null=i)
   assert np.isfinite(rotated[0][2]).all()
 usp.smoke()
if __name__=='__main__':run()
