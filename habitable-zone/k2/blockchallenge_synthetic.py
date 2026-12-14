"""Standalone synthetic checks of challenge sign and coincidence symmetry."""
from blockchallenge import *
rng=np.random.default_rng(11491023)
arms=[];p=11.3527;e=2343.1001;d=.094
for start in [2306.,2353.4]:
 t=start+np.arange(1250)*CAD
 y=rng.normal(size=len(t))*180.+770.*np.sin(t*2*np.pi/4.18)
 arms.append((t,y-1300*shape(phase(t,p,e),d)))
test=[]
for sign in (1,-1):
 q=dict(period=p,epoch=e,duration=d,sign=sign)
 x=[(t,sign*y)for t,y in arms]
 labels=dict(epic='000000000',mode='many',sign=sign,rank=1)
 scores,rot,events=competition(q,x,{},'000000000',labels)
 v=assess(scores,events,labels)
 print(sign,v)
 test.append(v)
for key in ['direct','z_min','core_min','drop_min']:
 assert np.isclose(test[0][key],test[1][key])
assert test[0]['inspect']==test[1]['inspect']==True
peers={}
for j in range(14):
 z=rng.normal(0.,1.,4000); z[2000]=5.3
 peers[str(j)]=(2306.,{3:z})
for injected in (1,-1):
 controls={key:(t,{3:injected*values[3]})for key,(t,values)in peers.items()}
 for s in (1,-1):
  q=neighbors(controls,'0',2306.+STEP*2000,d,s)
  print('contamination',injected,s,q)
  assert q['common']==(s==injected)
  assert q['synchronous']==(s==injected)
