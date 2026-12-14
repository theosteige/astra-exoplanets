"""Before any test release, check unsigned synthetic events, sign reversal and known discovery clocks."""
from family import *
from test_score import score
from verify_score import shape,residual,LC
from discovery import loaded
import numpy as np,os
def synthetic():
 n=0;p=109.44;e=760.;d=.219;h=800.
 rng=np.random.default_rng(61294)
 rows=[]
 for i in (1,2):
  t=np.arange(e+(.61+(i-1))*p,e+(1.39+(i-1))*p,LC)
  noise=rng.normal(0.,h*.41,size=len(t))
  profile=h*shape(residual(t,p,e),d)
  rows.append((dict(q=i,CROWDSAP=1.),t,profile,noise))
 rec=[]
 for polarity,clock,mode in [(1,1,'direct'),(-1,-1,'reversed'),(1,-1,'wrong'),(-1,1,'inverted'),(1,1,'one_event')]:
  curves=[]
  for z,t,profile,noise in rows:
   if mode=='one_event':profile=profile*(abs(t-e-p)<d)
   both=profile+noise; y=1.e5*(1.-polarity*1.e-6*(both-np.median(both)))
   curves.append((z,t,y,y))
  obj=dict(use=[1,2],KIC=n,sign=clock,choice=clock,minimum=dict(n=2,q=2),eligible=True,skip=False,label=mode,prediction=dict(sample=[[p,e,d]],nominal=[p,e,d],mean=[p,e,d,h],sd=[0.,0.,0.,.25*h]))
  a=score(obj,curves);x=a['primary']
  print(mode,a['status'],x.get('z'),flush=True)
  assert (a['status']in ('dimming for follow-up','brightening passed control gate'))==(mode in ('direct','reversed'))
  rec.append(dict(mode=mode,z=x['z'],phase=x['p_phase'],bright=x['p_bright'],tests=a['tests'],status=a['status']))
 assert abs(rec[0]['z']-rec[1]['z'])<1e-8 and abs(rec[0]['z']+rec[2]['z'])<1.e-8
 return rec
def main(root):
 z=synthetic();checks={}
 for k in [int(v['kepid'])for v in read(D/'controls.csv')]:
  obj=next(v for v in family()[str(k)]if not v['choice'])
  curves=list(loaded(k,root/'derived'))
  obj=dict(obj,use=[v[0]['q']for v in curves])
  assert len(curves)>=2
  s=score(obj,curves)
  checks[str(k)]=s
  print(k,'known clock, train only',s['status'],s['primary'].get('z'),s['primary'].get('n'),flush=True)
 p=root/'calibration_test.json'
 r=dict(synthetic=z,controls=checks)
 b=json.dumps(r,indent=1,allow_nan=False)+'\n'
 if p.is_file():assert p.read_text()==b
 else:p.write_text(b)
if __name__=='__main__':main(Path(os.environ.get('ELONGATED_ROOT',str(D))))
