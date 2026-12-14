"""Test the signed statistic on synthetic examples and spent, named positive controls."""
from family import *
from test_score import score
from verify_score import shape,residual,LC
from discovery import loaded
import numpy as np,os
def synthetic():
 k=12784248;p=13.441;e=760.;d=.071;h=800.
 rng=np.random.default_rng(61294)
 t=np.arange(e+.55*p,e+6.45*p,LC)
 noise=rng.normal(0.,h*.41,size=len(t))
 profile=h*shape(residual(t,p,e),d)
 rec=[]
 for polarity,clock,mode in [(1,1,'direct'),(-1,-1,'reversed'),(1,-1,'wrong'),(-1,1,'inverted'),(1,1,'one_event')]:
  pulse=profile if mode!='one_event'else profile*(abs(t-e-p)<d)
  both=pulse+noise;y=1.e5*(1.-polarity*1.e-6*(both-np.median(both)))
  obj=dict(KIC=k,sign=clock,choice=clock,minimum=dict(n=3,q=1),eligible=False,skip=False,label=mode,prediction=dict(sample=[[p,e,d]],nominal=[p,e,d],mean=[p,e,d,h],sd=[0.,0.,0.,.25*h]))
  a=score(obj,[(dict(q=0,CROWDSAP=1.),t,y,y)]);x=a['primary']
  print(mode,a['status'],x.get('z'),flush=True)
  assert (a['status']in ('dimming for follow-up','brightening passed control gate'))==(mode in ('direct','reversed'))
  rec.append(dict(mode=mode,z=x['z'],phase=x['p_phase'],bright=x['p_bright'],tests=a['tests'],status=a['status']))
 assert abs(rec[0]['z']-rec[1]['z'])<1e-8 and abs(rec[0]['z']+rec[2]['z'])<1.e-8
 return rec
def main(root):
 z=synthetic();checks={}
 for v in rows(D/'controls.csv'):
  k=int(v['KIC']);p,e,d,h=map(float,[v['P'],v['E'],v['hours'],v['depth']]);d/=24.
  obj=dict(KIC=k,sign=1,choice=0,minimum=dict(n=3,q=1),eligible=False,skip=v['name'],label='retrospective known',prediction=dict(sample=[[p,e,d]],nominal=[p,e,d],mean=[p,e,d,h],sd=[0.,0.,0.,.35*h]))
  curves=list(loaded(k,D/'cal_data',True));assert len(curves)==1
  a=score(obj,curves)
  checks[str(k)]=a
  print(k,v['name'],a['status'],a['primary'].get('z'),a['primary'].get('n'),flush=True)
 p=root/'calibration_test.json';b=json.dumps(dict(synthetic=z,controls=checks),indent=1,allow_nan=False)+'\n'
 if p.is_file():assert p.read_text()==b
 else:p.write_text(b)
if __name__=='__main__':main(Path(os.environ.get('OPAL_ROOT',str(D))))
