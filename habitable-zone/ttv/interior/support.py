"""Marginalized matched-filter sensitivity on translated, previously observed discovery windows only."""
from sensitivity import surrogate
from family import *
from verify_score import selected,template,quarter,shape,LC
from scipy.special import ndtr
import numpy as np
def math_power(root,obj,obs):
 pred=obj['prediction'];depth=pred['mean'][3];sample=pred['sample'];d=pred['nominal'][2]
 duration=np.asarray(sample)[:,2];num=np.zeros(len(sample));total=0.
 fake,logs,saved=surrogate(obj['KIC'],obj,root)
 assert obs['assigned']==logs and saved==obs['injected']
 lookup={z['q']:t for z,t,*_ in selected(obj,fake)}
 detail=[]
 for item in obs['metrics']['events']:
  q,n=item['q'],item['n'];position=center(pred,n)
  assert abs(position-item['time'])<1e-7
  u=(lookup[q]-position)/d;x=u[abs(u)<max(3.15,6.3*LC/d)]
  assert len(x)==item['samples']
  xx=np.vstack((np.ones_like(x),x,x*x)).T;mesh,integrated=template(pred,n)
  z=np.interp(x,mesh,integrated,left=0.,right=0.)
  h=z-xx@np.linalg.solve(xx.T@xx,xx.T@z);s2=h@h
  shifts=np.array([center(pred,n,a)-position for a in sample])
  g=shape(x[None,:]*d-shifts[:,None],duration[:,None,None])
  efficiency=g@h/s2
  wt=item['information'][0];num+=wt*efficiency;total+=wt
  detail.append(dict(q=q,n=n,information=wt,timing_sd_h=float(np.std(shifts)*24),proxy_event_factor=np.percentile(efficiency,[5,50,95]).tolist()))
 valid=obs['metrics']['primary']['covered'];out=dict(n=len(detail),covered=valid,affected=detail)
 if valid:
  proxy=depth*num/math.sqrt(total)
  scatter=max(1.,obs['metrics']['primary']['phase_mad'])
  out.update(nominal=depth*math.sqrt(total),expected_z=np.percentile(proxy,[5,50,95]).tolist(),center_tail_proxy=float(np.mean(ndtr((proxy-4.6)/scatter))),half_depth=float(np.mean(ndtr((proxy*.5-4.6)/scatter))),scale=scatter)
 return out
def main(root=D):
 a=calculate(root);s=load(root/'sensitivity.json')
 result={}
 for stack in a.values():
  for obj in stack:
   key=obj['label'];summary=math_power(root,obj,s[key]);result[key]=summary
   print(key,summary['n'],*[round(t,2)for t in summary.get('expected_z',[])],round(summary.get('center_tail_proxy',0),2),flush=True)
 savefile=root/'support.json'
 savefile.write_text(json.dumps(result,indent=1,allow_nan=False)+'\n')
if __name__=='__main__':main()
