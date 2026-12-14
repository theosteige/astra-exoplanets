"""One predeclared two-tail test per forecast. No tuning on test data."""
import verify_score as v
from predictive import predict
import numpy as np
from family import phase_trials

def score(obj,curves):
 assert obj['sign']in (-1,1)
 sign=obj['sign'];trials=phase_trials(obj)
 family=2*max(1,int(obj['n_science_trials']));alpha=.01/family
 assert family==36
 chosen=[a for a in curves if a[0]['q']in obj['use']]
 selected=list(v.selected(obj,chosen))
 if sign<0:
  selected=[(z,t,2.*np.median(s)-s,2.*np.median(p)-p)for z,t,s,p in selected if len(t)]
 result=v.score(obj,selected,trials,artificial=True)
 density=predict(obj,chosen)
 result.update(label=obj['label'],sign=sign,grid=trials,predictive=density)
 a=result['primary'];control=obj['choice']==0
 if a['covered']:
  tests=result['tests']
  tests['phase']=a['phase_draws']>=7199 and a['p_phase']<=alpha and a['p_bright']<=alpha
  tests['integrated']=a['z']>=4.6
  tests['predictive']=density['covered'] and density['dimming'if sign>0 else'brightening']['PDC']>0.
  result['corrected_tail']=min(1.,family*max(a['p_phase'],a['p_bright']))
  if control:result['status']='known control recovered'if all(tests.values())else 'known control missed'
  else:result['status']=('dimming for independent follow-up'if sign>0 else'brightening passed control gate')if all(tests.values())else'not recovered'
 elif control:result['status']='known control insufficient coverage'
 return result
