"""No tuning on verification dates. Reuse discovery noise stress identically for either sign."""
import verify_score as v
import numpy as np
from family import phase_trials
ALPHA=.01/(14*2)
def score(obj,curves):
 assert obj['sign']in (-1,1)
 sign=obj['sign']
 selected=list(v.selected(obj,curves));trials=phase_trials(obj)
 if sign<0:
  selected=[(z,t,2.*np.median(s)-s,2.*np.median(p)-p)for z,t,s,p in selected if len(t)]
 result=v.score(obj,selected,trials,artificial=True)
 result.update(label=obj['label'],sign=sign,eligible=obj['eligible'],grid=trials)
 a=result['primary']
 if obj['choice']==0:
  result['status']='positive control: '+result['status']
  return result
 if not obj['eligible']:
  assert obj['KIC']==8036287 and obj['choice']==7 and sign==1
  result['status']='single predicted event, no success possible'
  return result
 if a['covered']:
  tests=result['tests']
  tests['phase']=a['phase_draws']>=2800 and a['p_phase']<=ALPHA and a['p_bright']<=ALPHA
  result['corrected_tail']=min(1.,28*max(a['p_phase'],a['p_bright']))
  result['status']=('dimming for follow-up'if sign>0 else'brightening passed control gate')if all(tests.values())else'not recovered'
 return result
