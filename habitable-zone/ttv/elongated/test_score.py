"""Frozen tests. An interleaved half-period diagnostic cannot advance as an HZ signal."""
import verify_score as v
import numpy as np
from family import phase_trials
ALPHA=.01/(16*2)
def score(obj,curves):
 assert obj['sign']in (-1,1)
 sign=obj['sign'];trials=phase_trials(obj)
 selected=list(v.selected(obj,[a for a in curves if a[0]['q']in obj['use']]))
 if sign<0:
  selected=[(z,t,2.*np.median(s)-s,2.*np.median(p)-p)for z,t,s,p in selected if len(t)]
 result=v.score(obj,selected,trials,artificial=True)
 result.update(label=obj['label'],sign=sign,eligible=obj['eligible'],grid=trials)
 a=result['primary']
 if obj['choice']==0:
  result['status']='positive control, '+result['status']
  return result
 if a['covered']:
  tests=result['tests']
  tests['phase']=a['phase_draws']>=3500 and a['p_phase']<=ALPHA and a['p_bright']<=ALPHA
  tests['integrated']=a['z']>=4.6
  result['corrected_tail']=min(1.,32*max(a['p_phase'],a['p_bright']))
  result['status']=('dimming for follow-up'if sign>0 else'brightening passed control gate')if all(tests.values())else'not recovered'
 if not obj['eligible']:
  assert obj['KIC']==3967326 and obj['choice']==1004 and sign==1
  result['status']='interleaved alternative only, '+('passes'if a['covered']and all(result['tests'].values())else result['status'])
 return result
