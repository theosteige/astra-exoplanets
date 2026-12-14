"""Fixed test on a single new quarter, requiring multiple distinct transits and both tails."""
import verify_score as v
import numpy as np
from family import phase_trials
ALPHA=.01/(11*2)
def score(obj,curves):
 assert obj['sign']in (-1,1)
 sign=obj['sign']
 selected=list(v.selected(obj,curves));trials=phase_trials(obj)
 if sign<0:
  selected=[(z,t,2.*np.median(s)-s,2.*np.median(p)-p)for z,t,s,p in selected if len(t)]
 result=v.score(obj,selected,trials,artificial=True)
 result.update(label=obj['label'],sign=sign,eligible=obj['eligible'],grid=trials)
 a=result['primary']
 if a['covered']:
  tests=result['tests'];timing=[x['time']for x in result['events']]
  assert len(timing)==len(set(timing))==a['n']
  tests['phase']=a['phase_draws']>=2300 and a['p_phase']<=ALPHA and a['p_bright']<=ALPHA
  tests['separated']=bool(max(timing)-min(timing)>=15. and len(timing)>=3)
  tests['omission']=all(t.get('z',0.)>=1.8 for t in a['remove_event'])
  result['corrected_tail']=min(1.,22*max(a['p_phase'],a['p_bright']))
  result['status']=('dimming for follow-up'if sign>0 else'brightening passed control gate')if all(tests.values())else'not recovered'
 return result
