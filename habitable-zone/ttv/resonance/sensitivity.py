"""Power diagnostic using time-translated discovery visits, never reserved samples."""
from family import calculate,center
from discovery import loaded,BASE,atomic
from filtering import shape,mask,residual
from test_score import score
from design import rows
from pathlib import Path
import numpy as np,math,json,sys
def surrogate(k,obj,root):
 calendar={int(z['q']):(float(z['start']),float(z['end']))for z in rows(BASE/'calendar.csv')}
 data={z['q']:(z,t,s,p)for z,t,s,p in loaded(k,root/'derived')}
 assert set(data).isdisjoint(obj['use'])
 observed=mask(k);items=[];provenance={}
 pred=obj['prediction'];sample=pred['sample'][(k+17*obj['choice'])%len(pred['sample'])]
 per,ep,dur=sample[:3];amp=pred['mean'][3]*1e-6*obj['sign'];seen=set()
 for q in obj['use']:
  start,end=calendar[q];length=end-start
  # Prioritize same roll then similar duration. No actual dates, gaps, channels or uncertainties of test LCs.
  source=min((i for i in data if i not in seen),key=lambda i:((i-q)%4!=0,abs(calendar[i][1]-calendar[i][0]-length),i))
  seen.add(source);z,t,s,p=data[source];ok=np.ones(len(t),bool)
  for a,b,u in observed:ok&=abs(residual(t,a,b))>u
  t=t[ok];s=s[ok];p=p[ok]
  shift=.5*(start+end-calendar[source][0]-calendar[source][1]);t=t+shift
  ok=(t>start)&(t<end);t=t[ok];p=p[ok];s=s[ok];loss=np.zeros_like(t)
  for n in range(math.floor((start-ep)/per)-1,math.ceil((end-ep)/per)+2):
   loss+=amp*shape(t-center(pred,n,sample),dur)
  fake=dict(z);fake['q']=q
  items.append((fake,t,s*(1-loss*(z['CROWDSAP']or 1.)),p*(1-loss)))
  provenance[str(q)]=dict(discovery=source,shift=shift,points=len(t),assignment='translated training series, no new observations')
 return items,provenance,sample
def run(root):
 v=calculate(BASE);out={}
 for i,group in v.items():
  for obj in group:
   k=int(i);fake,provenance,sample=surrogate(k,obj,root);result=score(obj,fake)
   record=dict(assigned=provenance,injected=sample,metrics=result);out[obj['label']]=record
   a=result['primary'];print(obj['label'],len(fake),a['quarters'],round(a.get('z',0.),2),a['phase_draws'],result['status'],[t for t,b in result.get('tests',{}).items()if not b],flush=True)
 (root/'sensitivity.json').write_text(json.dumps(out,indent=1,allow_nan=False)+'\n')
if __name__=='__main__':run(Path(sys.argv[1])if len(sys.argv)>1 else BASE)
