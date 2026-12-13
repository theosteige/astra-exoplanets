"""Index every signed trial and the selections from the bright-host scan."""
import json,sys,csv,collections,math
from pathlib import Path
from late_roster import LATE,check,read,save,digest
controls={150151262:88,307849973:5,274151135:12,451645081:111}
def gather():
 m=check();stars=read(LATE/'stars.csv');targets=set(x['tic']for x in stars)
 out=[];index=[];summary=collections.Counter();sources=[]
 for f in sorted((LATE/'survey').glob('*.json')):
  s=json.loads(f.read_bytes());t=s['tic'];assert str(t)in targets
  summary.update(s['counts']);summary['stars']+=1;summary['visits']+=len(s['sectors']);summary['peaks']+=len(s['peaks']);summary['screen']+=len(s['screen'])
  index.append(dict(tic=t,utc=s['utc'],sha256=digest(f),sectors=' '.join(map(str,s['sectors'])),npeaks=len(s['peaks']),nscreen=len(s['screen'])))
  for j,x in enumerate(s['screen']):
   x=dict(order=j,**x);x['type']='dip'if x['sign']>0 else'bright'
   summary['screen_'+x['type']]+=1
   if x['usable']:summary['usable_'+x['type']]+=1
   out.append(x)
 return index,out,dict(summary)
def finish():
 i,x,s=gather()
 print(s)
 for r in sorted(x,key=lambda r:-r['zc']):
  if r['usable'] or r['zc']>6.3:print('+'if r['usable']else'-',r['tic'],r['host'],r['type'],round(r['p'],7),r['nvis'],round(r['zc'],2),round(r['sap_z'],2),round(r['leave'],2),round(r['rr'],2),r['ntest'],r['known'],flush=True)
 if '--save'in sys.argv:
  assert len(i)==check()['n']and not (LATE/'prospective/freeze.json').exists()
  save('summary.csv',i);save('screen.csv',x)
  (LATE/'summary.json').write_text(json.dumps(s,sort_keys=True,indent=2)+'\n')
if __name__=='__main__':finish()
