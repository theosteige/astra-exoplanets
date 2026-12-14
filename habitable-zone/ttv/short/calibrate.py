"""Discovery-only score tests on real previously published periods and synthetic fixtures."""
from family import *
from verify_score import score,shape,LC
from filtering import mask,residual
from discovery import loaded
import numpy as np,sys,os
from pathlib import Path
def format_one(a):
 q=a['primary']
 return dict(status=a['status'],z=q.get('z'),phase=q.get('p_phase'),bright=q.get('p_bright'),n=q['n'],quarters=q['quarters'],tests=a.get('tests'))
def actual(k,root):
 disk='derived'if k in TRIALS else'cal_data'
 d=root/disk
 for z,t,s,p in loaded(k,d):
  good=np.ones(len(t),bool)
  for p0,e,dur in (()if k==5868793 else mask(k)):good&=abs(residual(t,p0,e))>dur*.87+.5*LC
  yield z,t[good],s[good],p[good]
def check(root,k,j,control=False):
 if control:
  obj=dict(prediction=published(k),minimum=dict(n=2,q=1),requires_both_parities=False)
 else:
  obj=family_obj(k,j);obj=dict(obj,minimum=dict(n=2,q=1))
 data=list(actual(k,root))
 a=score(obj,data,trials=2048)
 file=folder=root/'verification_calibration';folder.mkdir(exist_ok=True)
 b=dict(KIC=k,choice=j,control=control,retrospective=True,**a)
 (folder/f'{k}_{j}.json').write_text(json.dumps(b,indent=1,allow_nan=False)+'\n')
 q=format_one(a);print('CLOCK',k,j,q['status'],q['n'],q['z'],q['phase'],[n for n,v in (q['tests']or{}).items()if not v],flush=True)
def artificial(a,sg):
 p,e,d,h=a['prediction']['nominal']+[a['prediction']['mean'][3]]
 rng=np.random.default_rng(2026121406)
 # Artificial visits, unrelated to actual quarter times. Software polarity unit test only.
 for j,(lo,hi)in enumerate([(-6.47,-.52),(.52,6.47)],1):
  t=np.arange(e+lo*p,e+hi*p,LC)
  noise=rng.normal(0.,h*.32,size=len(t))
  y=1.e5*(1.+(noise-sg*h*shape(residual(t,p,e),d))*1.e-6)
  yield dict(q=j,CROWDSAP=1.),t,y,y
def fixtures(root):
 out={}
 for k,cases in stars():
  for obj in cases:
   outcomes={};tag=f"{k}_{obj['choice']}"
   for sg in (1,-1):
    a=score(obj,list(artificial(obj,sg)),trials=2048)
    outcomes[str(sg)]=format_one(a)
   print('FIXTURE',tag,[(s,t['status'],t['z'])for s,t in outcomes.items()],flush=True)
   assert outcomes['1']['status']=='recovered for follow-up' and outcomes['-1']['status']=='not recovered'
   assert outcomes['1']['z']>4.2 and outcomes['-1']['z']< -4.2
   out[tag]=outcomes
 (root/'fixtures.json').write_text(json.dumps(out,indent=1,allow_nan=False)+'\n')
def main(root):
 for k in [5868793,*[int(t['KIC'])for t in rows(BASE/'controls.csv')]]:check(root,k,0,True)
 for k,cases in stars():
  if k!=5868793:
   for c in cases:check(root,k,c['choice'])
 fixtures(root)
if __name__=='__main__':main(Path(os.environ.get('SHORT_ROOT',str(BASE))))
