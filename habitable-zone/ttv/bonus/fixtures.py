"""Completely artificial sign controls for the forecast code. No reserve files."""
from pathlib import Path
import numpy as np,json,sys
from filtering import LC,shape
from verify_score import score
from contrast import rivals,decision
from discovery import BASE,load
def synth(pred,sign):
 p,e,d,depth=pred['mean']
 rng=np.random.default_rng(211718)
 for j,n in enumerate([-4,-2,1,3,5],1):
  center=e+n*p
  t=np.arange(center-.48*p,center+.48*p,LC)
  noise=rng.normal(0.,depth*.41,size=len(t))
  y=1.e5*(1.+(noise-sign*depth*shape(t-center,d))*1.e-6)
  yield dict(q=j,CROWDSAP=1.),t,y,y
def check(pred):
 out={}
 for sign in [1,-1]:
  r=score(pred,synth(pred,sign))
  p=r['primary'];out[str(sign)]=dict(status=r['status'],n=p['n'],z=p['z'],p_phase=p['p_phase'],p_bright=p['p_bright'],valid=p['phase_draws'],tests=r['tests'])
 assert out['1']['status']=='recovered for follow-up'and out['-1']['status']=='not recovered'
 assert out['1']['z']>4. and out['-1']['z']< -4.
 return out
def run(k):
 folder=BASE/'forecast'/str(k)
 assert not(folder/'lock.json').exists()
 pred=load(folder/'prediction.json')['prediction']
 out=check(pred)
 extra=rivals(k,pred,list(synth(pred,1)))
 fake=dict(status='recovered for follow-up',primary=dict(z=out['1']['z']))
 neg=dict(status='not recovered')
 out['rivals']={t:dict(z=r['psf'].get('z'),n=r['psf']['n'])for t,r in extra.items()}
 out['positive_status']=decision(fake,neg,extra)
 assert decision(fake,fake,extra)=='brightening veto'
 assert decision(fake,neg,dict(extra,lead=dict(psf=dict(covered=True,z=-30.))))=='brightening shoulder veto'
 if k==5357887:
  test=dict(lead=dict(psf=dict(covered=False)),trail=dict(psf=dict(covered=False)),fourth=dict(psf=dict(covered=True,z=5.)))
  assert decision(fake,neg,test)=='shorter alias unresolved'
 (folder/'fixtures.json').write_text(json.dumps(dict(type='synthetic software checks only',results=out),indent=1,allow_nan=False)+'\n')
 print(k,'artificial polarity check',[(x['n'],round(x['z'],3),x['status'])for x in [out['1'],out['-1']]],flush=True)
if __name__=='__main__':
 for k in map(int,sys.argv[1:]):run(k)
