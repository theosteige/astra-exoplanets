"""Unit checks on artificial windows, both tails, known varying clock and a one-event null."""
from family import *
from verify_score import LC,shape
from test_score import score
import numpy as np
def run(root=D):
 obj=dict(KIC=0,n_science_trials=18,skip=False,sign=1,choice=1,label='unit test',minimum={'n':3,'q':2},use=[1,2,3])
 rng=np.random.default_rng(17432)
 p=52.3;e=800.;d=.196;h=900.;A=.13;B=.038
 z=dict(depth_conditional=[[900.,160.]],jitter_minutes=30.,nominal=[p,e,d],offsets=[A,B],resonance=[3,1,17.2],mean=[p,e,d,h,A,B],sd=[0.,0.,0.,225.,0.,0.],sample=[[p,e,d,A,B]])
 obj['prediction']=z
 frames=[]
 for i in [1,2,3]:
  t=np.arange(e+(i-.40)*p,e+(i+.40)*p,LC)
  y=rng.normal(size=len(t))*310.
  frames.append((dict(q=i,CROWDSAP=1.),t,y,h*shape(t-center(z,i),d)))
 records=[]
 for wave,direction,one in [(1,1,False),(-1,-1,False),(1,-1,False),(-1,1,False),(1,1,True)]:
  curves=[]
  for hdr,t,w,model in frames:
   sig=w+(model if not one or hdr['q']==1 else 0.)
   y=1.e5*(1.-wave*1.e-6*(sig-np.median(sig)));curves.append((hdr,t,y,y))
  result=score(dict(obj,sign=direction,choice=direction),curves);a=result['primary']
  entry=dict(input_sign=wave,target_sign=direction,one=one,z=a.get('z'),tests=result.get('tests',{}),status=result['status'],lpd=result['predictive'])
  records.append(entry);print(entry['status'],round(a['z'],4),[k for k,v in entry['tests'].items()if not v],flush=True)
 assert all(all(v['tests'].values())for v in records[:2])
 assert all(records[j]['lpd'][key]['PDC']>0. and records[j]['lpd'][opposite]['PDC']<0. for j,key,opposite in ((0,'dimming','brightening'),(1,'brightening','dimming')))
 assert all(v['status']=='not recovered'for v in records[2:])
 assert max(abs(records[0]['z']-v['z']*v['input_sign']*v['target_sign'])for v in records[:4])<1e-7
 # A real positive control on four spent discovery quarters, independent of all reserved flux.
 from discovery import loaded
 b=calculate()['8845205'][-1]
 b=dict(b,use=[2,5,8,11])
 pred=score(b,list(loaded(8845205)));primary=pred['primary']
 print('D known inner control',primary['n'],primary['z'],pred['tests'])
 assert primary['z']>12. and primary['signed_z']< -12.
 records.append(dict(input_sign=1,target_sign=1,one=False,z=primary['z'],status=pred['status'],lpd=pred['predictive'],tests=pred['tests'],quarters=b['use']))
 (root/'calibration.json').write_text(json.dumps(records,indent=1)+'\n')
if __name__=='__main__':run()
