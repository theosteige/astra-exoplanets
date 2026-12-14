"""A sign-symmetric prefilter. Calendar opportunities do not guarantee useful held observations."""
from design import *
from collections import Counter
import os,sys
def screen(root=D):
 hosts=index('roster.csv');models=read(D/'model.json');out=[]
 for v in rows(root/'evidence.csv.gz'):
  k=v['KIC'];P=float(v['P'])
  if int(v['events'])<2 or int(v['quarters'])<2 or int(v['predicted_n'])<2 or int(v['predicted_q'])<2:continue
  if min(float(v['nominal'])/5.85,float(v['sap_z'])/4.6,float(v['loo'])/3.25,float(v['loq'])/2.5,float(v['predicted_z'])/4.3,float(v['safe_z'])/4.9)<1.:continue
  if not .32<float(v['dur_rt'])<1.48 or float(v['chi'])>2.6 or abs(float(v['oddeven']))>2.65:continue
  if abs(float(v['max_share']))>.79 or float(v['neff'])<1.56:continue
  est={n:float(v['rp'])*w[3]/float(hosts[k]['R'])for n,w in models[k].items()if w[0]<=P<=w[1]}
  if not est or not 0.<min(est.values())<=2.60:continue
  # The 0.10 R_Earth margin allows for profile and host uncertainty at screening.
  out.append(dict(KIC=int(k),trial=int(v['choice'])*int(v['sign']),radius_min=min(est.values()),all_hz=v['full_band']=='True',n=int(v['events']),ntest=int(v['predicted_n']),**{u:float(v[u])for u in 'P E hours rp dur_rt nominal sap_z loo predicted_z chi oddeven'.split()}))
 return out
if __name__=='__main__':
 root=Path(os.environ.get('ELONGATED_ROOT',str(D)));x=screen(root);p=root/'shortlist.json'
 if sys.argv[1:]==['write']:
  if p.exists():assert read(p)==x
  else:p.write_text(json.dumps(x,indent=1,allow_nan=False)+'\n')
 else:assert read(p)==x
 if sys.argv[1:]==['clocks']:
  from clock import build
  for v in x:
   k,j=v['KIC'],v['trial']
   if not (root/f'clock/{k}_{j}/prediction.json').exists():build(k,j,root,write_grid=False)
 print('retained',len(x),Counter(v['trial']>0 for v in x),'by target',Counter(v['KIC']for v in x))
