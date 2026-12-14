"""Exploratory comparison including both signs, frozen before any verification flux."""
from freeze_headers import *
def screen(root=D):
 states=keyed(root/'roster.csv');models=load(root/'model.json');choices=[]
 with gzip.open(root/'evidence.csv.gz','rt')as s:ev=list(csv.DictReader(s))
 for r in ev:
  k=r['KIC']
  if int(r['events'])<3 or int(r['predicted_n'])<2 or int(r['predicted_q'])<2 or r['full_band']!='True':continue
  if min(float(r['nominal'])/5.5,float(r['sap_z'])/5.,float(r['loo'])/4.35,float(r['predicted_z'])/4.)<1.:continue
  if float(r['chi'])>2. or not .3<float(r['dur_rt'])<1.5 or abs(float(r['oddeven']))>2.5:continue
  radius=float(r['rp'])*min(z[3]for z in models[k].values())/float(states[k]['R'])
  if radius>2.5:continue
  choices.append(dict(KIC=int(k),trial=int(r['choice'])*int(r['sign']),radius_min=radius,**{v:float(r[v])for v in 'P E hours rp dur_rt nominal sap_z loo predicted_z chi oddeven'.split()}))
 assert len(choices)==14
 assert sum(q['trial']>0 for q in choices)==5
 return choices
if __name__=='__main__':
 a=screen()
 if sys.argv[1:]==['write']:table(D/'shortlist.csv',a)
 elif sys.argv[1:]==['clocks']:
  from clock import build
  for v in a:
   k,j=v['KIC'],v['trial']
   if not (D/f'clock/{k}_{j}/prediction.json').exists():build(k,j,D,write_grid=True)
 else:assert rows(D/'shortlist.csv')==[{k:str(v)for k,v in z.items()}for z in a]
 print('signed families',Counter(x['KIC']for x in a))
