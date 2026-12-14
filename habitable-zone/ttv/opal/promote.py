"""Exploratory symmetric power screen. A cap per target avoids assigning many noise clocks."""
from freeze_headers import *
from collections import defaultdict
def screen(root=D):
 groups=defaultdict(list)
 with gzip.open(root/'evidence.csv.gz','rt')as s:ev=list(csv.DictReader(s))
 for r in ev:
  k=int(r['KIC'])
  if int(r['events'])<3 or int(r['predicted_n'])<3 or r['full_band']!='True':continue
  if (int(r['quarters'])<2 and k!=10273058)or float(r['median'])<=0.:continue
  if min(float(r['nominal'])/5.5,float(r['sap_z'])/5.,float(r['loo'])/4.1,float(r['predicted_z'])/3.35)<1.:continue
  if float(r['chi'])>2. or not .30<float(r['dur_rt'])<1.5 or abs(float(r['oddeven']))>2.5:continue
  if float(r['rp'])>2.5:continue
  criterion=.37*float(r['rank'])+.24*min(float(r['safe_z']),float(r['sap_z']))+.27*float(r['loo'])+.12*float(r['loq'])
  choice=int(r['choice']);sign=int(r['sign'])
  groups[k,sign].append(dict(KIC=k,trial=choice*sign,criterion=criterion,**{q:float(r[q])for q in 'P E hours rp dur_rt nominal sap_z loo predicted_z chi oddeven'.split()}))
 return [v for key in sorted(groups)for v in sorted(groups[key],key=lambda t:-t['criterion'])[:2]]
if __name__=='__main__':
 a=screen()
 if sys.argv[1:]==['write']:table(D/'shortlist.csv',a)
 elif sys.argv[1:]==['clocks']:
  from clock import build
  for v in a:build(v['KIC'],v['trial'],D)
 elif sys.argv[1:]==['preview']:
  for q in a:print(*(round(v,4)for v in q.values()))
 else:assert rows(D/'shortlist.csv')==[{k:str(v)for k,v in z.items()}for z in a]
 print('signed families',Counter(x['KIC']for x in a))
