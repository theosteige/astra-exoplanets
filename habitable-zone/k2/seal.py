"""Seal a set of ranked discovery peaks. Never overwrite an existing seal."""
from joint import *
from shortlist import OUT
def controls():
 a=[]
 for v in csv.DictReader((OUT/'positive.csv').open()):
  r=sample()[int(v['epic'])]
  if not r.test or v['found']!='True':continue
  rec={k:float(v[k])for k in KEYS};rec['sign']=1;rec['rank']=int(v['rank'])
  a.append((v['name'],r,rec))
 return a
def seal(root,rows,protocol):
 root=Path(root);root.mkdir(parents=True,exist_ok=True)
 if (root/'seal.json').exists():raise ValueError('seal already exists')
 data=[]
 pins=['acquire.py','search.py','sequence_k2.cpp','joint.py','heldout.py','seal.py','design/split.json',str(protocol)]
 def add(p,obj):
  b=(json.dumps(obj,indent=2,allow_nan=False)+'\n').encode()
  write(root/p,b);pins.append(str(root/p))
 for i,(label,r,rec)in enumerate(rows):
  if any(paths(r.epic,c,'test')[0].exists()for c in r.test):raise ValueError('campaign already accessed')
  vals,s=fit(r,rec)
  v=dict(epic=r.epic,label=label,train=r.train,test=r.test,sign=rec['sign'],discovery=rec,
     fit=s,draws=f'{r.epic}_{i:03d}.csv')
  data.append(v)
  np.savetxt(root/v['draws'],vals,header='epoch_bkjd,period_d,duration_d,ingress_fraction,depth_ppm',comments='',delimiter=',',fmt='%.13g')
  pins.append(str(root/v['draws']))
  print(label,rec['period'],round(s['ess']),flush=True)
 add('predictions.json',data)
 lock=dict(utc=stamp(),split_sha256=LOCK,inputs={p:sha(Path(p).read_bytes())for p in pins})
 add('seal.json',lock);print(sha((root/'seal.json').read_bytes()),flush=True)
if __name__=='__main__':seal('findings/controls',controls(),'control_protocol.md')
