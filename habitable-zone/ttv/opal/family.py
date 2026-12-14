"""Same signed clocks and coverage cuts for both polarities. No retrieval."""
from freeze_headers import *
from promote import screen
LOCK='28b6c7b3b2e23423d72983f9be1d8f8dcca9c9120c26c89382f9b5581579fe51'
REMOTE='e144b71c6159a91190aee012b637a254ac494495'
WHITELIST={5855479:([-7,-3,1,2],[8]),8611599:([-14,7,15],[9]),12784248:([-6,-3,1,2],[9])}
def phase_trials(obj):return 8192
def requested(root=D):
 with gzip.open(root/'roles.csv.gz','rt')as f:allrows=list(csv.DictReader(f))
 return {k:[v for v in allrows if int(v['KIC'])==k and v['role']=='test'and int(v['quarter'])in qs]for k,(cases,qs)in WHITELIST.items()}
def family(root=D):
 ledger=requested(root)
 frozen={(v['KIC'],v['trial'])for v in screen(root)}
 assert frozen=={(k,j)for k,(jj,q)in WHITELIST.items()for j in jj}
 result={}
 for k,(cases,qs)in WHITELIST.items():
  w=load(root/f'derived/{k}.json');sc=load(root/f'scan/{k}.json')
  assert sc['allocation']==w['allocation']==LOCK and sc['arrays']==w['array_sha256']
  assert [int(v['quarter'])for v in ledger[k]]==qs
  out=[]
  for j in cases:
   a=load(root/f'clock/{k}_{j}/prediction.json')
   assert a['KIC']==k and a['choice']==j and a['allocation']==LOCK
   assert a['trial']==sc['dip'if j>0 else'bright'][abs(j)-1]
   assert a['array_sha256']==w['array_sha256']and a['discovery_sources']=={str(x['q']):x['sha256']for x in w['sources']}
   assert ledger[k]==a['test']
   p=a['prediction'];assert len(p['sample'])==513
   count=len(a['possible']);assert count>=3 and {x['q']for x in a['possible']}==set(qs)
   minimum=dict(n=max(3,(count+1)//2),q=1)
   out.append(dict(KIC=k,choice=j,allocation=LOCK,eligible=True,sign=1 if j>0 else -1,skip=False,label='dimming'if j>0 else'brightening',minimum=minimum,test=ledger[k],prediction=p))
  result[str(k)]=out
 return result
if __name__=='__main__':
 a=family();print('families',len(a),'quarters',sum(len(g[0]['test'])for g in a.values()),'signals',Counter(t['label']for g in a.values()for t in g))
