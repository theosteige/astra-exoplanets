"""The signed family uses the same clocks, coverage and scoring for both search directions."""
from freeze_headers import *
from promote import screen
LOCK='458cfbd0167a70d02ee6a73216df24df1d2e9b0014f93467d2aab6ddbb1db76a'
REMOTE='c2ce7fa9690f89c878288a9426014bdb0e98674b'
WHITELIST={10793172:([-5],[4,9]),10789803:([-1],[3,8,13,16]),9266431:([-17,-18],[7,9,16]),8228998:([6,8],[3,5]),7286173:([-13,0],[4,15]),8036287:([4,7,0],[3,13]),2970670:([2],[2,5]),9508904:([1,-1,-3,-8,-9],[6,9])}
def phase_trials(obj):
 if not obj['eligible']:return 4096
 p=obj['prediction']['nominal'][0]
 return 65536 if p>=200 else (32768 if p>=100 else 16384)
def requested(root=D):
 with gzip.open(root/'roles.csv.gz','rt')as f:allrows=list(csv.DictReader(f))
 return {k:[v for v in allrows if int(v['KIC'])==k and v['role']=='test'and int(v['quarter'])in qs]for k,(cases,qs)in WHITELIST.items()}
def reference(k,root=D):
 x=next(r for r in rows(root/'kois.csv')if int(r['kepid'])==k and r['koi_disposition']=='CONFIRMED')
 p,e,d,h=map(float,[x['koi_period'],x['koi_time0bk'],x['koi_duration'],x['koi_depth']]);d/=24.
 return dict(nominal=[p,e,d],sample=[[p,e,d]],mean=[p,e,d,h],sd=[0.,0.,0.,.35*h],published=x)
def family(root=D):
 ledger=requested(root)
 frozen={(v['KIC'],v['trial'])for v in screen(root)}
 assert frozen=={(k,j)for k,(jj,q)in WHITELIST.items()for j in jj if j!=0 and (k,j)!=(8036287,7)}
 result={}
 for k,(cases,qs)in WHITELIST.items():
  w=load(root/f'derived/{k}.json');sc=load(root/f'scan/{k}.json')
  assert sc['allocation']==w['allocation']==LOCK and sc['arrays']==w['array_sha256']
  assert [int(v['quarter'])for v in ledger[k]]==qs
  out=[];covered=set()
  for j in cases:
   if j:
    a=load(root/f'clock/{k}_{j}/prediction.json')
    assert a['KIC']==k and a['choice']==j and a['allocation']==LOCK
    assert a['trial']==sc['dip'if j>0 else'bright'][abs(j)-1]
    assert a['array_sha256']==w['array_sha256']and a['discovery_sources']=={str(x['q']):x['sha256']for x in w['sources']}
    assert all(x in a['test']for x in ledger[k])
    p=a['prediction'];assert len(p['sample'])==513
    count=len(a['possible']);seen={x['q']for x in a['possible']};assert seen<=set(qs)
    eligible=(k,j)in frozen
    if eligible:
     covered.update(seen);assert len(seen)>=2
    minimum=dict(n=max(2,(count+1)//2),q=2)
    label=('prospective dimming'if j>0 else'prospective brightening')if eligible else 'one opportunity, descriptive only'
    skip=False
   else:
    p=reference(k,root);minimum=dict(n=(18 if k==8036287 else 2),q=2)
    label='known positive';skip=p['published']['kepler_name'];eligible=False
   out.append(dict(KIC=k,choice=j,allocation=LOCK,eligible=eligible,sign=1 if j>=0 else -1,skip=skip,label=label,minimum=minimum,test=ledger[k],prediction=p))
  assert covered==set(qs)
  result[str(k)]=out
 return result
if __name__=='__main__':
 a=family()
 print('families',len(a),'quarters',sum(len(g[0]['test'])for g in a.values()),'signals',Counter(t['label']for g in a.values()for t in g))
