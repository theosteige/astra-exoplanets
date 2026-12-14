"""Static truncated positive control clocks from previous Frontier discovery only."""
from design import *
def run():
 f=TT/'frontier'
 pub=rows(f/'published.csv');roster=rows(f/'roster.csv')
 d=[];clocks=read(f/'allocation.json');h=digest(f/'allocation.json')
 assert h=='d76b9552d6dc9d6d8214b9ad8e3010ba5de95382ae1186a3c7b1def014324389'
 assert digest(f/'roster.csv')==clocks['sealed']['roster.csv']and digest(f/'published.csv')==clocks['sealed']['published.csv']
 for r in roster:
  if r['category']!='control':continue
  k=r['KIC'];det=[t for t in pub if t['kepid']==k and t['recover']=='True'];assert len(det)==1
  p=det[0];observations=list(map(int,r['train'].split()))
  # Four tightly spaced Q2–17 discovery visits. Strong preference for seasons near Q7.
  options=itertools.combinations([z for z in observations if 2<=z<=16],4)
  choose=min(options,key=lambda t:(max(t)-min(t),abs(sum(t)/4.-7.),sum(t)))
  assert not set(choose).intersection(map(int,r['test'].split()))
  path=f/f'derived/{k}.json';receipt=read(path)
  assert receipt['allocation']==h and set(t['q']for t in receipt['sources'])==set(observations)
  d.append(dict(KIC=k,quarter_subset=' '.join(map(str,choose)),full_train=r['train'],P=p['koi_period'],E=p['koi_time0bk'],hours=p['koi_duration'],depth=p['koi_depth'],name=p['kepler_name'],T=r['T'],R=r['R'],M=r['M'],allocation=h,receipt=digest(path),product=receipt['product']))
 assert len(d)==7;save(D/'controls.csv',d);save(D/'control_clocks.csv',pub)
 print('Previously opened discovery controls',[(t['KIC'],t['quarter_subset'])for t in d])
if __name__=='__main__':run()
