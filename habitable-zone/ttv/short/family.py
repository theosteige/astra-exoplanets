"""Fixed scientific hypotheses and one previously cataloged positive-control clock."""
from discovery import H,BASE,load,digest,allocation
from design import rows
import csv,json,gzip
TRIALS={9396972:[1,3],9475080:[1],1293177:[1],5868793:[0]}
MINIMUM={(9396972,1):(4,2),(9396972,3):(2,2),(9475080,1):(2,1),(1293177,1):(2,1),(5868793,0):(9,2)}
def published(k):
 tables=['published.csv']if k==5868793 else ['control_clocks.csv']
 x=next(w for w in rows(BASE/tables[0])if int(w['kepid'])==k and (k==5868793 or w['recover']=='True'))
 p,e,d,h=map(float,[x['koi_period'],x['koi_time0bk'],x['koi_duration'],x['koi_depth']]);d/=24.
 return dict(nominal=[p,e,d],sample=[[p,e,d]],mean=[p,e,d,h],sd=[0.,0.,0.,.35*h],published=x)
def family_obj(k,n):
 assert n in TRIALS[k]
 if n:
  a=load(BASE/f'clock/{k}_{n}/prediction.json')
  assert a['allocation']==H and a['KIC']==k and a['choice']==n
 else:
  assert k==5868793
  w=load(BASE/f'derived/{k}.json')
  keys=[t for t in rows(BASE/'roles.csv.gz')if t['KIC']==str(k)and t['role']=='test']
  a=dict(KIC=k,choice=0,allocation=H,discovery_sources={str(x['q']):x['sha256']for x in w['sources']},array_sha256=w['array_sha256'],prediction=published(k),test=keys)
 z,b=MINIMUM[k,n]
 return dict(**a,minimum=dict(n=z,q=b),requires_both_parities=bool(k==9396972 and n==1),label='known positive'if n==0 else 'discovery forecast')
def stars():
 for k,j in TRIALS.items():
  yield k,[family_obj(k,n)for n in j]
