"""Four hypotheses in one family plus the two known planets of Kepler-378."""
from discovery import H,BASE,load,digest,allocation
from design import rows
import csv,json,gzip
TRIALS={9718066:[1,2,0,-1],10328699:[1],9015810:[1]}
MINIMUM={(9718066,1):(2,2),(9718066,2):(3,3),(9718066,0):(10,3),(9718066,-1):(7,3),(10328699,1):(3,3),(9015810,1):(2,2)}
def published(k,j=0):
 x=[w for w in rows(BASE/'controls.csv')if int(w['kepid'])==k][-j]
 p,e,d,h=map(float,[x['koi_period'],x['koi_time0bk'],x['koi_duration'],x['koi_depth']]);d/=24.
 return dict(nominal=[p,e,d],sample=[[p,e,d]],mean=[p,e,d,h],sd=[0.,0.,0.,.35*h],published=x)
def family_obj(k,n):
 assert n in TRIALS[k]
 if n>0:
  a=load(BASE/f'clock/{k}_{n}/prediction.json')
  assert a['allocation']==H and a['KIC']==k and a['choice']==n
  skip=False
 else:
  assert k==9718066
  w=load(BASE/f'derived/{k}.json')
  keys=[t for t in rows(BASE/'roles.csv.gz')if t['KIC']==str(k)and t['role']=='test']
  a=dict(KIC=k,choice=n,allocation=H,discovery_sources={str(x['q']):x['sha256']for x in w['sources']},array_sha256=w['array_sha256'],prediction=published(k,n),test=keys)
  skip=a['prediction']['published']['kepler_name']
 z,b=MINIMUM[k,n]
 return dict(**a,minimum=dict(n=z,q=b),skip=skip,requires_both_parities=bool(k==9718066 and n==2),label='known positive'if n<=0 else 'discovery forecast')
def stars():
 for k,j in TRIALS.items():
  yield k,[family_obj(k,n)for n in j]
