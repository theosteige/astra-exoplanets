"""Distill only earlier peer assignments and whether any were promoted for inspection."""
from freeze_headers import *
A=D.parent.parent/'astra-exoplanets/habitable-zone'
def collect():
 roles={};art={};opens=[]
 u=rows(D/'headers.csv');peers={t['KIC']for t in u if t['role']=='prior_geometry'}
 ledger=load(D/'guards.json')['inputs']
 for name in ('kepler','temper'):
  p=A/name/'roster.csv.gz';f='PROJECT/astra-exoplanets/habitable-zone/'+name+'/roster.csv.gz'
  assert digest(p)==ledger[f]['sha256']
  art[f]=digest(p)
  with gzip.open(p,'rt')as stream:
   for r in csv.DictReader(stream):
    k=r['KIC']
    if k not in peers:continue
    assert k not in roles
    roles[k]=dict(source=name,train=list(map(int,r['train'].split())),test=list(map(int,r['test'].split())))
  for p in sorted((A/name).glob('*/prospective.json')):
   art['PROJECT/astra-exoplanets/habitable-zone/'+str(p.relative_to(A))]=digest(p)
   for r in load(p)['targets']:
    k=str(r['KIC'])
    if k in peers:opens.append((k,p.parent.name,r['test']))
 assert set(roles)==peers
 z=[]
 for v in u:
  if v['role']!='prior_geometry':continue
  k=v['KIC'];q=int(v['q']);a=roles[k]
  assert (q in a['train'])!=(q in a['test'])
  z.append(dict(KIC=v['pair'],quarter=q,peer=k,previous=a['source'],assignment='train'if q in a['train']else'test',promoted=int(any(k==j and q in trials for j,n,trials in opens))))
 print('peer tables',len(art),'promoted',opens,'roles',Counter(r['assignment']for r in z))
 return art,z
if __name__=='__main__':
 a,z=collect()
 save(D/'earlier.json',a);table(D/'peer_roles.csv',z)
