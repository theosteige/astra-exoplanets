"""Filter two parent public-research metadata files for the three already spent controls only."""
from freeze import *
REFS={'prospective.json':'ac1a9bc738eb320f10b616c32ecf0a533596612c5409027bd0af7d924d0c311d','blind/receipts.json':'d78cc507d1ff2b5b7f01a97255941318016caf57c9079d4be2eae90521177350'}
def validate(root):
 v=load(root/'spent.json')
 assert v['sha256']==REFS and set(v['control'])==set(CTRL)and len(CTRL)==3
 r={q['KIC']:q for q in read(root/'roster.csv')};total=0
 for k,z in v['control'].items():
  assert z['name']==CTRL[k]==r[k]['control']
  assert z['D']==list(map(int,r[k]['train'].split()))and not r[k]['test']
  assert not set(z['D'])&set(z['H']) and sorted(z['H'])==sorted(m['QUARTER'] for m in z['receipt'])
  assert all(str(m['KEPLERID'])==k and m['DATA_REL']==25 and m['checksums']==3 and m['valid']>0 and re.fullmatch(r'[a-f0-9]{64}',m['sha256']) for m in z['receipt'])
  total+=len(z['H'])
 assert total==12
 return v
def generate(root=D):
 p=root.parent.parent/'astra-exoplanets/habitable-zone/kepler/first'
 assert all(digest(p/n)==h for n,h in REFS.items())
 controls={}
 for r in load(p/'prospective.json')['targets']:
  k=str(r['KIC'])
  if k not in CTRL:continue
  assert k not in controls
  controls[k]=dict(name=CTRL[k],D=r['train'],H=r['test'],receipt=[])
 for z in load(p/'blind/receipts.json'):
  k=str(z['KEPLERID'])
  if k in controls:controls[k]['receipt'].append(z)
 save(root/'spent.json',dict(sha256=REFS,scope='Retrospective known controls, previously spent dates only. No science holdout access.',control=controls))
 validate(root)
if __name__=='__main__':generate()
