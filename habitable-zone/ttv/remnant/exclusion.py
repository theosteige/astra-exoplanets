"""Identity and tracking for catalog-only overlaps. No role changes."""
from inventory import *
def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def run():
 targets={r['KIC']:r for r in read(D/'identity.csv')};obs={r['KIC']:r for r in read(D/'receipt.csv')}
 assert len(targets)==len(obs)==12 and set(targets)==set(obs)
 assert assigned().isdisjoint(targets)
 for k,r in targets.items():
  s=obs[k];assert s['survey']==r['survey']and r['train']==s['train']==s['used']and r['test']==s['test']==s['available']and not s['missing']
  assert r['agrees']==r['tm_ok']=='1'
 history={};exceptions=[]
 for program in 'resonance interior companion wide binary relay'.split():
  root=T/program;p=root/'allocation.json';h=digest(p);assert h==(root/'allocation.sha256').read_text().split()[0]
  signed=json.loads(p.read_bytes())['sealed'];proof={}
  for key in ['roles.csv.gz','roster.csv']:
   proof[key]=digest(root/key);assert proof[key]==signed[key]
  old={row['KIC']for row in read(root/'roles.csv.gz')};assert old=={row['KIC']for row in read(root/'roster.csv')} and old.isdisjoint(targets)
  history[program]=dict(allocation=h,proof=proof,KICs=sorted(old))
  if program not in ('resonance','interior','companion'):continue
  key='identity.csv'if program=='companion'else'metadata.csv'
  proof[key]=digest(root/key);assert proof[key]==signed[key]
  for v in read(root/key):
   k=v['KIC']
   if k not in targets:continue
   assert k not in old and targets[k]['TIC']==v['TIC']and targets[k]['GaiaDR3']==v['GaiaDR3']
   exceptions.append(dict(KIC=k,TIC=v['TIC'],GaiaDR3=v['GaiaDR3'],program=program,table=key,previous_catalog_flag=v.get('flags','')))
 assert len(exceptions)==len(set(e['KIC'] for e in exceptions))==9
 z=dict(scope='Only exact catalog self matches omitted. No omission of data positions or quarter assignments.',prior=history,absent_from_prior_roles=sorted(targets),specific_metadata_rows=exceptions)
 (D/'exclusion.json').write_text(json.dumps(z,indent=1)+'\n')
 print('previously tested or in signed science/controls',0,'static self matches',len(exceptions))
if __name__=='__main__':run()
