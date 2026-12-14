"""Check the ten static pilot KICs against signed prior allocations, without accessing any arrays."""
from pilot import *
def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def examine():
 spec={a['KIC']:a for a in read(D/'identity.csv')};assert len(spec)==10
 obs={a['KIC']:a for a in read(D/'receipt.csv')}
 assert set(spec)==set(obs)and assigned().isdisjoint(spec)
 for k,s in spec.items():
  t=obs[k];assert s['survey']==t['survey']and s['train']==t['train']==t['used']and s['test']==t['test']==t['available']and not t['missing']
  assert s['agrees']==s['tm_ok']=='1'
 prior={};exceptions=[]
 for z in ['resonance','interior','companion','wide','binary']:
  path=T/z;m=path/'allocation.json';sha=digest(m);assert sha==(path/'allocation.sha256').read_text().split()[0]
  signed=json.loads(m.read_bytes())['sealed']
  pair={};a,b=path/'roster.csv',path/'roles.csv.gz'
  for f in [a,b]:
   pair[f.name]=digest(f);assert signed[f.name]==pair[f.name]
  known=set(v['KIC']for v in read(a));listed=set(v['KIC']for v in read(b))
  assert known==listed and known.isdisjoint(spec)
  prior[z]=dict(sha256=sha,seal=pair,KICs=sorted(known))
  if z=='resonance':
   p=path/'metadata.csv';assert digest(p)==signed[p.name]
   prior[z]['metadata']=digest(p)
   for r in read(p):
    k=r['KIC']
    if k in spec:
     assert k not in listed and r['GaiaDR3']==spec[k]['GaiaDR3'] and r['TIC']==spec[k]['TIC']
     exceptions.append(dict(KIC=k,TIC=r['TIC'],GaiaDR3=r['GaiaDR3'],veto=r['flags']))
 assert len(exceptions)==8,len(exceptions)
 data=dict(scope='Only exact prior resonance static cross-identifications may be exempted. Prior D/T assignments for Kepler and Temper still apply without change. Other prior coordinates remain vetoes.',prior=prior,absent_from_prior_roles=sorted(spec),specific_metadata_rows=exceptions)
 (D/'exclusion.json').write_text(json.dumps(data,indent=1)+'\n')
 print('Overlap with five prior science rosters',0,'static resonance only',exceptions)
if __name__=='__main__':examine()
