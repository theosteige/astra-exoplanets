"""Signed selection for additional same-photon EVEREST checks on C5+C18 only."""
from acquire import *
from collections import Counter
OUT=Path('findings/pdc_triage')
def select():
 ledger=Path('tmp/pdc/joint.csv')
 hits={int(r['epic']):r['identifier_hits']for r in csv.DictReader(open('findings/identifier_hits.csv'))}
 seen=set();n=Counter();samples=[]
 early={r['epic']for r in json.loads(Path('findings/multi_checks/trials.json').read_bytes())}
 for row in csv.DictReader(ledger.open()):
  e=int(row['epic']);sg=int(row['sign'])
  if sample()[e].train!=(5,18)or sample()[e].test!=(16,) or e in early:continue
  if min(int(row['n0']),int(row['n1']),int(row['agree']))<3 or min(float(row[k])for k in ('drop0','drop1'))<3.:continue
  if min(float(row[k])for k in ('z0','z1'))<5. or float(row['dis'])>3. or float(row['score'])<3.8:continue
  b=json.load(open('tmp/pdc/trials/'+row['file']))
  v=b['trial']
  if (e,sg)in seen or v['flags'] or e in hits:continue
  if max(q['chi']for q,ev in b['fits'][:2])>4.:continue
  n[sg]+=1;seen.add((e,sg))
  if n[sg]<=15:samples.append(dict(epic=e,sign=sg,rank=n[sg],trial=v,ledger=row))
 data=(json.dumps(samples,indent=1)+'\n').encode();f=OUT/'trials.json'
 if f.exists():assert data==f.read_bytes()
 else:write(f,data)
 print(n,len(samples),sha(data),flush=True)
if __name__=='__main__':select()
