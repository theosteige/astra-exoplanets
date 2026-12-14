"""Compact human review list. All measures are exploratory."""
from pathlib import Path
import csv,json,sys
from collections import Counter

def select(ledger,n=15):
 rows=list(csv.DictReader(Path(ledger).open()))
 listed={int(q['epic'])for q in json.loads(Path('findings/multi_checks/trials.json').read_bytes())}
 registry={int(q['epic']):q['identifier_hits']for q in csv.DictReader(open('findings/identifier_hits.csv'))}
 pairs=list(csv.DictReader(open('findings/pairs.csv')))
 flagged={int(q[k+'_epic']) for k in ['first','second'] for q in pairs if q[k+'_reserved_'+('second'if k=='first'else'first')+'_training']}
 counts=Counter()
 for row in rows:
  sg=int(row['sign']);e=int(row['epic'])
  if e in listed or e in (212563954,):continue
  if int(row['bad'])or float(row['dr'])<.40 or float(row['dr'])>1.35 or float(row['chi'])>4.3 or float(row['rad'])>2.65:continue
  if float(row['drop'])<3.30 or min(float(row[k])for k in ['clean','raw','alt'])<5.5:continue
  d=json.loads(Path('tmp/vet',row['file']).read_text());v=d['trial']
  if v['hz']=='margin':continue
  counts[sg]+=1
  if sg!=1 or counts[1]>n:continue
  print(e,int(v['tid']),*[round(float(row[k]),2)for k in 'p rad flux nev dr raw drop rate'.split()],round(v['opp'],2),v['test'],'pair'if e in flagged else '',registry.get(e,''),v['flags'],flush=True)
 print(dict(counts),flush=True)
if __name__=='__main__':select(sys.argv[1],*map(int,sys.argv[2:]))
