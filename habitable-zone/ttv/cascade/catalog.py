"""Collect aggregate cross-identifications, astrometry and nearby source lists."""
from survey_metadata import *
from collections import Counter
import math,sys,os
K=D.parent.parent/'refs/kepler'
def read(p):
 a=gzip.decompress(p.read_bytes())if p.name.endswith('.gz')else p.read_bytes()
 if p.parent==K:
  assert digest(a)==json.loads(Path(str(p)+'.meta').read_text())['sha256']
 x=a.decode('utf-8-sig')
 if '.tsv'in p.name:
  lines=[v for v in x.splitlines()if v.strip()and not v.startswith('#')]
  return [{k:(v or '').strip()for k,v in row.items()}for row in csv.DictReader([lines[0]]+lines[3:],delimiter='\t')]
 return list(csv.DictReader(io.StringIO(x)))
def write(p,out):
 with p.open('w')as f:
  q=csv.DictWriter(f,fieldnames=list(dict.fromkeys(k for r in out for k in r)));q.writeheader();q.writerows(out)
