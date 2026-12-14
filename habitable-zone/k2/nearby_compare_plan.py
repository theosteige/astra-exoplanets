"""Freeze matched-sign discovery diagnostics before requesting raw and PDC reductions."""
import csv,json
from pathlib import Path
from nearby_fetch import OUT,SPLIT,roster
from acquire import sha,stamp,write
from check_products import address
ROOT=Path('findings/nearby/alternate')
LIST=ROOT/'clocks.json'
BASE=ROOT.parent/'sff_first/comparisons.csv'
def prepare():
 stars=roster();entries=[]
 for sign in (1,-1):
  seen=set()
  for row in csv.DictReader(BASE.open()):
   if int(row['sign'])!=sign or int(row['n_sff'])<3 or float(row['rp'])>2.55 or not row['z_fcor']:continue
   e=int(row['epic'])
   if e in seen:continue
   seen.add(e);s=stars[e];c=s.train[0]
   entries.append(dict(epic=e,tid=s.tid,camp=c,predicted=address(e,c,'mast'),first=float(row['first']),period=float(row['p']),duration=float(row['duration']),sign=sign))
   if len(seen)==6:break
 t=json.loads(LIST.read_bytes())['utc']if LIST.exists()else stamp()
 m=dict(utc=t,method='Top six per sign in the SFF-first comparison, at least three measured events, nominal radius up to 2.55 R_Earth. Alternate measurements of the same discovery photons. No independent recovery.',selection=SPLIT,comparison_sha256=sha(BASE.read_bytes()),entries=entries)
 b=(json.dumps(m,indent=2)+'\n').encode()
 if LIST.is_file():assert b==LIST.read_bytes()
 else:write(LIST,b)
 print(sha(b),[(a['epic'],a['camp'])for a in entries])
if __name__=='__main__':prepare()
