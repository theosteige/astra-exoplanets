"""Freeze same-photon alternate data requests on supported external/blocked clocks."""
from acquire_ext import ext_sample,obtain
from acquire import *
from collections import Counter
import math
OUT=Path('findings/phase_checks')
def lock():
 prior={int(r['epic'])for r in csv.DictReader(open('findings/identifier_hits.csv'))}
 pair={int(r[k])for r in csv.DictReader(open('findings/pairs.csv'))for k in ['first_epic','second_epic']if float(r['sep_arcsec'])<24}
 result=[];counts=Counter()
 for stage in ['blocked','external']:
  stars=ext_sample(stage)
  data=list(csv.DictReader(Path('tmp',stage,'vet.csv').open()))
  seen=set();eligible=[]
  for q in data:
   e,sg=int(q['epic']),int(q['sign'])
   if e in prior or e in pair or e==234047086 or (e,sg)in seen:continue
   if int(q['bad'])or not .39<float(q['dr'])<1.36 or float(q['chi'])>4.3 or float(q['rad'])>2.65:continue
   if float(q['drop'])<3.30 or min(float(q[k])for k in ['clean','raw','alt'])<5.5:continue
   v=json.loads(Path('tmp/vet',q['file']).read_bytes())['trial']
   if v['hz']=='margin' or v['flags']:continue
   a=stars[e];code=a.train[0];b,m=obtain(stage,e)
   gap=a.kind=='blocked';t0=m['first'];P=v['period']
   n=[j for j in range(-6,40)if t0+28.+v['duration']<v['first']+j*P<t0+47.-v['duration']]if gap else []
   if gap and not n and int(q['nev'])<3:continue
   seen.add((e,sg))
   score=float(q['rate'])+.65*(int(q['nev'])>=3)+.50*(a.r<.30)+.55*(bool(n)or a.kind=='paired11')+.50*(float(q['rad'])<=1.6)
   eligible.append(dict(epic=e,camp=code,stage=stage,kind=a.kind,sign=sg,score=score,tid=a.tid,first=t0,gap_cycles=n,
      trial=v,sff_sha256=m['sha256']))
  for q in sorted(eligible,key=lambda q:-q['score']):
   sg=q['sign'];counts[stage,sg]+=1
   if counts[stage,sg]<=10:result.append(q)
 result.sort(key=lambda x:(-x['sign'],-x['score']))
 f=OUT/'trials.json';raw=(json.dumps(result,indent=1)+'\n').encode()
 if f.is_file():assert f.read_bytes()==raw
 else:write(f,raw)
 print(counts,len(result),sha(raw))
 print([(s['epic'],s['camp'],s['gap_cycles'])for s in result if s['sign']==1][:10])
if __name__=='__main__':lock()
