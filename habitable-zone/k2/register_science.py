"""Register a named K2 science test before retrieving any of its assigned test bytes."""
from pathlib import Path
from acquire import A,sha,json,write,csv
from seal import seal
from inspect_211756629 import load_trial,ROOT

def prepare():
 r,v=load_trial()
 if (ROOT/'c16'/'seal.json').exists():raise RuntimeError('already sealed')
 pairs=list(csv.DictReader(Path('findings/pairs.csv').open()))
 assert not any(str(r.epic)in (p['first_epic'],p['second_epic'])for p in pairs)
 assert not any(p['epic']==str(r.epic) for p in csv.DictReader(Path('findings/identifier_hits.csv').open()))
 meta={}
 for f in [*(A/'records'/str(r.epic)).glob('*.json'),*(A/'checks'/str(r.epic)).glob('*.json')]:
  if f.name=='summary.json':continue
  q=json.loads(f.read_text());p=f.with_suffix('')
  if 'sha256'not in q:continue
  assert sha(p.read_bytes())==q['sha256']
  meta[p.name]={k:q[k]for k in ['url','time','sha256','size']}
 write(ROOT/'metadata.json',(json.dumps(meta,indent=2,sort_keys=True)+'\n').encode())
 pins=[ROOT/f for f in ['discovery.json','events.csv','series.csv','metadata.json','protocol.md']]
 pins+=[Path('findings/pairs.csv'),Path('findings/identifier_hits.csv'),Path('inspect_211756629.py'),Path('register_science.py')]
 decision=ROOT/'registration.json'
 write(decision,(json.dumps(dict(inputs={str(p):sha(p.read_bytes())for p in pins}),indent=2)+'\n').encode())
 seal(ROOT/'c16',[('EPIC 211756629 32.175 d hypothesis',r,v)],decision)
if __name__=='__main__':prepare()
