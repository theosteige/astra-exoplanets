"""Collect public target metadata for trial subjects. No photometric or uploaded files are opened."""
from late_roster import read,LATE,save,digest
from pathlib import Path
import json,sys,time
import prior_art as public
def run():
 stars={int(x['tic']):x for x in read('late/stars.csv')};table=[];ids=set()
 for f in (LATE/'survey').glob('*.json'):
  for r in json.loads(f.read_bytes())['screen']:
   if r['usable']:ids.add(r['tic'])
 for t in sorted(ids):
  root=Path('prior_art')/str(t);path=root/'metadata.json'
  if not path.exists():
   try:public.check(t,stars[t]['name']);time.sleep(.35)
   except Exception as e:
    print(t,str(e)[:100],flush=True)
    table.append(dict(tic=t,name=stars[t]['name'],url='',utc='',sha256='',models='',files='',tags='',reports='',status='failed'));continue
  meta=json.loads(path.read_bytes());raw=root/'exofop.json';origin=json.loads((root/'exofop.json.origin').read_bytes())
  assert digest(raw)==meta['sha256']==origin['sha256']
  periods=sorted(set(str(q.get('per',''))for q in meta['planet_parameters']))
  table.append(dict(tic=t,name=stars[t]['name'],url=origin['url'],utc=origin['utc'],sha256=origin['sha256'],models=' '.join(periods),files=len(meta['uploaded_files']),tags=len(meta['tags']),reports=' '.join(k['url']for k in meta['reports']),status='ok'))
  print(t,periods,len(meta['uploaded_files']),len(meta['reports']),flush=True)
 if table:save('records.csv',table)
if __name__=='__main__':run()
