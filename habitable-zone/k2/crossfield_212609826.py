"""Identify the sole public K2phot upload and inspect its provenance comments.
Only the timestamp column is necessary to identify the campaign. This file
is never used as a source of a fresh or independent transit detection.
"""
import json,csv,sys
from pathlib import Path
from prep import get,sha
E=212609826
ROOT=Path('findings/secondary')/str(E)/'c17'
def check():
 d=ROOT/'registration.json'
 assert sha(d.read_bytes())=='1cde5cd2597a9370e936c31251fc6874a57fd912ed8a951192f14c8504587c25'
 doc=json.loads(d.read_bytes())
 target=f'records/{E}/212609826P-ic20150523a.csv'
 b=get(target,doc['upload'])
 if not b or b.lstrip().startswith(b'<'):raise ValueError('upload unavailable')
 lines=b.decode().splitlines()
 notes=[x for x in lines if x.startswith('#')]
 rows=list(csv.DictReader([x for x in lines if not x.startswith('#')]))
 times=[float(x['t'])for x in rows if x['t']]
 comment_terms=['planet','candidate','ephemer','period','transit','eclips','17.95','17.96']
 data=dict(url=doc['upload'],sha256=sha(b),size=len(b),columns=list(rows[0]),row_count=len(rows),
  t_min=min(times),t_max=max(times),comments=len(notes),
  mentions={word:sum(word in note.lower() for note in notes)for word in comment_terms})
 out=ROOT/'k2phot.json'
 if out.exists():assert json.loads(out.read_bytes())==data
 else:out.write_text(json.dumps(data,indent=2)+'\n')
 print(data)
if __name__=='__main__':check()
