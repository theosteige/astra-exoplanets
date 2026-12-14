"""Public TIC metadata only."""
from pathlib import Path
import sys,json,hashlib
import pandas as pd
from acquire import session,sha,stamp
from tic import qry,COLUMNS
D=Path('tmp/serendip')
x=pd.read_csv(D/'residual.csv.gz',dtype={'tid':str})
u=x[x.plausible&~x.tmatch].copy()
assert len(u)==902
ids=sorted(set(pd.to_numeric(u.tid).dropna().astype(int)))
print('Residual TIC lookups',len(ids),flush=True)
tables=[];allmeta=[]
for n,i in enumerate(range(0,len(ids),125)):
 page=ids[i:i+125];url=qry(page,COLUMNS)
 p=Path('design/serendip')/f'tic_{n:02d}.json'
 if p.exists():
  meta=json.loads(p.with_suffix('.meta.json').read_bytes())
  assert meta['url']==url and sha(p.read_bytes())==meta['sha256']
  data=json.loads(p.read_bytes())
 else:
  raise OSError('Missing static response')
 tables+=data['data'];allmeta.append(meta)
f=pd.DataFrame(tables)
f.to_csv(D/'epic_tic.csv',index=False)
print('TIC rows',len(f),flush=True)
