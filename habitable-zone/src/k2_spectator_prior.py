"""Catalog-only check before any new K2 campaign readings."""
import candidate_catalog as cc
import public_records as pr
import pandas as pd
import sys,time,json
from pathlib import Path
p=Path('k2/tmp/spectators/nominees.csv')
d=cc.ROOT/'reports/k2spectators'
d.mkdir(exist_ok=True,parents=True)
a=d/'prospects.csv'
expected='303c3018c6477a97792f1d5be1b0c350bb678d4f83e4959bb71e55410c09dea4'
if not a.exists():
    assert cc.sha(p)==expected
    a.write_bytes(p.read_bytes())
assert cc.sha(a)==expected
x=pd.read_csv(a,dtype={'tm_name':str,'Gaia':str,'epic':str})
x['tm']=x.tm_name.str.replace('2MASS J','',regex=False)
x=x.rename(columns={'tid':'tic','Gaia':'sid'})
assert x.tic.is_unique and x.epic.is_unique and len(x)==9
if sys.argv[1]=='bytes':cc.bytecheck(x,d)
elif sys.argv[1]=='fetch':
    for t in x.tic:
        f=pr.R/str(t)/'exofop.json'
        if not f.exists():
            print(t,flush=True)
            pr.fetch(f,'https://exofop.ipac.caltech.edu/tess/target.php?id='+str(t)+'&json')
            time.sleep(2.4)
    cc.summarize(x,d)
elif sys.argv[1]=='summary':cc.summarize(x,d)
else:raise ValueError('expected bytes, summary or fetch')

