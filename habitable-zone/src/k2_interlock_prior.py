"""Catalog-only check before any new K2 campaign readings."""
import candidate_catalog as cc
import public_records as pr
import pandas as pd
import sys,time,json
from pathlib import Path
p=Path('k2/tmp/interlock/prospective.csv')
d=cc.ROOT/'reports/k2interlock'
d.mkdir(exist_ok=True,parents=True)
a=d/'prospects.csv'
expected='e8c21dc56f4abca815ca2846d6a808dd1b5153c8807335b0f437eb56b04bd0ec'
if not a.exists():
    assert cc.sha(p)==expected
    a.write_bytes(p.read_bytes())
assert cc.sha(a)==expected
x=pd.read_csv(a,dtype={'tm_name':str,'Gaia':str,'epic':str})
x['tm']=x.tm_name.str.replace('2MASS J','',regex=False)
x=x.rename(columns={'tid':'tic','Gaia':'sid'})
assert x.tic.is_unique and x.epic.is_unique and len(x)==56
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

