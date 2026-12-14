from pathlib import Path
import re
import numpy as np,pandas as pd
from collections import defaultdict
ALL=Path('design')
x=pd.read_csv(ALL/'host_inventory/assessed.csv.gz',dtype={'tid':str,'epic':str,'Gaia':str},low_memory=False)
y=pd.read_csv(ALL/'host_inventory/census.csv.gz',dtype={'tid':str,'epic':str,'Gaia':str},low_memory=False)
z=set()
for p in [ALL/'sample.csv',*sorted(ALL.glob('*/sample.csv')),ALL/'fill_track/positive.csv',ALL/'optics/analog.csv',Path('findings/isolated/212621588/test_design/analog.csv'),Path('../outer/kbridge/eligible.csv')]:
 f=pd.read_csv(p,dtype=str)
 if 'epic'in f:z.update(f.epic)
s=set()
for p in Path('archive').rglob('*'):
 s.update(re.findall(r'(?<!\d)(2\d{8})(?!\d)',str(p)))
z.update(s)
out=x[x.campaigns.str.contains(' ',na=False)&~x.epic.isin(z)].copy()
mult=y[y.visits.gt(1)&~y.epic.isin(z)].copy()
print('unopened repeats',len(mult),len(out),mult.camps.value_counts().head(12).to_dict())
print('available',len(y),sum(y.visits>1),len(x),sum(x.campaigns.str.contains(' ',na=False)),len(z))
for n in ('campaigns','cohort','prior','exclusions','eligible','stellar'):
 print(n,out[n].value_counts(dropna=False).head(8).to_dict())
names='epic tid campaigns hostname clocks kp r t prv snr1 nominal_return exclusions'.split()
print(out.sort_values('snr1',ascending=False)[names].round(2).head(17).to_string(index=False))
print('missing',len(mult[~mult.epic.isin(x.epic)]));print(mult[~mult.epic.isin(x.epic)].sort_values('r')[['epic','tid','camps','hostname','r','t','kp']].head(5).to_string(index=False))
out.to_csv('tmp/left/hosts.csv',index=False)
