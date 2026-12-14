"""Metadata-only pilot, all campaign labels unaltered. No status or observations."""
from pathlib import Path
import sys
sys.path.insert(0,'.')
from repeat079_select import *
P=Path('tmp/phot079')
q=table(D/'sample.csv')
p=table(D/'pdc_inputs.csv');p=p[p.code.eq('18')]
z=q[q.epic.isin(p.epic)].copy().reset_index(drop=True)
assert len(z)==664 and z.train.eq('5 18').all()and z.test.eq('16').all()
v=rows(z)
h=table(S/'late.csv.gz')
same=set(q[q.train=='5 18'].epic)
late=h[~h.epic.isin(same)]
for group,x in [('fill',q[q.epic.isin(pd.concat([table(x)for x in COMPARISONS]).epic)]),('old',table(R/'passages.csv')),
                 ('pool',table(S/'all.csv.gz')),('reserved',table(S/'assigned_C18.csv.gz')),('late',late)]:
 z[group]=compare(v,rows(x))[0]
z['match']=abs(z.mag.astype(float)-16.736)<=.50
z['base']=z.old.gt(405)&z.fill.gt(150)&z.reserved.gt(405)&z.late.gt(405)
z['extra']=z['base']&z.pool.gt(405)&z.fill.gt(405)
z['known']=z.known=='True'
print(z.groupby(['base','extra','known']).match.agg(['size','sum']))
e=pd.read_csv('archive/k2pandc.csv',usecols='pl_name epic_hostname disposition pl_orbper pl_trandep pl_tranmid pl_trandur'.split())
e['epic']=e.epic_hostname.str.extract(r'(\d{9})')
k=z[z.base&z.known].merge(e,on='epic',how='left');print(k[['epic','extra','mag','pl_name','disposition','pl_orbper','pl_trandep']].round(4).to_string(index=False))
emit(P/'census.csv',z)
emit(P/'positive.csv',k)
