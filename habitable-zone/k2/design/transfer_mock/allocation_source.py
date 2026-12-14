"""Metadata-only allocation of earlier discovery visits. Exclude every prior return exposure."""
import sys
sys.path.insert(0,'.')
from repeat079_select import *
from singlefold_catalog import visits
Z=Path('tmp/transfer')
prior=visits(Path('..'))
q=table(D/'sample.csv')
st=stellar()
cat=pd.concat([table(D/k/'sample.csv').assign(origin=k)for k in ('interlock','compacts','spectators')],ignore_index=True)
c=table(D/'spectators/controls.csv').assign(origin='spectators')
q=pd.concat([cat,c],ignore_index=True)
assert len(q)==66 and q.epic.is_unique and q.tid.is_unique
pos=rows(q)
q['type']='analog'
q.loc[q.epic.isin(c.epic),'type']='positive'
q.loc[q.origin.eq('spectators')&(q.type=='analog'),'type']='science'
q.loc[q.epic.isin(['211636079','211604848','211407372']),'type']='protected'
q['late_sep'],i=compare(pos,rows(prior));q['late_epic']=prior.epic.iloc[i].to_numpy()
q['late_reason']=prior.reasons.iloc[i].to_numpy()
cand=q[q.type=='science']
q['science_sep'],i=compare(pos,rows(cand));q['science_epic']=cand.epic.iloc[i].to_numpy()
q['nearest']=np.array([min(sep(x,y)for j,y in enumerate(pos)if j!=i)for i,x in enumerate(pos)])
q['G']=np.array([st.get(int(k),{}).get('GAIAmag')or'' for k in q.epic])
q['mag']=q.epic.map(table(D/'sample.csv').set_index('epic').mag)
q['pass_guard']=((q.late_sep>405.)&(q.nearest>405.)&~q.type.eq('protected'))
m=q[q.pass_guard].copy()
print(q.groupby(['type','pass_guard','train']).size().to_string())
print(q[~q.pass_guard][['epic','type','late_sep','late_epic','nearest']].round(2).to_string(index=False))
print(m[m.type!='analog'][['epic','tid','mag','G','nearest','late_sep']].round(2).to_string(index=False))
for name,a in [('prior',prior),('all',q),('sample',m)]:emit(Z/(name+'.csv'),a)
