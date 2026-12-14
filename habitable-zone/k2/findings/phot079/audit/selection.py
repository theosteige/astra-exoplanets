"""Select disjoint controls, checking prior masks and aliases, without observations."""
import sys
sys.path.insert(0,'.')
from repeat079_select import *
P=Path('tmp/phot079')
q=table(P/'guarded.csv')
assert len(q)==66 and len(json.loads((P/'inputs.json').read_bytes())['guards'])==141
for field in ('prior_pool','prior_fill','seen_calib','H18','other_late','prior_other_d'):
 q[field]=q[field].astype(float)
q['dmag']=abs(q.Kp.astype(float)-16.736)
q['matched']=q.dmag<=.5
q['known']=q.known=='True'
q['ranking']=q.ntic.eq('1')&(q.prior_tic=='False')&(q.idproof=='True')&q.epochcheck.astype(float).lt(2.)&q.prior.eq('')&q.exclusions.map(lambda x:set(x.split('|'))<=BENIGN)
q['positive']=q.epic.isin(['212069861','212088059'])
positive=q[q.positive]
assert len(positive)==2 and positive.known.all()
for row in positive.itertuples():
 assert set(row.exclusions.split('|'))==set('outerTESS TESSprior earlier past_more_hosts index_ps extra_inventory'.split())
q['all_guards']=q[['prior_pool','prior_fill','seen_calib','H18','other_late','prior_other_d']].min(axis=1)>405.
q['eligible']=q.all_guards&(q.positive|(~q.known&q.ranking))
q['matched']&=~q.positive
q['retained']=False
q['gap_predecessors']=np.nan
xyz=rows(table(D/'sample.csv').set_index('epic',drop=False).loc[q.epic])
chosen=[]
for i in q[q.eligible].sort_values(['positive','clear','dmag','epic'],ascending=[False,False,True,True]).index:
 gap=min((sep(xyz[i],xyz[j])for j in chosen),default=648000.)
 q.loc[i,'gap_predecessors']=gap
 if gap>405.:
  q.loc[i,'retained']=True;chosen.append(i)
k=q.iloc[chosen]
assert len(k)==18 and k.matched.sum()==7 and k.positive.sum()==2
t=table(D/'pdc_inputs.csv');t=t[t.code.eq('18')]
m=k.merge(t,on='epic',validate='one_to_one')
m['TESS']='forbidden';m['H16']='forbidden';m['c18']='previous_discovery'
m=m[['epic','tid','Gaia','ra','dec','pmra','pmdec','Kp','dmag','matched','clear','positive','train','test','TESS','H16','c18','gap_predecessors','H18','prior_pool','prior_fill','seen_calib','other_late','prior_other_d','channel']]
emit(P/'score.csv',q)
emit(P/'possible.csv',m)
print(m[['epic','Kp','clear','positive','matched','channel']].to_string(index=False))
print('minima',m[['gap_predecessors','H18','prior_pool','prior_fill','seen_calib','other_late','prior_other_d']].min().round(2).to_dict())
print('sha',sha((P/'possible.csv').read_bytes()))
