"""Cohort-wide coincidence checks for both signs of the one-transit survey."""
from isolated_scan import BASE,pin,csv_bytes,Counter
import numpy as np
import pandas as pd
from scipy.stats import poisson
def rank():
 a=pd.read_csv(BASE/'peaks.csv')
 a['siblings']=0;a['wide']=0;a['penalty']=0.
 for key,g in a.groupby(['campaign','sign']):
  t=np.sort(g.tc.to_numpy())
  mu=len(t)/max(20.,np.ptp(t))
  for name,h in [('siblings',.044),('wide',.17)]:
   num=np.searchsorted(t,g.tc+h)-np.searchsorted(t,g.tc-h)-1
   a.loc[g.index,name]=num
   a.loc[g.index,'penalty']=np.maximum(a.loc[g.index,'penalty'],-poisson.logsf(num-1,mu*2*h)/np.log(10.))
 a['penalty']=np.minimum(a.penalty,20.)
 a['rank']=np.minimum(a.quick_z+.9,a.score)-1.5*np.maximum(0.,a.penalty-1.65)-1.5*np.maximum(0.,a.rp-2.5)
 a.loc[(a.period_min>a.pem*1.18)|(a.rp>2.9),'rank']-=2.5
 a=a.sort_values('rank',ascending=False)
 b=a[a.control.isna()].copy()
 print('Usable signs',len(a),len(b))
 for s in (1,-1):
  k=b[(b.sign==s)&(b.rp<2.8)&(b.rp>0.)]
  print('Rank above 5, 6, 7',s,*(int((k['rank']>=i).sum())for i in (5,6,7)))
  print(k[['epic','campaign','tc','duration_d','rank','quick_z','z','rp','chi','adjacent','siblings','wide','penalty']].head(15 if s==1 else 6).round(3).to_string(index=False))
 a.to_csv('tmp/isolated_ranked.csv',index=False)
 pin(BASE/'leaders.csv',pd.concat([b[b.sign==i].drop_duplicates('epic').head(45)for i in (1,-1)]).to_csv(index=False,lineterminator='\n').encode())
 k=b[(b.rp>.35)&(b.rp<2.95)&(b['rank']>3.75)]
 m=k.merge(k,on=['epic','sign'])
 m=m[m.campaign_x<m.campaign_y].copy()
 m['p_eligible']=np.maximum(m.period_min_x,m.period_min_y)<m.pem_x*1.1
 m['score2']=np.hypot(m.rank_x,m.rank_y)-7.*abs(np.log(m.rp_x/m.rp_y))-3.*abs(np.log(m.duration_d_x/m.duration_d_y))
 m=m.sort_values('score2',ascending=False)
 print('Pairs',len(m))
 print(m[['epic','sign','tc_x','tc_y','rp_x','rp_y','score2','p_eligible']].head(13).round(3).to_string(index=False))
 pin(BASE/'pairs.csv',m.to_csv(index=False,lineterminator='\n').encode())
if __name__=='__main__':rank()
