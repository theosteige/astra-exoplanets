"""Reacquire native cadences for top cache-only clocks, discovery visits only."""
from acquire import *
import csv,collections
def wanted():
 flags=pd.read_csv('screen.csv')
 a=flags[(flags['mode']=='cache')&(flags.zc>4.0)&(flags.leave>2.9)&(flags.rr<2.9)&((flags.ntest>0)|(flags.gp_score>5.35))]
 stars,g=loadplan()
 return a[['tic']].drop_duplicates().merge(g[g.discovery&(g.role=='discovery')&(g.method=='2min')],on='tic')
def get():
 q=wanted();print(len(q),'native discovery visits',q.tic.nunique(),'stars',flush=True)
 stat=collections.Counter()
 with ThreadPoolExecutor(2)as pool:
  for x in pool.map(get_one,q.itertuples(index=False)):
   stat[x]+=1
   if sum(stat.values())%50==0:print(stat,now(),flush=True)
 print('done',stat,now(),flush=True)
if __name__=='__main__':get()
