"""Published cross references. No new timing observations."""
from identity import *
def screen():
 ids=read(D/'identity.csv');keys={t['KIC']for t in ids};people=[]
 for r in ids:people.append(dict(KIC=r['KIC'],dr4='',TIC=r['TIC'],GaiaDR3=r['GaiaDR3'],tm_designation=r['tm'],**{'2MASS':r['tic_tm']}))
 write(D/'identities.csv',people)
 a=read(K/'koi.csv.gz');b=read(K/'ps.csv.gz');t=read(K/'tce.csv.gz')
 ps=[]
 for r in ids:
  for w in b:
   if w['tic_id']=='TIC '+r['TIC']or w['gaia_dr3_id']=='Gaia DR3 '+r['GaiaDR3']:
    ps.append(dict(KIC=r['KIC'],**w))
 kois=[v for v in a if v['kepid']in keys]
 write(D/'kois.csv',kois);write(D/'ps.csv',ps);write(D/'tce.csv',[v for v in t if v['kepid']in keys])
 print('Koi',len(kois),'PS',len(ps),'covered',len({r['KIC']for r in ps}))
if __name__=='__main__':screen()
