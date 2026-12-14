"""Published cross references. No new timing observations."""
from identity import *
def screen():
 keys={v['KIC']for v in read(D/'triage.csv')if not v['flags']}|{'7870390'}
 assert keys==set('9390653 8845205 10925104 6063220 10318874 7870390'.split())
 ids=[v for v in read(D/'identity.csv')if v['KIC']in keys];people=[]
 assert len(ids)==6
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
