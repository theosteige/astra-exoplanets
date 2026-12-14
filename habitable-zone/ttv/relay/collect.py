"""Published cross references. No new timing observations."""
from identity import *
def screen():
 guards=read(D/'shield.csv')+read(D/'neighbor_shield.csv')
 margin=json.load((D/'margins.json').open())
 keys={v['KIC']for v in read(D/'warning.csv')if not v['aligned'] and float(v['margin'])>=12. and not any(t['host']==v['KIC'] and (t['conflict']!='0'or float(t['adjacent'])<126. or float(t['kepler'])<126.)for t in guards)and not any(t['KIC']==v['KIC'] and t['min_sep']<126. for t in margin)}
 assert keys==set('5080636 9872283 5780930 7778621 10676014 10454632'.split()),keys
 ids=[v for v in read(D/'identity.csv')if v['KIC']in keys];people=[]
 assert len(ids)==6
 for r in ids:people.append(dict(KIC=r['KIC'],dr4='',TIC=r['TIC'],GaiaDR3=r['GaiaDR3'],tm_designation=r['tm_designation'],**{'2MASS':r['tic_tm']}))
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
