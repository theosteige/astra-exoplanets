"""Cross-check archived public KOIs, all DR25 TCEs, confirmed hosts and aliases."""
from propose import *
def get():
 source={s['KIC']:s for s in rows(D/'targets.csv')};target={r['KIC']:r for r in rows(D/'pool.csv')}
 f=[dict(source[k],dr4=r['dr4'],grade=r['grade'])for k,r in target.items()]
 publish('identities.csv',f)
 kois=[r for r in rows(K/'koi.csv.gz')if r['kepid']in target]
 tce=[r for r in rows(K/'tce.csv.gz')if r['kepid']in target]
 ps=[]
 for p in rows(K/'ps.csv.gz'):
  for k,r in target.items():
   if r['TIC']==p['tic_id'].split(' ')[-1]or p['gaia_dr3_id'].split(' ')[-1]in (r['dr4'],source[k]['GaiaDR3']):ps.append(dict(KIC=k,**p))
 for name,v in [('kois',kois),('tce',tce),('ps',ps)]:publish(name+'.csv',v);print(name,len(v))
 for r in tce:
  if not any(t['kepid']==r['kepid']and abs(float(t['koi_period'])/float(r['tce_period'])-1.)<.002 for t in kois):
   print('additional TCE',r['kepid'],r['tce_period'],r['tce_time0bk'],r['tce_model_snr'])
 for r in ps:
  if not any(t['kepid']==r['KIC']and abs(float(t['koi_period'])/float(r['pl_orbper'])-1.)<.002 for t in kois):print('additional published',r['KIC'],r['pl_name'],r['pl_orbper'])
if __name__=='__main__':get()
