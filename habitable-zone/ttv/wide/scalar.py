"""Public DR25 known-anchor errors and S/N only. No new signals or localization values requested."""
from identity import *
def query():
 fields=['kepid','kepoi_name','koi_model_snr','koi_dicco_mra_err','koi_dicco_mdec_err','koi_dicco_msky_err']
 stars={z['KIC']:z for z in read(D/'menu.csv')if z['tier']=='broad'and not z['flags']};assert len(stars)==111
 ids={z['kepoi_name']:z['kepid']for z in read(K/'koi.csv.gz')if z['kepid']in stars and z['koi_disposition']=='CONFIRMED' and float(z['koi_period'])in list(map(float,stars[z['kepid']]['anchors'].split()))}
 assert len(ids)==sum(int(v['confirmed'])for v in stars.values())
 anchors=sorted(ids);out=[]
 for i in range(0,len(anchors),50):
  group=anchors[i:i+50]
  q="select "+','.join(fields)+" from q1_q17_dr25_koi where kepoi_name in ("+','.join("'"+w+"'"for w in group)+")"
  name='static/known_anchor_'+str(i)+'.csv'
  a=fetch(name,'https://exoplanetarchive.ipac.caltech.edu/TAP/sync',dict(query=q,format='csv'))
  if a is None:continue
  for v in read(D/name):
   assert list(v)==fields and v['kepoi_name']in group and v['kepid']==ids[v['kepoi_name']]
   out.append(v)
 print(len(out),'of',len(ids),'anchors from',len(set(v['kepid']for v in out)),'of',len(stars))
 if len(out)>100:write(D/'known_prf.csv',out)
if __name__=='__main__':query()
