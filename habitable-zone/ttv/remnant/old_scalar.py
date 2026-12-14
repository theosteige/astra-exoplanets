"""Static errors of published KOIs only, no centroid positions, no transit or epoch fields."""
from identity import *
def run():
 cols='kepid kepoi_name koi_model_snr koi_dicco_mra_err koi_dicco_mdec_err koi_dicco_msky_err'.split()
 covered={v['kepoi_name']:v['kepid']for v in read(D/'known_prf.csv')}
 target={r['KIC']for r in read(D/'identity.csv')}
 lookup={r['kepoi_name']:r['kepid']for r in read(K/'koi.csv.gz')if r['kepid']in target and r['koi_disposition']in ('CANDIDATE','CONFIRMED')}
 missing=sorted(set(lookup)-set(covered))
 assert len(missing)==4 and len(set(lookup.values()))==12
 out=[]
 for tbl in ['cumulative','q1_q17_dr24_koi','q1_q16_koi','q1_q17_dr25_sup_koi']:
  qry='select '+','.join(cols)+' from '+tbl+' where kepoi_name in ('+','.join("'"+s+"'"for s in missing)+')'
  key='static/known_legacy_'+tbl+'.csv'
  b=fetch(key,'https://exoplanetarchive.ipac.caltech.edu/TAP/sync',dict(query=qry,format='csv'),cap=25000)
  if not b or b'ERROR'in b or b'<'in b:continue
  data=read(D/key)
  for v in data:
   assert list(v)==cols and v['kepoi_name']in missing and lookup[v['kepoi_name']]==v['kepid']
   out.append(dict(**v,table=tbl))
  print(tbl,len(data),[v['kepoi_name']for v in data])
 if out:write(D/'legacy_prf.csv',out)
if __name__=='__main__':run()
