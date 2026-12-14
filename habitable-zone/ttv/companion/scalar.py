"""Aggregate DR25 known-anchor uncertainty metadata only. No epoch, cadence, model or time series."""
from sample import *
from meta import fetch
def api(name,q):
 return fetch(name,'https://exoplanetarchive.ipac.caltech.edu/TAP/sync',{'query':q,'format':'csv'})
def run():
 obj=rows(D/'potential.csv')
 ids=','.join(z['KIC']for z in obj);assert all(k.isdigit()for k in ids.split(','))
 a=api('prf_columns.csv',"select column_name,description from TAP_SCHEMA.columns where table_name='Q1_Q17_DR25_KOI' and (column_name like 'koi_dic%' or column_name in ('kepid','kepoi_name','koi_model_snr','koi_period'))")
 if not a or a.lstrip().startswith(b'<'):return
 c=rows(D/'prf_columns.csv')
 print('columns',[o['column_name']for o in c])
 key=['kepid','kepoi_name','koi_period','koi_model_snr']
 col=[o['column_name']for o in c if o['column_name'].startswith('koi_dic')and '_err'in o['column_name']]
 assert len(col)>=2
 known={z['KIC']:tuple(map(float,z['anchors'].split())) for z in obj}
 anchors=[w['kepoi_name']for w in rows(S/'refs/kepler/koi.csv.gz')if w['kepid']in known and any(abs(float(w['koi_period'])/p-1.)<.0001 for p in known[w['kepid']])]
 assert len(anchors)==len(set(anchors))==sum(map(len,known.values()))
 query='select '+','.join(key+col)+" from q1_q17_dr25_koi where kepoi_name in ("+','.join("'"+w+"'"for w in anchors)+")"
 a=api('known_prf.csv',query)
 if a:print(a[:145])
if __name__=='__main__':run()
