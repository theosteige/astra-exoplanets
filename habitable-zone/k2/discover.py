"""Retrieve the public K2 targeting catalogue, stellar cross-match and previous dispositions."""
from prep import *
from urllib.parse import urlencode
BASE='https://exoplanetarchive.ipac.caltech.edu/'
def catalog():
 p=Path(os.environ.get('PREV','previous'))/'ref/k2.dat'
 if p.exists():
  q=json.loads(p.with_suffix('.json').read_text())
  assert sha(p.read_bytes())==q['sha256']
  return p,q
 p=ARCH/'k2pandc.csv'
 get(p.name,BASE+'TAP/sync?query=select%20%2A%20from%20k2pandc&format=csv')
 return p,json.loads(p.with_suffix('.csv.json').read_text())
def obtain():
 get('nasa_k2.csv',BASE+'cgi-bin/nstedAPI/nph-nstedAPI?table=k2targets&format=csv&select=epic_number,tm_name,k2_campaign_str,k2_kepmag,k2_teff,k2_rad,k2_mass,k2_kmag,k2_dist,rastr,decstr&where=k2_type=%27STAR%27%20and%20k2_kepmag%3C19')
def summarize():
 import pandas as pd
 x=pd.read_csv(ARCH/'nasa_k2.csv',low_memory=False)
 x=x[x.epic_number.astype(str).str.fullmatch('[0-9]{9}')].copy()
 x['epic_number']=x.epic_number.astype(int)
 print(x.shape,x.groupby('k2_campaign_str').k2_kepmag.agg(['size','mean']))
 q=x.groupby('epic_number').agg({'tm_name':'first','k2_campaign_str':lambda z:','.join(map(str,sorted(set(z)))),'k2_kepmag':'first','k2_teff':'first','k2_rad':'first','k2_kmag':'first','k2_dist':'first','k2_mass':'first','rastr':'first','decstr':'first'})
 m=q[q.k2_campaign_str.str.contains(',')].copy()
 print('repeated',len(m),m.count())
 m['red']=(m.k2_kepmag-m.k2_kmag)>3.2
 print(m.groupby('k2_campaign_str').agg({'red':['size','sum'],'k2_teff':['count',lambda z:(z<3900).sum()]}))
 print(m[m.red].sort_values('k2_kepmag').head(5))
 p,_=catalog()
 k=pd.read_csv(p,low_memory=False)
 print(k[k.epic_hostname.str.contains('211579112',na=False)][['pl_name','pl_rade','pl_tranmid','pl_trandur','pl_orbper','st_teff','st_rad','st_mass','pl_insol']])
if __name__=='__main__':obtain();summarize()
