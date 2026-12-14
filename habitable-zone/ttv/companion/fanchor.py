"""Known survey metadata for instrumental follow-up accounting, restricted to the proposed 35 host IDs."""
from meta import *
from sample import rows
if __name__=='__main__':
 koi=','.join(str(int(z['kepoi_name'][1:6]))for z in rows(D/'potential.csv'))
 for i in [3,4,5,6,7]:
  name=f'static/furlan{i}.tsv'
  b=fetch(name,*viz(f'J/AJ/153/71/table{i}',1200,KOI=koi))
  if b:
   print(name,[s for s in b.decode('utf8',errors='replace').splitlines()if s.startswith(('#Name','#Title'))][-2:],flush=True)
