"""TIC metadata request over POST for larger identifier sets."""
from tic import *
def send(part):
 data=json.dumps(dict(service='Mast.Catalogs.Filtered.Tic.Rows',params=dict(columns=COLUMNS,filters=[dict(paramName='ID',values=[str(i)for i in part])]),format='json',pagesize=2000,page=1),separators=(',',':'))
 r=session().post(URL[:-1],data={'request':data},timeout=(15,60))
 r.raise_for_status();q=r.json()
 if q.get('status')!='COMPLETE':raise ValueError(str(q)[:220])
 assert all(v['ID'] in part for v in q['data'])
 return r.content
