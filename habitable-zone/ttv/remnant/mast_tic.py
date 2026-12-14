"""Public TIC catalog metadata via MAST. No time series or observation records."""
from identity import *
def query():
 c={r['KIC']:r for r in read(D/'cross.csv')};s=read(D/'pairs.csv');ids=[c[v['KIC']]['TIC']for v in s]
 assert len(set(ids))==len(ids)==12
 out=[];cols=['ID','GAIA','TWOMASS','Teff','rad','mass','lum','plx','Tmag','e_Teff','e_rad','e_mass','e_lum','contratio']
 for i in range(0,len(ids),25):
  rows=ids[i:i+25];name=f'static/mast_tic_{i}.json'
  payload=dict(service='Mast.Catalogs.Filtered.Tic',params=dict(columns=','.join(cols),filters=[dict(paramName='ID',values=rows)]),format='json',pagesize=75,page=1)
  b=fetch(name,'https://mast.stsci.edu/api/v0/invoke',dict(request=json.dumps(payload,separators=(',',':'))),cap=300000)
  if not b:break
  v=json.loads(b)
  if v.get('status')!='COMPLETE':print('problem',str(v)[:200]);break
  for t in v['data']:
   assert str(t['ID'])in rows
   out.append(dict(zip(['TIC','GAIA','2MASS','Teff','Rad','Mass','Lum','Plx','Tmag','e_Teff','e_Rad','e_Mass','e_Lum','ContRatio'],[t[k]for k in cols])))
 print('retrieved',len(out))
 if out:write(D/'tic.csv',out)
if __name__=='__main__':query()
