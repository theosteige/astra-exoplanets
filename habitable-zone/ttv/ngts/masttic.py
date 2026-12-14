"""TIC positional matches with star names and J2000 aliases verified separately."""
from proposed import *
from catalogues import grab
from urllib.parse import quote
def cone(v):
 req=dict(service='Mast.Catalogs.Tic.Cone',params={'ra':round(v.ra,8),'dec':round(v.dec,8),'radius':.012},format='json',pagesize=150,page=1)
 b=grab('tic_cone_'+str(v.source_id),'https://mast.stsci.edu/api/v0/invoke',{'request':json.dumps(req,separators=(',',':'))})
 x=json.loads(b)
 if x.get('status')!='COMPLETE':print(v.source_id,x.get('status'),x.get('msg','')[:120],flush=True);return []
 z=x['data'];out=[]
 for a in z:
  if a.get('TWOMASS','')==v.name_2mass or a.get('TWOMASS','')=='J'+v.name_2mass:
   out.append(dict(source_id=int(v.source_id),tic=int(a['ID']),gaia2=a.get('GAIA'),tmass=a.get('TWOMASS'),ra=a.get('ra'),dec=a.get('dec'),tmag=a.get('Tmag')))
 print(v.source_id,len(z),len(out),str(out)[:135],flush=True)
 return out
if __name__=='__main__':
 p=initial()[0]
 for v in p.iloc[:1].itertuples():cone(v)
