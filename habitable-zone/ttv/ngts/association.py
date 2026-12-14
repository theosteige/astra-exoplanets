"""Static photometric scales of the 187 named targets. TIC neighbors are metadata."""
from retrieve import *
import gzip
ROOT=D/'association'
def client(label,url,params):
 dest=ROOT/(label+'.gz');rec=ROOT/(label+'.json')
 if not dest.exists():
  req=stamp()
  r=requests.get(url,params=params,timeout=(10,65),headers={'User-Agent':'NGTS-DR2-association/1.0'})
  r.raise_for_status();b=r.content
  assert b and len(b)<1.e6
  save(dest,gzip.compress(b,mtime=0));record(rec,dict(label=label,requested=req,received=stamp(),url=r.url,length=len(b),sha256=sha(b)))
 b=gzip.decompress(dest.read_bytes());assert load(rec)['sha256']==sha(b)
 return b
def static(stars):
 assert stars==table(D/'roster.csv') and all(query(a['key']) for a in stars) and verify()==H
 for i in range(0,len(stars),40):
  selected=[s['key']for s in stars[i:i+40]]
  q='SELECT SOURCE_ID,RA_NGTS,DEC_NGTS,NGTS_MAG,REF_FLUX,FLUX_MEAN,FLUX_RMS,CCDX,CCDY,NPTS,NPTS_TOTAL,NPTS_NOT_NULL,FLAG_CNT_0,FLAG_CNT_1,FLAG_CNT_2,FLAG_CNT_3,FLAG_CNT_4,TWOMASS_ID,GAIA_DR2_ID FROM safcat.NGTS_SOURCE_CAT_V2 WHERE SOURCE_ID IN ('+','.join(repr(s)for s in selected)+')'
  b=client(f'catalog{i}',URL,dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=q))
  assert b.startswith(b'SOURCE_ID,'),b[:180]
  a=pd.read_csv(io.BytesIO(b),dtype=str)
  assert sorted(a.SOURCE_ID)==sorted(selected)
  print(i,len(a),flush=True)
  for row in a.to_dict('records'):
   st=next(v for v in stars if v['key']==row['SOURCE_ID'])
   assert row['TWOMASS_ID']==st['name_2mass']
   assert abs(float(row['RA_NGTS'])-float(st['RA_NGTS']))<1.e-7 and abs(float(row['DEC_NGTS'])-float(st['DEC_NGTS']))<1.e-7
   assert row['NPTS_TOTAL']==st['NPTS_TOTAL'] and row['NPTS']==st['NPTS']
   yield row
def position(st):
 assert st in table(D/'roster.csv')
 n='tic_cone_'+st['source_id'];path=D.parent/'horizons'/'meta'/(n+'.gz')
 if path.exists():
  b=gzip.decompress(path.read_bytes())
 else:
  req=dict(service='Mast.Catalogs.Tic.Cone',params={'ra':round(float(st['ra']),8),'dec':round(float(st['dec']),8),'radius':.012},format='json',pagesize=150,page=1)
  b=client(n,'https://mast.stsci.edu/api/v0/invoke',{'request':json.dumps(req,separators=(',',':'))})
 m=json.loads(b);assert m['status']=='COMPLETE'
 other=[]
 for row in m['data']:
  t=row.get('Tmag');d=np.hypot((float(st['RA_NGTS'])-row['ra'])*np.cos(np.deg2rad(float(st['dec']))),float(st['DEC_NGTS'])-row['dec'])*3600
  other.append(dict(ID=str(row['ID']),GAIA=row.get('GAIA'),TWOMASS=row.get('TWOMASS'),Tmag=t,sep=float(round(d,4)),dupl=row.get('disposition')))
 return dict(key=st['key'],source=sha(b),tic=st['tic'],data=sorted(other,key=lambda item:item['sep']))
def acquire():
 assert verify()==H
 ROOT.mkdir(exist_ok=True)
 stars=table(D/'roster.csv')
 if not(ROOT/'checks.csv').exists():
  a=pd.DataFrame(static(stars));save(ROOT/'checks.csv',a.to_csv(index=False).encode())
 out=[]
 for st in stars:
  v=position(st);out.append(v)
  if st['role']=='control':print(st['host'],[(a['ID'],a['Tmag'],a['sep'])for a in v['data']if a['sep']<15],flush=True)
 if not(ROOT/'neighbors.json').exists():record(ROOT/'neighbors.json',out)
if __name__=='__main__':acquire()
